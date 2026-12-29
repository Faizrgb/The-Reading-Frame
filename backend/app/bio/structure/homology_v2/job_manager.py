"""
Asynchronous, non-blocking job manager (`HomologyJobManagerV2`) for Homology Modeller V2.

- Validates target sequence, template retrieval, chain selection, and BLOSUM62 alignment upfront.
- Returns immediately upon job submission with a unique job ID and populated alignment metadata.
- Schedules ProMod3 execution and Biopython quality assessment in the background via asyncio tasks
  bounded by a concurrency semaphore.
- Persists model.pdb, template.pdb, alignment.fasta, and report.json to durable storage
  and supports disk-backed recovery if an in-memory entry is absent.
"""

from __future__ import annotations

import time
import uuid
import shutil
import tempfile
import asyncio
import logging
from contextlib import contextmanager
from datetime import datetime, timezone
from collections import OrderedDict
from pathlib import Path
from typing import Optional, Dict, List, Iterator
import httpx

from app.config import get_settings
from app.bio.structure.adapters import RCSBAdapter
from app.bio.structure.models import (
    ModellingLifecycleStatus,
    DISCLAIMER_HOMOLOGY_ON_DEMAND,
)
from app.bio.structure.homology_v2.promod3_engine import ProMod3Engine
from app.bio.structure.homology_v2.schemas import (
    TemplatePreparationResult,
    TemplateAlignmentEvaluation,
    EvaluatedTemplateCandidateSummary,
    HomologyV2JobSubmitRequest,
    HomologyV2JobSummaryResponse,
    HomologyV2JobStatusResponse,
    HomologyV2ModellingReport,
    HomologyV2BenchmarkRequest,
)
from app.bio.structure.homology_v2.modelling_pipeline import (
    HomologyModellingPipelineV2,
    get_safe_job_storage_dir,
    save_job_artifacts,
)
from app.bio.structure.homology_v2.accuracy_benchmark import (
    evaluate_model_quality_and_benchmark,
)

logger = logging.getLogger(__name__)


class HomologyJobManagerV2:
    """
    Manages non-blocking V2 homology modelling jobs with bounded concurrency and durable storage.
    Note: Active in-flight job state is held in memory; completed jobs are also written to
    `backend/storage/homology_v2/{job_id}/` (`report.json` and `model.pdb`).
    """

    def __init__(
        self,
        pipeline: Optional[HomologyModellingPipelineV2] = None,
        engine: Optional[ProMod3Engine] = None,
        rcsb_adapter: Optional[RCSBAdapter] = None,
        storage_dir: Optional[str] = None,
        max_concurrent_jobs: Optional[int] = None,
        http_client: Optional[httpx.AsyncClient] = None,
    ):
        settings = get_settings()
        self.max_concurrent_jobs = max(
            1,
            max_concurrent_jobs or getattr(settings, "HOMOLOGY_V2_MAX_CONCURRENT_JOBS", 2),
        )
        self.job_timeout_seconds: float = max(
            10.0, float(getattr(settings, "HOMOLOGY_V2_JOB_TIMEOUT_SECONDS", 300.0))
        )
        self.retention_days: float = float(getattr(settings, "HOMOLOGY_V2_RETENTION_DAYS", 14.0))
        self.temp_max_age_hours: float = float(
            getattr(settings, "HOMOLOGY_V2_CLEANUP_TEMP_MAX_AGE_HOURS", 6.0)
        )
        self.pipeline = pipeline or HomologyModellingPipelineV2(
            engine=engine,
            rcsb_adapter=rcsb_adapter,
            storage_dir=storage_dir,
        )
        self.storage_root: Path = self.pipeline.storage_root
        self._http_client = http_client

        self._statuses: Dict[str, HomologyV2JobStatusResponse] = {}
        self._reports: Dict[str, HomologyV2ModellingReport] = {}
        self._models: OrderedDict[str, str] = OrderedDict()
        self._max_cached_models: int = 64
        self._tasks: Dict[str, asyncio.Task] = {}
        self._active_pins: Dict[str, int] = {}
        self._semaphore: Optional[asyncio.Semaphore] = None

    @contextmanager
    def pin_job(self, job_id: str) -> Iterator[None]:
        """Prevent retention cleanup from removing artifacts while a download or assessment is active."""
        self._active_pins[job_id] = self._active_pins.get(job_id, 0) + 1
        try:
            yield
        finally:
            remaining = self._active_pins.get(job_id, 1) - 1
            if remaining <= 0:
                self._active_pins.pop(job_id, None)
            else:
                self._active_pins[job_id] = remaining

    def is_job_active(self, job_id: str) -> bool:
        """Return True if a background task or active download/assessment is using `job_id`."""
        task = self._tasks.get(job_id)
        if task is not None and not task.done():
            return True
        return self._active_pins.get(job_id, 0) > 0

    def _cache_model_pdb(self, job_id: str, pdb_text: str) -> None:
        if job_id in self._models:
            self._models.move_to_end(job_id)
        self._models[job_id] = pdb_text
        while len(self._models) > self._max_cached_models:
            self._models.popitem(last=False)

    def _get_semaphore(self) -> asyncio.Semaphore:
        if self._semaphore is None:
            self._semaphore = asyncio.Semaphore(self.max_concurrent_jobs)
        return self._semaphore

    async def submit_job(
        self,
        request: HomologyV2JobSubmitRequest | Any,
    ) -> HomologyV2JobStatusResponse:
        """
        Validate request parameters, prepare template chain, and verify alignment correspondence,
        then launch ProMod3 3D modelling asynchronously in the background and return immediately.
        Supports both HomologyV2JobSubmitRequest and legacy HomologyModelJobRequest payloads.
        """
        if not isinstance(request, HomologyV2JobSubmitRequest):
            tpl_id = getattr(request, "template_id", None)
            pdb_part, chain_part = (tpl_id.split("_", 1) + ["A"])[:2] if tpl_id else (None, "A")
            request = HomologyV2JobSubmitRequest(
                target_sequence=getattr(request, "target_sequence", ""),
                template_pdb_id=getattr(request, "template_pdb_id", None) or pdb_part,
                template_chain_id=getattr(request, "template_chain_id", None) or chain_part,
                template_id=tpl_id,
                template_pdb_text=getattr(request, "template_pdb_text", None),
                label=getattr(request, "label", None),
                protein_id=getattr(request, "protein_id", None),
            )

        start_perf = time.perf_counter()
        created_at = datetime.now(timezone.utc)

        clean_target, template_prep, alignment_eval, sel_mode, sel_reason, eval_cands = (
            await self.pipeline.prepare_and_evaluate_with_selection(
                request=request,
                client=self._http_client,
            )
        )

        job_id = str(uuid.uuid4())
        initial_warnings = list(template_prep.warnings) + list(alignment_eval.warnings)

        initial_status = HomologyV2JobStatusResponse(
            job_id=job_id,
            lifecycle_status=ModellingLifecycleStatus.MODELING,
            progress_percent=50,
            status_message=(
                f"Template {alignment_eval.template_id} prepared "
                f"({alignment_eval.sequence_identity_percent:.1f}% identity, "
                f"{alignment_eval.target_coverage_percent:.1f}% coverage). "
                "Running ProMod3 3D modelling in background..."
            ),
            target_length=len(clean_target),
            selected_template=alignment_eval.template_id,
            selected_template_id=alignment_eval.template_id,
            template_pdb_id=template_prep.pdb_id,
            template_chain_id=template_prep.resolved_auth_chain_id,
            label_chain_id=template_prep.resolved_label_chain_id,
            template_resolution_angstrom=template_prep.resolution_angstrom,
            template_experimental_method=template_prep.experimental_method,
            sequence_identity_percent=alignment_eval.sequence_identity_percent,
            sequence_coverage_percent=alignment_eval.target_coverage_percent,
            selection_mode=sel_mode,
            selection_reason=sel_reason,
            evaluated_candidates=eval_cands,
            engine_name=self.pipeline.engine.name,
            engine_available=True,
            promod3_version="3.7.1",
            openstructure_version="2.12.0",
            model_available=False,
            warnings=initial_warnings,
            disclaimer=DISCLAIMER_HOMOLOGY_ON_DEMAND,
            created_at=created_at,
        )
        self._statuses[job_id] = initial_status

        task = asyncio.create_task(
            self._execute_job_task(
                job_id=job_id,
                request=request,
                clean_target=clean_target,
                template_prep=template_prep,
                alignment_eval=alignment_eval,
                created_at=created_at,
                start_perf=start_perf,
                selection_mode=sel_mode,
                selection_reason=sel_reason,
                evaluated_candidates=eval_cands,
            )
        )
        self._tasks[job_id] = task
        task.add_done_callback(lambda _: self._tasks.pop(job_id, None))
        return initial_status

    async def _execute_job_task(
        self,
        job_id: str,
        request: HomologyV2JobSubmitRequest,
        clean_target: str,
        template_prep: TemplatePreparationResult,
        alignment_eval: TemplateAlignmentEvaluation,
        created_at: datetime,
        start_perf: float,
        selection_mode: str = "manual",
        selection_reason: Optional[str] = None,
        evaluated_candidates: Optional[List[EvaluatedTemplateCandidateSummary]] = None,
    ) -> None:
        """Background worker coroutine bounded by the concurrency semaphore."""
        sem = self._get_semaphore()

        def _on_progress(state: ModellingLifecycleStatus, pct: int, msg: str) -> None:
            current = self._statuses.get(job_id)
            if current is not None:
                self._statuses[job_id] = current.model_copy(
                    update={
                        "lifecycle_status": state,
                        "progress_percent": pct,
                        "status_message": msg,
                    }
                )

        async with sem:
            try:
                report, model_pdb_text = await asyncio.wait_for(
                    self.pipeline.execute_modelling_stage(
                        job_id=job_id,
                        request=request,
                        clean_target=clean_target,
                        template_prep=template_prep,
                        alignment_eval=alignment_eval,
                        created_at=created_at,
                        start_perf=start_perf,
                        on_progress=_on_progress,
                        selection_mode=selection_mode,
                        selection_reason=selection_reason,
                        evaluated_candidates=evaluated_candidates,
                    ),
                    timeout=self.job_timeout_seconds,
                )
            except (asyncio.TimeoutError, asyncio.CancelledError) as exc:
                is_timeout = isinstance(exc, asyncio.TimeoutError)
                err_msg = (
                    f"Homology modelling job timed out after {self.job_timeout_seconds:.0f}s."
                    if is_timeout
                    else "Homology modelling job was cancelled."
                )
                duration = round(time.perf_counter() - start_perf, 3)
                report = HomologyV2ModellingReport(
                    job_id=job_id,
                    lifecycle_status=ModellingLifecycleStatus.FAILED,
                    status_message=err_msg,
                    target_sequence=clean_target,
                    target_length=len(clean_target),
                    label=request.label,
                    protein_id=request.protein_id,
                    template_pdb_id=template_prep.pdb_id,
                    template_chain_id=template_prep.resolved_auth_chain_id,
                    label_chain_id=template_prep.resolved_label_chain_id,
                    template_resolution_angstrom=template_prep.resolution_angstrom,
                    template_experimental_method=template_prep.experimental_method,
                    sequence_identity_percent=alignment_eval.sequence_identity_percent,
                    sequence_coverage_percent=alignment_eval.target_coverage_percent,
                    selection_mode=selection_mode,
                    selection_reason=selection_reason,
                    evaluated_candidates=evaluated_candidates or [],
                    template_preparation=template_prep,
                    alignment_evaluation=alignment_eval,
                    model_available=False,
                    errors=[err_msg],
                    error_message=err_msg,
                    created_at=created_at,
                    completed_at=datetime.now(timezone.utc),
                    execution_duration_seconds=duration,
                )
                model_pdb_text = None
                try:
                    await asyncio.to_thread(
                        save_job_artifacts,
                        job_id,
                        report,
                        None,
                        None,
                        None,
                        self.storage_root,
                    )
                except Exception as save_err:
                    logger.warning(f"Could not persist timeout/cancel report for {job_id}: {save_err}")

            self._reports[job_id] = report
            if model_pdb_text and report.model_available:
                self._cache_model_pdb(job_id, model_pdb_text)

            final_progress = 100 if report.lifecycle_status == ModellingLifecycleStatus.COMPLETED else 0
            selected_tpl = f"{report.template_pdb_id}_{report.template_chain_id}"

            self._statuses[job_id] = HomologyV2JobStatusResponse(
                job_id=job_id,
                lifecycle_status=report.lifecycle_status,
                progress_percent=final_progress,
                status_message=report.status_message,
                target_length=report.target_length,
                selected_template=selected_tpl,
                selected_template_id=selected_tpl,
                template_pdb_id=report.template_pdb_id,
                template_chain_id=report.template_chain_id,
                label_chain_id=report.label_chain_id,
                template_resolution_angstrom=report.template_resolution_angstrom,
                template_experimental_method=report.template_experimental_method,
                sequence_identity_percent=report.sequence_identity_percent,
                sequence_coverage_percent=report.sequence_coverage_percent,
                selection_mode=report.selection_mode,
                selection_reason=report.selection_reason,
                evaluated_candidates=report.evaluated_candidates,
                engine_name=report.engine_name,
                engine_available=report.lifecycle_status != ModellingLifecycleStatus.UNAVAILABLE,
                promod3_version=report.promod3_version,
                openstructure_version=report.openstructure_version,
                model_available=report.model_available,
                generated_structure_id=report.generated_structure_id,
                model_structure_id=report.generated_structure_id,
                model_pdb_text=model_pdb_text if report.model_available else None,
                quality_metrics=report.quality_metrics,
                independent_quality=report.independent_quality,
                accuracy_benchmark=report.accuracy_benchmark,
                structure_reference=report.storage_reference,
                warnings=report.warnings,
                error_message=report.error_message,
                disclaimer=report.disclaimer,
                created_at=report.created_at,
                completed_at=report.completed_at,
                execution_duration_seconds=report.execution_duration_seconds,
            )

    def get_job(self, job_id: str) -> Optional[HomologyV2JobStatusResponse]:
        """Alias for get_job_status(job_id) for backward compatibility."""
        return self.get_job_status(job_id)

    async def wait_for_job(
        self,
        job_id: str,
        timeout: float = 120.0,
    ) -> Optional[HomologyV2JobStatusResponse]:
        """Await background completion of `job_id` (useful for tests and internal orchestration)."""
        task = self._tasks.get(job_id)
        if task is not None and not task.done():
            await asyncio.wait_for(asyncio.shield(task), timeout=timeout)
        return self.get_job_status(job_id)

    def _load_report_from_disk(self, job_id: str) -> Optional[HomologyV2ModellingReport]:
        """Attempt to load a persisted report.json from durable storage."""
        try:
            job_dir = get_safe_job_storage_dir(job_id, storage_root=self.storage_root)
            report_path = job_dir / "report.json"
            if report_path.is_file():
                report = HomologyV2ModellingReport.model_validate_json(
                    report_path.read_text(encoding="utf-8")
                )
                self._reports[job_id] = report
                return report
        except Exception:
            return None
        return None

    def get_job_status(self, job_id: str) -> Optional[HomologyV2JobStatusResponse]:
        """Retrieve current status for `job_id` from memory or durable storage."""
        status = self._statuses.get(job_id)
        if status is not None:
            return status

        report = self._load_report_from_disk(job_id)
        if report is not None:
            final_progress = 100 if report.lifecycle_status == ModellingLifecycleStatus.COMPLETED else 0
            selected_tpl = f"{report.template_pdb_id}_{report.template_chain_id}"
            status = HomologyV2JobStatusResponse(
                job_id=report.job_id,
                lifecycle_status=report.lifecycle_status,
                progress_percent=final_progress,
                status_message=report.status_message,
                target_length=report.target_length,
                selected_template=selected_tpl,
                template_pdb_id=report.template_pdb_id,
                template_chain_id=report.template_chain_id,
                label_chain_id=report.label_chain_id,
                template_resolution_angstrom=report.template_resolution_angstrom,
                template_experimental_method=report.template_experimental_method,
                sequence_identity_percent=report.sequence_identity_percent,
                sequence_coverage_percent=report.sequence_coverage_percent,
                selection_mode=report.selection_mode,
                selection_reason=report.selection_reason,
                evaluated_candidates=report.evaluated_candidates,
                engine_name=report.engine_name,
                promod3_version=report.promod3_version,
                openstructure_version=report.openstructure_version,
                model_available=report.model_available,
                generated_structure_id=report.generated_structure_id,
                quality_metrics=report.quality_metrics,
                independent_quality=report.independent_quality,
                accuracy_benchmark=report.accuracy_benchmark,
                structure_reference=report.storage_reference,
                warnings=report.warnings,
                error_message=report.error_message,
                disclaimer=report.disclaimer,
                created_at=report.created_at,
                completed_at=report.completed_at,
                execution_duration_seconds=report.execution_duration_seconds,
            )
            self._statuses[job_id] = status
            return status
        return None

    def get_job_report(self, job_id: str) -> Optional[HomologyV2ModellingReport]:
        """Retrieve the full modelling report for `job_id` if available."""
        report = self._reports.get(job_id)
        if report is not None:
            return report
        return self._load_report_from_disk(job_id)

    def get_job_model_pdb(self, job_id: str) -> Optional[str]:
        """Retrieve generated PDB coordinate text for a completed job from memory or durable disk storage."""
        if job_id in self._models:
            self._models.move_to_end(job_id)
            return self._models[job_id]
        try:
            job_dir = get_safe_job_storage_dir(job_id, storage_root=self.storage_root)
            model_path = job_dir / "model.pdb"
            if model_path.is_file():
                pdb_text = model_path.read_text(encoding="utf-8")
                self._cache_model_pdb(job_id, pdb_text)
                return pdb_text
        except Exception:
            return None
        return None

    def list_jobs(self) -> List[HomologyV2JobStatusResponse]:
        """List all tracked jobs in memory and any persisted jobs on disk."""
        if self.storage_root.is_dir():
            for child in self.storage_root.iterdir():
                if child.is_dir() and (child / "report.json").is_file():
                    if child.name not in self._statuses:
                        self.get_job_status(child.name)
        jobs = list(self._statuses.values())
        jobs.sort(key=lambda j: j.created_at, reverse=True)
        return jobs

    def list_job_summaries(self) -> List[HomologyV2JobSummaryResponse]:
        """Return lightweight job summaries without PDB coordinates or per-residue arrays."""
        jobs = self.list_jobs()
        summaries: List[HomologyV2JobSummaryResponse] = []
        for j in jobs:
            rep = self._reports.get(j.job_id)
            qm = j.quality_metrics
            summaries.append(
                HomologyV2JobSummaryResponse(
                    job_id=j.job_id,
                    short_job_id=j.job_id[:8],
                    label=rep.label if rep is not None else None,
                    protein_id=rep.protein_id if rep is not None else None,
                    lifecycle_status=j.lifecycle_status,
                    progress_percent=j.progress_percent,
                    status_message=j.status_message,
                    target_length=j.target_length,
                    selected_template=j.selected_template,
                    template_pdb_id=j.template_pdb_id,
                    template_chain_id=j.template_chain_id,
                    label_chain_id=j.label_chain_id,
                    sequence_identity_percent=j.sequence_identity_percent,
                    sequence_coverage_percent=j.sequence_coverage_percent,
                    modelled_target_completeness_percent=(
                        qm.modelled_target_completeness_percent
                        if qm is not None and qm.modelled_target_completeness_percent is not None
                        else (
                            rep.structural_validation.modelled_coverage_of_target_percent
                            if rep is not None and rep.structural_validation is not None
                            else None
                        )
                    ),
                    selection_mode=j.selection_mode,
                    engine_name=j.engine_name,
                    model_available=j.model_available,
                    generated_structure_id=j.generated_structure_id,
                    structure_reference=j.structure_reference,
                    error_message=j.error_message,
                    created_at=j.created_at,
                    completed_at=j.completed_at,
                    execution_duration_seconds=j.execution_duration_seconds,
                )
            )
        return summaries

    async def evaluate_job_quality_and_benchmark(
        self,
        job_id: str,
        benchmark_req: HomologyV2BenchmarkRequest,
    ) -> HomologyV2ModellingReport:
        """
        Run independent model-quality assessment (QMEANDisCo/QMEAN4/6 + OpenStructure/MolProbity
        stereochemistry & Ramachandran) and actual structural-accuracy benchmarking (TM-score,
        lDDT, Backbone lDDT, GDT-TS, C-alpha RMSD via `ost compare-structures`) on an existing
        completed V2 modelling job without modifying the generated model coordinates.
        Persists the updated report to disk.
        """
        report = self.get_job_report(job_id)
        if report is None:
            raise LookupError(f"Homology V2 modelling job '{job_id}' not found.")

        model_pdb = self.get_job_model_pdb(job_id)
        if not model_pdb or not report.model_available:
            raise RuntimeError(
                f"Generated model coordinates are not available for job '{job_id}' "
                f"(status: {report.lifecycle_status.value})."
            )

        with self.pin_job(job_id):
            ind_quality, bench_report = await evaluate_model_quality_and_benchmark(
                model_pdb_text=model_pdb,
                template_pdb_id=report.template_pdb_id,
                benchmark_req=benchmark_req,
                rcsb_adapter=self.pipeline.rcsb_adapter,
                client=self._http_client,
                engine=self.pipeline.engine,
            )

        # Update quality_metrics with QMEAN score if QMEAN completed
        updated_qm = report.quality_metrics
        if updated_qm is not None and ind_quality.qmean.status == "completed":
            updated_qm = updated_qm.model_copy(
                update={
                    "qmean_score": ind_quality.qmean.qmeandisco_global,
                    "gmean_score": ind_quality.qmean.qmean4_norm_score,
                    "z_score": ind_quality.qmean.qmean4_z_score,
                }
            )

        updated_report = report.model_copy(
            update={
                "quality_metrics": updated_qm,
                "independent_quality": ind_quality,
                "accuracy_benchmark": bench_report,
            }
        )
        self._reports[job_id] = updated_report

        # Persist updated report.json without touching model.pdb
        await asyncio.to_thread(
            save_job_artifacts,
            job_id,
            updated_report,
            None,
            None,
            None,
            self.storage_root,
        )

        # Refresh cached status response
        curr_status = self.get_job_status(job_id)
        if curr_status is not None:
            self._statuses[job_id] = curr_status.model_copy(
                update={
                    "quality_metrics": updated_qm,
                    "independent_quality": ind_quality,
                    "accuracy_benchmark": bench_report,
                }
            )

        return updated_report

    def recover_interrupted_jobs(self) -> int:
        """
        Mark any persisted non-terminal jobs (e.g. left in MODELING after a crash/restart)
        as FAILED if no active background task owns them.
        """
        recovered = 0
        if not self.storage_root.is_dir():
            return 0
        for child in self.storage_root.iterdir():
            if not child.is_dir():
                continue
            job_id = child.name
            if self.is_job_active(job_id):
                continue
            report = self._load_report_from_disk(job_id)
            if report is None:
                continue
            if report.lifecycle_status not in (
                ModellingLifecycleStatus.COMPLETED,
                ModellingLifecycleStatus.FAILED,
                ModellingLifecycleStatus.UNAVAILABLE,
            ):
                err_msg = "Homology modelling job was interrupted by a backend restart."
                updated = report.model_copy(
                    update={
                        "lifecycle_status": ModellingLifecycleStatus.FAILED,
                        "status_message": err_msg,
                        "error_message": err_msg,
                        "errors": list(report.errors) + [err_msg],
                        "model_available": False,
                        "completed_at": datetime.now(timezone.utc),
                    }
                )
                save_job_artifacts(job_id, updated, None, None, None, self.storage_root)
                self._reports[job_id] = updated
                self._statuses.pop(job_id, None)
                recovered += 1
        return recovered

    def cleanup_expired_jobs(self, retention_days: Optional[float] = None) -> Dict[str, int]:
        """
        Remove heavy coordinate/intermediate artifacts (`model.pdb`, `template.pdb`, `alignment.fasta`)
        for terminal jobs older than `retention_days`, while preserving `report.json` metadata and errors.
        Never touches active jobs or pinned downloads/assessments.
        """
        days = self.retention_days if retention_days is None else retention_days
        if days <= 0 or not self.storage_root.is_dir():
            return {"expired_jobs": 0, "files_removed": 0, "bytes_freed": 0}

        cutoff = time.time() - (days * 86400.0)
        expired_jobs = 0
        files_removed = 0
        bytes_freed = 0

        for child in self.storage_root.iterdir():
            if not child.is_dir():
                continue
            job_id = child.name
            if self.is_job_active(job_id):
                continue
            report_path = child / "report.json"
            if not report_path.is_file():
                continue
            try:
                if report_path.stat().st_mtime > cutoff:
                    continue
                report = self._load_report_from_disk(job_id)
                if report is None:
                    continue
                if report.lifecycle_status not in (
                    ModellingLifecycleStatus.COMPLETED,
                    ModellingLifecycleStatus.FAILED,
                    ModellingLifecycleStatus.UNAVAILABLE,
                ):
                    continue

                removed_here = 0
                for fname in ("model.pdb", "template.pdb", "alignment.fasta"):
                    fpath = child / fname
                    if fpath.is_file():
                        bytes_freed += fpath.stat().st_size
                        fpath.unlink()
                        files_removed += 1
                        removed_here += 1

                if removed_here > 0:
                    expired_jobs += 1
                    self._models.pop(job_id, None)
                    updated = report.model_copy(
                        update={
                            "model_available": False,
                            "status_message": (
                                f"{report.status_message} "
                                f"(Coordinate artifacts expired after {days:.0f}-day retention; report preserved.)"
                            ),
                        }
                    )
                    save_job_artifacts(job_id, updated, None, None, None, self.storage_root)
                    self._reports[job_id] = updated
                    self._statuses.pop(job_id, None)
            except Exception as exc:
                logger.warning(f"Retention cleanup skipped job '{job_id}': {exc}")

        return {
            "expired_jobs": expired_jobs,
            "files_removed": files_removed,
            "bytes_freed": bytes_freed,
        }

    def cleanup_orphaned_temp_dirs(self, max_age_hours: Optional[float] = None) -> int:
        """Remove orphaned ProMod3/OpenStructure temp directories older than `max_age_hours`."""
        hours = self.temp_max_age_hours if max_age_hours is None else max_age_hours
        if hours <= 0:
            return 0
        cutoff = time.time() - (hours * 3600.0)
        tmp_root = Path(tempfile.gettempdir())
        removed = 0
        prefixes = ("rf_homology_v2", "rf_stereo_", "rf_ost_bench_")
        try:
            for entry in tmp_root.iterdir():
                if not entry.is_dir() or not entry.name.startswith(prefixes):
                    continue
                try:
                    if entry.stat().st_mtime < cutoff:
                        shutil.rmtree(entry, ignore_errors=True)
                        removed += 1
                except Exception:
                    continue
        except Exception:
            pass
        return removed

    async def cancel_pending_jobs(self) -> int:
        """Cancel any active background modelling tasks during application shutdown."""
        cancelled = 0
        for task in list(self._tasks.values()):
            if not task.done():
                task.cancel()
                cancelled += 1
        if cancelled:
            await asyncio.gather(*self._tasks.values(), return_exceptions=True)
        return cancelled


# Default singleton V2 job manager
global_homology_manager_v2 = HomologyJobManagerV2()
