"""
End-to-end Homology Modelling V2 pipeline orchestrating:
1. Target sequence validation
2. Template retrieval / acceptance & chain extraction
3. Coordinate-bearing sequence extraction & missing-residue diagnostics
4. BLOSUM62 target-template alignment & suitability evaluation
5. ProMod3 3D coordinate generation in WSL2 (non-blocking via thread executor)
6. Biopython & Reading Frame geometric/syntax quality assessment
7. Durable artifact storage (model.pdb, alignment.fasta, template.pdb, report.json)
"""

from __future__ import annotations

import re
import time
import asyncio
import logging
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional, Callable, Tuple, List
import httpx

from app.config import get_settings
from app.bio.protein import validate_protein_sequence
from app.bio.structure.adapters import RCSBAdapter
from app.bio.structure.models import (
    ModellingLifecycleStatus,
    DISCLAIMER_HOMOLOGY_ON_DEMAND,
)
from app.bio.structure.homology import validate_and_configure_aligner
from app.bio.structure.homology_v2.promod3_engine import ProMod3Engine
from app.bio.structure.homology_v2.schemas import (
    TemplatePreparationResult,
    TemplateAlignmentEvaluation,
    EvaluatedTemplateCandidateSummary,
    HomologyV2JobSubmitRequest,
    HomologyV2ModellingReport,
)
from app.bio.structure.homology_v2.template_selection import (
    InvalidPDBIdentifierError,
    IncompatibleAlignmentError,
    validate_pdb_id,
    validate_chain_id,
    prepare_template_structure,
    evaluate_template_alignment,
    build_evaluated_candidate_summary,
    select_best_template_from_rcsb,
)
from app.bio.structure.homology_v2.quality_assessment import assess_generated_model

logger = logging.getLogger(__name__)

_SAFE_JOB_ID_REGEX = re.compile(r"^[A-Za-z0-9_-]{6,64}$")

ProgressCallback = Callable[[ModellingLifecycleStatus, int, str], None]


def resolve_storage_root(custom_storage_dir: Optional[str] = None) -> Path:
    """
    Resolve the durable storage root directory for Homology V2 artifacts.
    Defaults to `<backend_root>/storage/homology_v2`.
    """
    settings = get_settings()
    configured = custom_storage_dir or getattr(settings, "HOMOLOGY_V2_STORAGE_DIR", "storage/homology_v2")
    p = Path(configured)
    if not p.is_absolute():
        # parents[4] of backend/app/bio/structure/homology_v2/modelling_pipeline.py is backend/
        backend_root = Path(__file__).resolve().parents[4]
        p = backend_root / p
    p.mkdir(parents=True, exist_ok=True)
    return p.resolve()


def get_safe_job_storage_dir(job_id: str, storage_root: Optional[Path] = None) -> Path:
    """
    Return the validated job-specific storage directory inside `storage_root`.
    Prevents path traversal and filename injection.
    """
    if not job_id or not _SAFE_JOB_ID_REGEX.match(job_id):
        raise ValueError(f"Unsafe or invalid job identifier: '{job_id}'.")

    root = (storage_root or resolve_storage_root()).resolve()
    job_dir = (root / job_id).resolve()
    if not job_dir.is_relative_to(root):
        raise ValueError("Path traversal detected in job storage path.")
    return job_dir


def save_job_artifacts(
    job_id: str,
    report: HomologyV2ModellingReport,
    model_pdb_text: Optional[str] = None,
    template_pdb_text: Optional[str] = None,
    alignment_fasta_text: Optional[str] = None,
    storage_root: Optional[Path] = None,
) -> Path:
    """
    Persist durable modelling artifacts to `backend/storage/homology_v2/{job_id}/`:
      - model.pdb
      - alignment.fasta
      - template.pdb
      - report.json
    """
    job_dir = get_safe_job_storage_dir(job_id, storage_root=storage_root)
    job_dir.mkdir(parents=True, exist_ok=True)

    if model_pdb_text:
        (job_dir / "model.pdb").write_text(model_pdb_text, encoding="utf-8")
    if template_pdb_text:
        (job_dir / "template.pdb").write_text(template_pdb_text, encoding="utf-8")
    if alignment_fasta_text:
        (job_dir / "alignment.fasta").write_text(alignment_fasta_text, encoding="utf-8")

    (job_dir / "report.json").write_text(
        report.model_dump_json(indent=2),
        encoding="utf-8",
    )
    return job_dir


class HomologyModellingPipelineV2:
    """
    Coordinates the complete V2 homology modelling workflow using ProMod3.
    """

    def __init__(
        self,
        engine: Optional[ProMod3Engine] = None,
        rcsb_adapter: Optional[RCSBAdapter] = None,
        storage_dir: Optional[str] = None,
    ):
        settings = get_settings()
        env_path = getattr(settings, "PROMOD3_CONDA_ENV_PATH", "/opt/rf_tools/env")
        wsl_distro = getattr(settings, "WSL_DISTRO_NAME", "Ubuntu-24.04")
        self.engine = engine or ProMod3Engine(wsl_distro=wsl_distro, conda_env_path=env_path)
        self.rcsb_adapter = rcsb_adapter or RCSBAdapter()
        self.storage_root = resolve_storage_root(storage_dir)

    def validate_submission_request(
        self,
        request: HomologyV2JobSubmitRequest,
    ) -> Tuple[str, str, str]:
        """
        Perform synchronous pre-flight validation of target sequence, PDB ID, and chain ID.
        Returns (clean_target_sequence, clean_pdb_id, clean_chain_id).
        """
        val_target = validate_protein_sequence(request.target_sequence)
        if not val_target.is_valid or not val_target.clean_sequence:
            err_msg = "; ".join(val_target.errors) if val_target.errors else "Invalid target protein sequence."
            raise ValueError(f"Invalid target protein sequence: {err_msg}")

        clean_target = val_target.clean_sequence
        has_raw_pdb = bool(request.template_pdb_text and request.template_pdb_text.strip())
        min_len = 1 if has_raw_pdb else 5
        if len(clean_target) < min_len:
            raise ValueError(f"Target protein sequence must be at least {min_len} amino acids long for homology modelling.")

        raw_pdb_id = request.template_pdb_id
        raw_chain_id = request.template_chain_id
        if not raw_pdb_id and getattr(request, "template_id", None):
            parts = str(request.template_id).split("_", 1)
            raw_pdb_id = parts[0]
            if len(parts) > 1 and parts[1].strip():
                raw_chain_id = parts[1].strip()

        if not raw_pdb_id and not has_raw_pdb:
            raise InvalidPDBIdentifierError(
                "Either 'template_pdb_id', 'template_pdb_text', or 'auto_select_template=True' must be provided."
            )

        clean_pdb_id = validate_pdb_id(raw_pdb_id, allow_custom=has_raw_pdb)
        clean_chain_id = validate_chain_id(raw_chain_id)
        return clean_target, clean_pdb_id, clean_chain_id

    async def prepare_and_evaluate_with_selection(
        self,
        request: HomologyV2JobSubmitRequest,
        client: Optional[httpx.AsyncClient] = None,
    ) -> Tuple[
        str,
        TemplatePreparationResult,
        TemplateAlignmentEvaluation,
        str,
        str,
        List[EvaluatedTemplateCandidateSummary],
    ]:
        """
        Validate target sequence and alignment configuration, then either:
          - Prepare and evaluate a manually specified template, OR
          - Automatically search RCSB PDB, rank top candidates, and select the best suitable template
            when `auto_select_template=True` and no manual template was supplied.
        Returns (clean_target, template_prep, alignment_eval, selection_mode, selection_reason, evaluated_candidates).
        """
        val_target = validate_protein_sequence(request.target_sequence)
        if not val_target.is_valid or not val_target.clean_sequence:
            err_msg = "; ".join(val_target.errors) if val_target.errors else "Invalid target protein sequence."
            raise ValueError(f"Invalid target protein sequence: {err_msg}")

        clean_target = val_target.clean_sequence
        has_raw_pdb = bool(request.template_pdb_text and request.template_pdb_text.strip())
        min_len = 1 if has_raw_pdb else 5
        if len(clean_target) < min_len:
            raise ValueError(
                f"Target protein sequence must be at least {min_len} amino acids long for homology modelling."
            )

        # Pre-validate alignment parameters
        validate_and_configure_aligner(
            target_sequence=clean_target,
            template_sequence=clean_target,
            substitution_matrix=request.substitution_matrix,
            alignment_mode=request.alignment_mode,
            free_terminal_gaps=request.free_terminal_gaps,
            gap_open_penalty=request.gap_open_penalty,
            gap_extend_penalty=request.gap_extend_penalty,
        )

        raw_pdb_id = request.template_pdb_id
        if not raw_pdb_id and getattr(request, "template_id", None):
            raw_pdb_id = str(request.template_id).split("_", 1)[0]

        if not raw_pdb_id and not has_raw_pdb and request.auto_select_template:
            template_prep, alignment_eval, evaluated_candidates, selection_reason = (
                await select_best_template_from_rcsb(
                    target_sequence=clean_target,
                    rcsb_adapter=self.rcsb_adapter,
                    client=client,
                    engine=self.engine,
                    max_candidates=request.max_template_candidates,
                    substitution_matrix=request.substitution_matrix,
                    alignment_mode=request.alignment_mode,
                    free_terminal_gaps=request.free_terminal_gaps,
                    gap_open_penalty=request.gap_open_penalty,
                    gap_extend_penalty=request.gap_extend_penalty,
                )
            )
            return (
                clean_target,
                template_prep,
                alignment_eval,
                "auto_rcsb",
                selection_reason,
                evaluated_candidates,
            )

        clean_target, clean_pdb_id, clean_chain_id = self.validate_submission_request(request)

        template_prep = await prepare_template_structure(
            template_pdb_id=clean_pdb_id,
            template_chain_id=clean_chain_id,
            template_pdb_text=request.template_pdb_text,
            rcsb_adapter=self.rcsb_adapter,
            client=client,
            engine=self.engine,
        )

        alignment_eval = evaluate_template_alignment(
            target_sequence=clean_target,
            template_prep=template_prep,
            substitution_matrix=request.substitution_matrix,
            alignment_mode=request.alignment_mode,
            free_terminal_gaps=request.free_terminal_gaps,
            gap_open_penalty=request.gap_open_penalty,
            gap_extend_penalty=request.gap_extend_penalty,
        )

        if not alignment_eval.is_suitable:
            raise IncompatibleAlignmentError(
                f"Template alignment unsuitable for homology modelling: {alignment_eval.suitability_reason}"
            )

        summary = build_evaluated_candidate_summary(
            template_prep=template_prep,
            alignment_eval=alignment_eval,
            rank=1,
            selected=True,
        )
        selection_reason = (
            f"Manually selected template {alignment_eval.template_id} "
            f"({alignment_eval.global_identity_percent:.1f}% global identity, "
            f"{alignment_eval.aligned_identity_percent:.1f}% aligned identity, "
            f"{alignment_eval.target_coverage_percent:.1f}% target coverage, "
            f"composite score {alignment_eval.composite_template_score:.2f})."
        )
        return (
            clean_target,
            template_prep,
            alignment_eval,
            "manual",
            selection_reason,
            [summary],
        )

    async def prepare_and_evaluate(
        self,
        request: HomologyV2JobSubmitRequest,
        client: Optional[httpx.AsyncClient] = None,
    ) -> Tuple[str, TemplatePreparationResult, TemplateAlignmentEvaluation]:
        """
        Steps 1-8: Validate target sequence, retrieve or accept template PDB, extract selected
        protein chain, extract coordinate-bearing sequence, and evaluate alignment.
        Raises domain exceptions immediately on invalid input, unknown template, missing chain,
        or unsuitable alignment.
        """
        clean_target, template_prep, alignment_eval, _, _, _ = (
            await self.prepare_and_evaluate_with_selection(request=request, client=client)
        )
        return clean_target, template_prep, alignment_eval

    async def execute_modelling_stage(
        self,
        job_id: str,
        request: HomologyV2JobSubmitRequest,
        clean_target: str,
        template_prep: TemplatePreparationResult,
        alignment_eval: TemplateAlignmentEvaluation,
        created_at: Optional[datetime] = None,
        start_perf: Optional[float] = None,
        on_progress: Optional[ProgressCallback] = None,
        selection_mode: str = "manual",
        selection_reason: Optional[str] = None,
        evaluated_candidates: Optional[List[EvaluatedTemplateCandidateSummary]] = None,
    ) -> Tuple[HomologyV2ModellingReport, Optional[str]]:
        """
        Steps 9-15: Execute ProMod3 in WSL2, run Biopython and Reading Frame structural quality
        assessments, persist durable artifacts to `backend/storage/homology_v2/{job_id}/`,
        and return the final report and PDB coordinates.
        """
        t0 = start_perf if start_perf is not None else time.perf_counter()
        job_created_at = created_at or datetime.now(timezone.utc)
        warnings: List[str] = list(template_prep.warnings) + list(alignment_eval.warnings)
        errors: List[str] = []
        cand_list = (
            list(evaluated_candidates)
            if evaluated_candidates is not None
            else [build_evaluated_candidate_summary(template_prep, alignment_eval, rank=1, selected=True)]
        )
        sel_reason = selection_reason or (
            f"Manually selected template {alignment_eval.template_id} "
            f"(composite score {alignment_eval.composite_template_score:.2f})."
        )

        struct_chain_header = f"template.{template_prep.resolved_auth_chain_id}"
        alignment_fasta_text = (
            f">target\n{alignment_eval.aligned_target_sequence}\n"
            f">{struct_chain_header}\n{alignment_eval.aligned_template_sequence}\n"
        )

        def _notify(state: ModellingLifecycleStatus, pct: int, msg: str) -> None:
            if on_progress:
                try:
                    on_progress(state, pct, msg)
                except Exception:
                    pass

        try:
            engine_ok = await asyncio.to_thread(self.engine.is_available)
            if not engine_ok:
                duration = round(time.perf_counter() - t0, 3)
                err = "ProMod3 modelling engine in WSL2 is not available on this server."
                report = HomologyV2ModellingReport(
                    job_id=job_id,
                    lifecycle_status=ModellingLifecycleStatus.UNAVAILABLE,
                    status_message=err,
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
                    selection_reason=sel_reason,
                    evaluated_candidates=cand_list,
                    template_preparation=template_prep,
                    alignment_evaluation=alignment_eval,
                    model_available=False,
                    warnings=warnings,
                    errors=[err],
                    error_message=err,
                    created_at=job_created_at,
                    completed_at=datetime.now(timezone.utc),
                    execution_duration_seconds=duration,
                )
                await asyncio.to_thread(
                    save_job_artifacts,
                    job_id,
                    report,
                    None,
                    template_prep.extracted_chain_pdb_text,
                    alignment_fasta_text,
                    self.storage_root,
                )
                return report, None

            _notify(
                ModellingLifecycleStatus.MODELING,
                65,
                "Running ProMod3 3D backbone, loop, side-chain, and energy minimization pipeline...",
            )

            model_pdb_text, _ = await asyncio.to_thread(
                self.engine.build_model,
                clean_target,
                alignment_eval.candidate,
                template_prep.extracted_chain_pdb_text,
            )

            _notify(
                ModellingLifecycleStatus.MODELING,
                85,
                "Validating generated 3D coordinates and peptide bond geometry...",
            )

            structural_assessment, quality_metrics = await asyncio.to_thread(
                assess_generated_model,
                model_pdb_text,
                clean_target,
                "A",
                alignment_eval.target_start,
                alignment_eval.target_end,
                alignment_eval.sequence_identity_percent,
                alignment_eval.target_coverage_percent,
                alignment_eval.template_id,
            )
            warnings.extend(structural_assessment.warnings)

            if not structural_assessment.is_valid:
                duration = round(time.perf_counter() - t0, 3)
                err = f"Generated model failed structural quality validation: {structural_assessment.quality_summary}"
                errors.extend(structural_assessment.errors or [err])
                report = HomologyV2ModellingReport(
                    job_id=job_id,
                    lifecycle_status=ModellingLifecycleStatus.FAILED,
                    status_message=err,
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
                    selection_reason=sel_reason,
                    evaluated_candidates=cand_list,
                    template_preparation=template_prep,
                    alignment_evaluation=alignment_eval,
                    quality_metrics=quality_metrics,
                    structural_validation=structural_assessment,
                    model_available=False,
                    warnings=warnings,
                    errors=errors,
                    error_message=err,
                    created_at=job_created_at,
                    completed_at=datetime.now(timezone.utc),
                    execution_duration_seconds=duration,
                )
                await asyncio.to_thread(
                    save_job_artifacts,
                    job_id,
                    report,
                    model_pdb_text,
                    template_prep.extracted_chain_pdb_text,
                    alignment_fasta_text,
                    self.storage_root,
                )
                return report, None

            duration = round(time.perf_counter() - t0, 3)
            generated_id = f"PM3-{template_prep.pdb_id}-{template_prep.resolved_auth_chain_id}-{job_id[:8].upper()}"
            logical_ref = f"homology_v2/{job_id}/model.pdb"

            report = HomologyV2ModellingReport(
                job_id=job_id,
                generated_structure_id=generated_id,
                lifecycle_status=ModellingLifecycleStatus.COMPLETED,
                status_message="ProMod3 homology model generated and validated successfully.",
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
                selection_reason=sel_reason,
                evaluated_candidates=cand_list,
                template_preparation=template_prep,
                alignment_evaluation=alignment_eval,
                quality_metrics=quality_metrics,
                structural_validation=structural_assessment,
                storage_reference=logical_ref,
                model_available=True,
                warnings=warnings,
                errors=[],
                error_message=None,
                disclaimer=DISCLAIMER_HOMOLOGY_ON_DEMAND,
                created_at=job_created_at,
                completed_at=datetime.now(timezone.utc),
                execution_duration_seconds=duration,
            )

            await asyncio.to_thread(
                save_job_artifacts,
                job_id,
                report,
                model_pdb_text,
                template_prep.extracted_chain_pdb_text,
                alignment_fasta_text,
                self.storage_root,
            )

            _notify(
                ModellingLifecycleStatus.COMPLETED,
                100,
                "ProMod3 homology model generated and validated successfully.",
            )
            return report, model_pdb_text

        except Exception as e:
            duration = round(time.perf_counter() - t0, 3)
            err_msg = str(e)
            logger.error(f"Homology V2 modelling stage failed for job {job_id}: {err_msg}")
            errors.append(err_msg)

            report = HomologyV2ModellingReport(
                job_id=job_id,
                lifecycle_status=ModellingLifecycleStatus.FAILED,
                status_message=f"Homology modelling failed: {err_msg}",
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
                selection_reason=sel_reason,
                evaluated_candidates=cand_list,
                template_preparation=template_prep,
                alignment_evaluation=alignment_eval,
                model_available=False,
                warnings=warnings,
                errors=errors,
                error_message=err_msg,
                created_at=job_created_at,
                completed_at=datetime.now(timezone.utc),
                execution_duration_seconds=duration,
            )
            try:
                await asyncio.to_thread(
                    save_job_artifacts,
                    job_id,
                    report,
                    None,
                    template_prep.extracted_chain_pdb_text,
                    alignment_fasta_text,
                    self.storage_root,
                )
            except Exception as save_err:
                logger.warning(f"Could not save failure report for job {job_id}: {save_err}")

            return report, None

    async def run_pipeline(
        self,
        job_id: str,
        request: HomologyV2JobSubmitRequest,
        created_at: Optional[datetime] = None,
        on_progress: Optional[ProgressCallback] = None,
        client: Optional[httpx.AsyncClient] = None,
    ) -> Tuple[HomologyV2ModellingReport, Optional[str]]:
        """
        Execute the full 15-step V2 homology modelling workflow end-to-end.
        """
        start_perf = time.perf_counter()
        job_created_at = created_at or datetime.now(timezone.utc)
        clean_target, template_prep, alignment_eval, sel_mode, sel_reason, eval_cands = (
            await self.prepare_and_evaluate_with_selection(
                request=request,
                client=client,
            )
        )
        return await self.execute_modelling_stage(
            job_id=job_id,
            request=request,
            clean_target=clean_target,
            template_prep=template_prep,
            alignment_eval=alignment_eval,
            created_at=job_created_at,
            start_perf=start_perf,
            on_progress=on_progress,
            selection_mode=sel_mode,
            selection_reason=sel_reason,
            evaluated_candidates=eval_cands,
        )
