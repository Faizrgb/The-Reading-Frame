"""
AMR Multi-Resource Orchestrator.
Coordinates dynamic capability checking, concurrent sandboxed adapter execution,
unadulterated raw evidence collection, and manifest lifecycle tracking.
"""

from __future__ import annotations

import asyncio
import re
import uuid
from typing import List, Dict, Any, Optional

from app.models_amr import (
    AMRInput,
    AnalysisManifest,
    AuthoritativeAnalysisSummary,
    DatabaseComparisonRecord,
    ResourceExecutionOutcome,
    ResourceExecutionStatus,
    ResourceState,
    RawSourceObservation,
    NormalizedSourceEvidence,
    ReconciledFinding,
    AMRProvenance,
    SourceEvidenceStatus,
    _utcnow,
)
from app.bio.amr.registry import amr_registry
from app.bio.amr.adapters.base import BaseAMREngineAdapter
from app.bio.amr.adapters.amrfinder import AMRFinderPlusAdapter
from app.bio.amr.adapters.card_rgi import CARDRGIAdapter
from app.bio.amr.adapters.resfinder import ResFinderAdapter
from app.bio.amr.adapters.megares import MEGAResAdapter
from app.bio.amr.normalization import amr_normalizer
from app.bio.amr.interpretation import amr_interpretation_engine


class AMROrchestrator:
    """
    AMR Analysis Orchestrator managing multi-engine asynchronous dispatch,
    fault-tolerant isolation, and evidence layer progression.
    """

    def __init__(self):
        self._adapters: Dict[str, BaseAMREngineAdapter] = {}
        # Register standard verified engine adapters
        self.register_adapter(AMRFinderPlusAdapter())
        self.register_adapter(CARDRGIAdapter())
        self.register_adapter(ResFinderAdapter())
        self.register_adapter(MEGAResAdapter())

    def register_adapter(self, adapter: BaseAMREngineAdapter) -> None:
        """Registers an engine adapter with the orchestrator."""
        self._adapters[adapter.resource_id] = adapter

    def get_adapter(self, resource_id: str) -> Optional[BaseAMREngineAdapter]:
        """Retrieves registered adapter by resource ID."""
        return self._adapters.get(resource_id)

    async def analyze(
        self,
        input_data: AMRInput,
        sequence_content: Optional[str] = None,
        requested_resources: Optional[List[str]] = None,
        parameters: Optional[Dict[str, Any]] = None,
    ) -> Dict[str, Any]:
        """
        Executes the AMR Analysis Lifecycle:
        1. Evaluates capability registry for applicable resources.
        2. Filters by user-requested resources.
        3. Initializes the AnalysisManifest.
        4. Concurrently executes adapters with total failure isolation.
        5. Captures raw unadulterated observations.
        6. Updates manifest status and returns raw-to-findings hierarchy.
        """
        analysis_id = f"amr_run_{uuid.uuid4().hex[:8]}"
        if parameters is None:
            parameters = {}

        # 1. Resource Capability Discovery & Selection
        applicable_caps = amr_registry.get_applicable_resources(input_data.input_type)
        applicable_ids = [cap.resource_id for cap in applicable_caps]
        # Include registered adapters or aliases
        for k in self._adapters.keys():
            if k not in applicable_ids:
                applicable_ids.append(k)

        if requested_resources:
            selected_ids = [rid for rid in requested_resources if rid in applicable_ids]
            unsupported_requested = [rid for rid in requested_resources if rid not in applicable_ids]
        else:
            selected_ids = list(applicable_ids)
            unsupported_requested = []

        from app.config import get_settings
        from app.bio.amr.canonical_registry import normalize_organism_for_tools
        from app.bio.amr.reconciliation import AMRReconciliationEngine

        settings = get_settings()
        organism = parameters.get("organism") or parameters.get("species") or None
        org_info = normalize_organism_for_tools(organism)
        effective_evalue = float(
            parameters["evalue"] if parameters.get("evalue") is not None else getattr(settings, "AMR_MEGARES_EVALUE_MAX", 1e-5)
        )
        effective_ident = parameters.get("ident_min") if parameters.get("ident_min") is not None else parameters.get("identity_min")
        effective_cov = parameters.get("coverage_min") if parameters.get("coverage_min") is not None else parameters.get("min_cov")
        clustering_window_bp = int(getattr(settings, "AMR_SPATIAL_CLUSTERING_WINDOW_BP", 100))

        # Normalized dispatch parameters shared consistently across all adapters
        dispatch_params: Dict[str, Any] = {
            **parameters,
            "evalue": effective_evalue,
        }
        if organism:
            dispatch_params["organism"] = org_info["amrfinder_organism"] or organism
            dispatch_params["species"] = org_info["pointfinder_species"] or organism
        if effective_ident is not None:
            dispatch_params["ident_min"] = effective_ident
            dispatch_params["identity_min"] = effective_ident
        if effective_cov is not None:
            dispatch_params["coverage_min"] = effective_cov
            dispatch_params["min_cov"] = effective_cov

        resolved_params: Dict[str, Any] = {
            **parameters,
            "analysis_mode": "protein" if "protein" in (input_data.input_type or "").lower() else "nucleotide",
            "input_sequence_id": input_data.sequence_id,
            "input_sequence_hash": input_data.sequence_hash,
            "organism": organism,
            "amrfinder_organism_normalized": org_info["amrfinder_organism"],
            "pointfinder_species_normalized": org_info["pointfinder_species"],
            "tier_a_ref_coverage_percent": float(getattr(settings, "AMR_TIER_A_REF_COVERAGE_PERCENT", 80.0)),
            "tier_b_ref_coverage_percent": float(getattr(settings, "AMR_TIER_B_REF_COVERAGE_PERCENT", 50.0)),
            "full_coverage_heuristic_percent": float(getattr(settings, "AMR_FULL_COVERAGE_HEURISTIC_PERCENT", 90.0)),
            "min_identity_percent": float(getattr(settings, "AMR_MIN_IDENTITY_PERCENT", 80.0)),
            "megares_evalue_max": effective_evalue,
            "hsp_max_gap_bp": int(getattr(settings, "AMR_HSP_MAX_GAP_BP", 150)),
            "hsp_max_overlap_bp": int(getattr(settings, "AMR_HSP_MAX_OVERLAP_BP", 50)),
            "spatial_clustering_window_bp": clustering_window_bp,
        }

        manifest = AnalysisManifest(
            analysis_id=analysis_id,
            input_id=input_data.sequence_id,
            input_hash=input_data.sequence_hash,
            organism=organism,
            selected_resources=selected_ids + unsupported_requested,
            applicable_resources=applicable_ids,
            completed_resources=[],
            unavailable_resources=list(unsupported_requested),
            failed_resources=[],
            active_resources=[],
            resource_versions={},
            engine_versions={},
            parameters=resolved_params,
            timestamp_start=_utcnow(),
            final_status=ResourceState.RUNNING,
        )

        # 2. Resource Dispatch (Async concurrent execution with failure isolation & preflight diagnostics)
        raw_observations: List[RawSourceObservation] = []
        preflight_reasons: Dict[str, str] = {}
        preflight_states: Dict[str, str] = {}
        db_release_dates: Dict[str, str] = {}
        db_fingerprints: Dict[str, str] = {}
        lock = asyncio.Lock()

        async def run_adapter_isolated(rid: str) -> None:
            adapter = self._adapters.get(rid)
            if not adapter:
                async with lock:
                    preflight_reasons[rid] = f"No adapter registered for resource '{rid}'."
                    preflight_states[rid] = "DEPENDENCY_MISSING"
                    if rid not in manifest.unavailable_resources:
                        manifest.unavailable_resources.append(rid)
                return

            try:
                status = await adapter.check_availability()
                if status != ResourceState.AVAILABLE:
                    async with lock:
                        preflight_reasons[rid] = (
                            adapter.get_last_preflight_reason()
                            if hasattr(adapter, "get_last_preflight_reason")
                            else f"Resource '{rid}' availability check returned {status.value}."
                        )
                        preflight_states[rid] = (
                            adapter.get_last_preflight_state()
                            if hasattr(adapter, "get_last_preflight_state")
                            else "UNAVAILABLE"
                        )
                        if rid not in manifest.unavailable_resources:
                            manifest.unavailable_resources.append(rid)
                    return

                version_info = await adapter.get_version_info()
                async with lock:
                    manifest.engine_versions[rid] = version_info.get("engine_version", "UNAVAILABLE")
                    manifest.resource_versions[rid] = version_info.get("database_version", "UNAVAILABLE")
                    db_release_dates[rid] = version_info.get("release_date", "UNAVAILABLE")
                    db_fingerprints[rid] = version_info.get("database_fingerprint", "UNAVAILABLE")
                    preflight_states[rid] = "INSTALLED_AND_READY"

                observations = await adapter.analyze(
                    input_data=input_data,
                    parameters=dispatch_params,
                    sequence_content=sequence_content,
                )

                async with lock:
                    raw_observations.extend(observations)
                    has_valid_run = any(
                        obs.status in (
                            SourceEvidenceStatus.REPORTED,
                            SourceEvidenceStatus.NEGATIVE,
                            SourceEvidenceStatus.NOT_REPORTED,
                        )
                        for obs in observations
                    )
                    has_unavailable = any(
                        obs.status == SourceEvidenceStatus.UNAVAILABLE
                        for obs in observations
                    )
                    has_failed = any(
                        obs.status == SourceEvidenceStatus.FAILED
                        for obs in observations
                    )

                    if has_valid_run:
                        if rid not in manifest.completed_resources:
                            manifest.completed_resources.append(rid)
                        preflight_states[rid] = "COMPLETED_SUCCESSFULLY"
                    elif has_unavailable:
                        if rid not in manifest.unavailable_resources:
                            manifest.unavailable_resources.append(rid)
                        preflight_states[rid] = "EXECUTION_FAILED"
                    elif has_failed:
                        if rid not in manifest.failed_resources:
                            manifest.failed_resources.append(rid)
                        preflight_states[rid] = "EXECUTION_FAILED"
                    else:
                        if rid not in manifest.unavailable_resources:
                            manifest.unavailable_resources.append(rid)
            except Exception as exc:
                async with lock:
                    preflight_reasons[rid] = f"Adapter execution exception: {str(exc)}"
                    preflight_states[rid] = "EXECUTION_FAILED"
                    if rid not in manifest.failed_resources:
                        manifest.failed_resources.append(rid)
                    err_obs = RawSourceObservation(
                        observation_id=f"obs_err_{rid}_{uuid.uuid4().hex[:8]}",
                        resource=rid,
                        raw_data={"error": f"Adapter execution exception: {str(exc)}"},
                        raw_payload=None,
                        provenance=AMRProvenance(
                            source_resource=rid,
                            engine=rid,
                            execution_mode="local_cli",
                            parameters=parameters,
                            timestamp=_utcnow(),
                        ),
                        status=SourceEvidenceStatus.UNAVAILABLE,
                    )
                    raw_observations.append(err_obs)

        # Execute all selected engines concurrently
        if selected_ids:
            tasks = [run_adapter_isolated(rid) for rid in selected_ids]
            await asyncio.gather(*tasks)

        # 3. Finalize Manifest State & Active Resources (DEF-008: PARTIAL whenever any requested resource unavailable/failed)
        manifest.timestamp_end = _utcnow()
        manifest.active_resources = list(manifest.completed_resources)
        total_requested = len(manifest.selected_resources)
        has_incomplete = bool(manifest.unavailable_resources or manifest.failed_resources)
        if (
            len(manifest.completed_resources) == total_requested
            and total_requested > 0
            and not has_incomplete
        ):
            manifest.final_status = ResourceState.COMPLETED
        elif len(manifest.completed_resources) > 0:
            manifest.final_status = ResourceState.PARTIAL
        else:
            manifest.final_status = ResourceState.FAILED

        # 4. Layer 2: Normalize Positive/Negative Raw Observations Only (with collinear HSP chaining & evalue filter)
        normalized_evidence = amr_normalizer.normalize_all(
            raw_observations,
            input_data=input_data,
            include_non_detections=False,
        )

        # 5. Layer 3: Cross-Resource Reconciliation & Concordance (DEF-012: per-run instance, configured clustering window)
        run_reconciler = AMRReconciliationEngine(clustering_window_bp=clustering_window_bp)
        reconciled_findings = run_reconciler.reconcile(normalized_evidence)
        manifest.retained_partial_or_tier_c_findings = list(run_reconciler.last_retained_tier_c_summaries)

        # 5a. Determine explicit Mutation Screen Status (DEF-006 & DEF-010)
        detected_mutations = [m for f in reconciled_findings for m in f.reconciled_mutations]
        resfinder_obs = [o for o in raw_observations if o.resource == "resfinder"]
        pointfinder_actually_ran = bool(
            "resfinder" in manifest.completed_resources
            and any(
                bool((o.provenance.parameters or {}).get("pointfinder_executed"))
                for o in resfinder_obs
                if o.provenance
            )
        )
        amrfinder_point_actually_ran = bool(
            "amrfinderplus" in manifest.completed_resources and org_info["amrfinder_supported"]
        )
        card_variant_ran = "card_rgi" in manifest.completed_resources
        mut_capable_selected = [r for r in manifest.selected_resources if r in ("amrfinderplus", "resfinder", "card_rgi")]
        mut_capable_completed = [r for r in manifest.completed_resources if r in ("amrfinderplus", "resfinder", "card_rgi")]
        mut_capable_unavail_or_failed = [
            r for r in (manifest.unavailable_resources + manifest.failed_resources)
            if r in ("amrfinderplus", "resfinder", "card_rgi")
        ]

        org_gated_completed = any(r in manifest.completed_resources for r in ("amrfinderplus", "resfinder"))
        if not organism and org_gated_completed:
            mut_status = "ORGANISM_REQUIRED"
            if detected_mutations:
                mut_note = (
                    "No organism/species parameter was supplied; chromosomal PointFinder/AMRFinderPlus point-mutation "
                    f"catalogues were not run (organism-agnostic CARD protein variant models detected {len(detected_mutations)} "
                    "mutation(s), but full chromosomal screening requires an organism parameter)."
                )
            else:
                mut_note = (
                    "No organism/species parameter was supplied; chromosomal PointFinder/AMRFinderPlus point-mutation "
                    "catalogues were not run (CARD protein variant homolog models were evaluated where applicable)."
                )
        elif detected_mutations:
            mut_status = "COMPLETED_WITH_HITS"
            mut_note = f"Completed with {len(detected_mutations)} resistance-associated mutation(s) detected."
        elif not mut_capable_selected:
            mut_status = "NOT_RUN"
            mut_note = "Point mutation screening was not executed for the selected resources."
        elif not mut_capable_completed and mut_capable_unavail_or_failed:
            mut_status = "UNAVAILABLE"
            mut_note = f"Mutation-capable resource(s) unavailable or failed: {', '.join(mut_capable_unavail_or_failed)}."
        elif organism and (pointfinder_actually_ran or amrfinder_point_actually_ran):
            mut_status = "COMPLETED_NO_HITS"
            ran_list = []
            if amrfinder_point_actually_ran:
                ran_list.append(f"AMRFinderPlus ({org_info['amrfinder_organism']})")
            if pointfinder_actually_ran:
                ran_list.append(f"PointFinder ({org_info['pointfinder_species']})")
            mut_note = f"Organism-specific mutation screen ({', '.join(ran_list)}) completed with zero resistance mutations detected."
        elif organism and not org_info["any_supported"]:
            mut_status = "UNSUPPORTED_ORGANISM"
            mut_note = (
                f"Organism '{organism}' is not in the installed AMRFinderPlus/PointFinder chromosomal point-mutation "
                "catalogues; point-mutation screening was not performed."
            )
        elif not organism and mut_capable_completed:
            mut_status = "ORGANISM_REQUIRED"
            mut_note = (
                "No organism/species parameter was supplied; chromosomal PointFinder/AMRFinderPlus point-mutation "
                "catalogues were not run (CARD protein variant homolog models were evaluated where applicable)."
            )
        else:
            mut_status = "NOT_RUN"
            mut_note = "Point mutation screening was not executed for the selected resources."

        manifest.mutation_screen_status = mut_status
        manifest.mutation_screen_details = {
            "status": mut_status,
            "organism_supplied": organism,
            "amrfinder_organism_supported": org_info["amrfinder_supported"],
            "pointfinder_species_supported": org_info["pointfinder_supported"],
            "mutations_detected_count": len(detected_mutations),
            "pointfinder_screen_run": pointfinder_actually_ran,
            "amrfinder_point_screen_run": amrfinder_point_actually_ran,
            "card_variant_models_run": card_variant_ran,
            "note": mut_note,
        }
        from app.bio.amr.interpretation import format_mutation_screening_summary
        _, _mut_summary = format_mutation_screening_summary(manifest, detected_mutation_count=len(detected_mutations))
        manifest.mutation_screen_details["summary"] = _mut_summary

        # DEF-010: Preserve all 6 distinct SNP-confirmation states on RequiresSNPConfirmation findings
        for f in reconciled_findings:
            if f.requires_snp_confirmation:
                has_gene_mut = any(
                    m.target.lower() == (f.canonical_determinant or f.primary_determinant or "").lower()
                    for m in f.reconciled_mutations
                )
                if has_gene_mut:
                    f.snp_confirmation_status = "SNP_CONFIRMED"
                    f.is_primary_resistance_determinant = True
                elif mut_status == "COMPLETED_NO_HITS":
                    f.snp_confirmation_status = "SNP_NOT_DETECTED"
                    f.is_primary_resistance_determinant = False
                elif mut_status == "ORGANISM_REQUIRED":
                    f.snp_confirmation_status = "ORGANISM_REQUIRED"
                    f.is_primary_resistance_determinant = False
                elif mut_status in ("UNAVAILABLE", "FAILED"):
                    f.snp_confirmation_status = "SNP_SCREEN_UNAVAILABLE"
                    f.is_primary_resistance_determinant = False
                elif mut_status in ("NOT_RUN", "NOT_APPLICABLE"):
                    f.snp_confirmation_status = "SNP_SCREEN_NOT_RUN"
                    f.is_primary_resistance_determinant = False
                else:
                    f.snp_confirmation_status = "SNP_CONFIRMATION_REQUIRED"
                    f.is_primary_resistance_determinant = False
                if f.locus_summary:
                    f.locus_summary.snp_confirmation_status = f.snp_confirmation_status
                    f.locus_summary.is_primary_resistance_determinant = f.is_primary_resistance_determinant

        # Sanitize local filesystem paths/usernames in raw observation provenance commands
        for obs in raw_observations:
            if obs.provenance and obs.provenance.command_or_endpoint:
                obs.provenance.command_or_endpoint = self._sanitize_command(obs.provenance.command_or_endpoint)

        # 5b. Build authoritative Resource Outcomes, Database Comparison, and Counters
        resource_outcomes, db_comparison = self._build_resource_comparison(
            selected_ids=selected_ids,
            applicable_ids=applicable_ids,
            manifest=manifest,
            raw_observations=raw_observations,
            normalized_evidence=normalized_evidence,
            reconciled_findings=reconciled_findings,
            preflight_reasons=preflight_reasons,
            preflight_states=preflight_states,
            db_release_dates=db_release_dates,
            db_fingerprints=db_fingerprints,
        )
        summary = AuthoritativeAnalysisSummary(
            total_raw_observations=len(raw_observations),
            total_positive_raw_hits=sum(1 for o in raw_observations if o.status == SourceEvidenceStatus.REPORTED),
            total_normalized_positive_evidence=len(normalized_evidence),
            total_non_detection_resource_outcomes=sum(
                1 for ro in resource_outcomes if ro.execution_status != ResourceExecutionStatus.COMPLETED_WITH_HITS
            ),
            total_deduplicated_loci=len(reconciled_findings),
            total_unique_candidate_determinants=len({f.primary_determinant for f in reconciled_findings}),
            total_reconciled_findings=len(reconciled_findings),
            total_primary_antibiotic_determinants=sum(1 for f in reconciled_findings if f.is_primary_resistance_determinant),
            total_biocide_determinants=sum(1 for f in reconciled_findings if f.resistance_category == "BIOCIDE"),
            total_heavy_metal_determinants=sum(1 for f in reconciled_findings if f.resistance_category == "HEAVY_METAL"),
            total_regulator_determinants=sum(1 for f in reconciled_findings if f.biological_role == "RESISTANCE_ASSOCIATED_REGULATOR"),
            total_snp_confirmation_required=sum(1 for f in reconciled_findings if f.requires_snp_confirmation and f.snp_confirmation_status != "SNP_CONFIRMED"),
            total_retained_tier_c_fragments=len(manifest.retained_partial_or_tier_c_findings),
            supporting_databases_per_finding={f.finding_id: f.supporting_resource_count for f in reconciled_findings},
        )
        manifest.raw_observation_count = summary.total_raw_observations
        manifest.normalized_evidence_count = summary.total_normalized_positive_evidence
        manifest.reconciled_finding_count = summary.total_reconciled_findings
        manifest.authoritative_summary = summary
        manifest.resource_outcomes = resource_outcomes
        manifest.database_comparison = db_comparison

        # 6. Layer 4 & 5: Scientific Interpretation (Dual-Mode)
        scientific_interpretation = amr_interpretation_engine.generate_interpretation(
            reconciled_findings=reconciled_findings,
            normalized_evidence=normalized_evidence,
            manifest=manifest,
        )

        return {
            "analysis_id": analysis_id,
            "manifest": manifest.model_dump(),
            "database_comparison": [dc.model_dump() for dc in db_comparison],
            "raw_observations": [obs.model_dump() for obs in raw_observations],
            "normalized_evidence": [ev.model_dump() for ev in normalized_evidence],
            "reconciled_findings": [find.model_dump() for find in reconciled_findings],
            "interpretation": scientific_interpretation.model_dump(),
            "disclaimers": [
                "Research Use Only. Computational AMR prediction does not replace in vitro antimicrobial susceptibility testing (AST).",
                "Genotypic determinant detection does not guarantee clinical expression or phenotypic resistance.",
            ],
        }

    @staticmethod
    def _sanitize_command(cmd: str) -> str:
        """Redact local Windows/WSL temp paths and usernames while keeping tool & parameter flags."""
        sanitized = re.sub(r"[A-Za-z]:\\[^\s\"']+", "<local_path>", cmd)
        sanitized = re.sub(r"/mnt/[a-z]/[^\s\"']+", "<wsl_path>", sanitized)
        sanitized = re.sub(r"/home/[^/\s]+/", "/home/<user>/", sanitized)
        sanitized = re.sub(r"/tmp/[^\s\"']+", "<temp_path>", sanitized)
        return sanitized

    def _build_resource_comparison(
        self,
        selected_ids: List[str],
        applicable_ids: List[str],
        manifest: AnalysisManifest,
        raw_observations: List[RawSourceObservation],
        normalized_evidence: List[NormalizedSourceEvidence],
        reconciled_findings: List[ReconciledFinding],
        preflight_reasons: Optional[Dict[str, str]] = None,
        preflight_states: Optional[Dict[str, str]] = None,
        db_release_dates: Optional[Dict[str, str]] = None,
        db_fingerprints: Optional[Dict[str, str]] = None,
    ) -> tuple[List[ResourceExecutionOutcome], List[DatabaseComparisonRecord]]:
        from app.bio.amr.canonical_registry import partition_normalized_classes

        core_dbs = ["amrfinderplus", "card_rgi", "resfinder", "megares"]
        all_dbs = list(dict.fromkeys(core_dbs + selected_ids + applicable_ids))
        pf_reasons = preflight_reasons or {}
        pf_states = preflight_states or {}
        rel_dates = db_release_dates or {}
        db_fps = db_fingerprints or {}
        params = dict(manifest.parameters or {})

        obs_by_res: Dict[str, List[RawSourceObservation]] = {}
        for o in raw_observations:
            obs_by_res.setdefault(o.resource, []).append(o)

        ev_by_res: Dict[str, List[NormalizedSourceEvidence]] = {}
        for ev in normalized_evidence:
            if ev.provenance:
                ev_by_res.setdefault(ev.provenance.source_resource, []).append(ev)

        outcomes: List[ResourceExecutionOutcome] = []
        comparisons: List[DatabaseComparisonRecord] = []

        for rid in all_dbs:
            r_obs = obs_by_res.get(rid, [])
            r_evs = ev_by_res.get(rid, [])
            qual_evs = [ev for ev in r_evs if ev.detection.confidence_tier != "TIER_C"]
            tier_c_evs = [ev for ev in r_evs if ev.detection.confidence_tier == "TIER_C"]
            pos_hits = sum(1 for o in r_obs if o.status == SourceEvidenceStatus.REPORTED)
            qual_hits = len(qual_evs)
            sw_ver = manifest.engine_versions.get(rid, "UNAVAILABLE")
            db_ver = manifest.resource_versions.get(rid, "UNAVAILABLE")

            # Resource-specific actual applied thresholds
            if rid == "amrfinderplus":
                ident_applied = params.get("ident_min") if params.get("ident_min") is not None else params.get("identity_min")
                res_thresholds = {
                    "search_program": "amrfinder",
                    "identity_threshold": ident_applied if ident_applied is not None else "curated_gene_specific_or_90%",
                    "reference_coverage_tier_a_min_percent": 90.0,
                    "reference_coverage_tier_b_min_percent": 50.0,
                    "plus_mode_enabled": bool(params.get("plus", True)),
                    "organism": params.get("amrfinder_organism_normalized") or params.get("organism"),
                }
            elif rid == "card_rgi":
                res_thresholds = {
                    "search_program": "rgi_main",
                    "cutoff_mode": "Strict_or_Perfect",
                    "include_loose": bool(params.get("include_loose", False)),
                    "reference_coverage_tier_a_min_percent": 80.0,
                    "reference_coverage_tier_b_min_percent": 50.0,
                }
            elif rid == "resfinder":
                res_thresholds = {
                    "search_program": "resfinder",
                    "min_identity_percent": float(params.get("threshold", 90.0)),
                    "min_coverage_percent": float(params.get("min_cov", 60.0)),
                    "reference_coverage_tier_a_min_percent": 90.0,
                    "pointfinder_organism": params.get("organism") or params.get("species"),
                }
            elif rid == "megares":
                res_thresholds = {
                    "search_program": "blastn",
                    "evalue_max": float(params.get("megares_evalue_max", 1e-5)),
                    "min_identity_percent": float(params.get("min_identity_percent", 80.0)),
                    "reference_coverage_tier_a_min_percent": float(params.get("tier_a_ref_coverage_percent", 80.0)),
                    "reference_coverage_tier_b_min_percent": float(params.get("tier_b_ref_coverage_percent", 50.0)),
                    "hsp_max_gap_bp": int(params.get("hsp_max_gap_bp", 150)),
                    "requires_snp_confirmation_gate": "strict",
                }
            else:
                res_thresholds = dict(params)

            err_msgs: List[str] = []
            if rid in pf_reasons and pf_reasons[rid]:
                err_msgs.append(pf_reasons[rid])
            for o in r_obs:
                if o.status in (SourceEvidenceStatus.FAILED, SourceEvidenceStatus.UNAVAILABLE):
                    msg = (o.raw_data or {}).get("error") or (o.raw_data or {}).get("reason") if isinstance(o.raw_data, dict) else None
                    if msg and str(msg) not in err_msgs:
                        err_msgs.append(str(msg))

            if rid in manifest.completed_resources:
                if pos_hits > 0:
                    exec_status = ResourceExecutionStatus.COMPLETED_WITH_HITS
                    tier_c_note = f" ({qual_hits} qualifying gene-level, {len(tier_c_evs)} partial Tier C retained for review)" if tier_c_evs else ""
                    reason = f"Completed with {pos_hits} qualifying raw hit(s){tier_c_note}."
                else:
                    exec_status = ResourceExecutionStatus.COMPLETED_NO_HITS
                    reason = "Execution completed — no qualifying AMR determinant reported under the configured database and analysis thresholds."
            elif rid in manifest.failed_resources:
                exec_status = ResourceExecutionStatus.FAILED
                reason = "; ".join(err_msgs) if err_msgs else "Execution failed."
            elif rid in manifest.unavailable_resources:
                exec_status = ResourceExecutionStatus.UNAVAILABLE
                reason = "; ".join(err_msgs) if err_msgs else f"Resource '{rid}' unavailable in current environment."
            elif rid not in selected_ids:
                exec_status = ResourceExecutionStatus.NOT_SELECTED
                reason = "Not selected for this analysis run."
            else:
                exec_status = ResourceExecutionStatus.NOT_APPLICABLE
                reason = "Not applicable to supplied input type."

            # Loci & findings supported by this database (excluding unpromoted Tier C fragments)
            supporting_findings = [
                f for f in reconciled_findings if rid in f.supporting_resources
            ]
            supporting_fids = [f.finding_id for f in supporting_findings]

            active_evs = qual_evs if qual_evs else r_evs
            families = sorted({
                ev.detection.family
                for ev in active_evs
                if ev.detection.family and ev.detection.family != "NOT_PROVIDED"
            })
            dets = {
                (ev.detection.allele if ev.detection.allele != "NOT_PROVIDED" else ev.detection.gene)
                for ev in active_evs
                if ev.detection.gene and ev.detection.gene != "NOT_PROVIDED"
            }
            canon_dets = {
                (f.canonical_determinant or f.primary_determinant)
                for f in supporting_findings
            }
            muts = sorted({
                ev.mutation.mutation_notation
                for ev in active_evs
                if ev.mutation and ev.mutation.mutation_notation != "NOT_PROVIDED"
            })
            raw_res_classes = [
                c
                for ev in active_evs
                for c in (ev.resistance.antimicrobial_class or [])
                if c and c != "NOT_PROVIDED"
            ]
            part_res_cls = partition_normalized_classes(raw_res_classes)
            classes = part_res_cls["all_canonical_classes"] or sorted(set(raw_res_classes))

            best_ev = max(
                active_evs,
                key=lambda x: (
                    x.detection.confidence_tier == "TIER_A",
                    x.detection.partial_full_state == "FULL",
                    round(
                        x.detection.reference_coverage
                        if x.detection.reference_coverage is not None
                        else (x.detection.coverage or 0.0),
                        4,
                    ),
                    round(x.detection.identity or 0.0, 4),
                    x.detection.score or 0.0,
                ),
                default=None,
            )
            best_align = None
            if best_ev is not None:
                best_align = {
                    "determinant": best_ev.detection.allele if best_ev.detection.allele != "NOT_PROVIDED" else best_ev.detection.gene,
                    "reference_accession": best_ev.detection.reference_accession or best_ev.detection.reference_id,
                    "identity_percent": best_ev.detection.identity,
                    "query_coverage_percent": best_ev.detection.query_coverage,
                    "reference_coverage_percent": best_ev.detection.reference_coverage if best_ev.detection.reference_coverage is not None else best_ev.detection.coverage,
                    "evalue": best_ev.detection.e_value,
                    "bitscore": best_ev.detection.score,
                }

            outcomes.append(
                ResourceExecutionOutcome(
                    resource=rid,
                    execution_status=exec_status,
                    preflight_state=pf_states.get(rid, exec_status.value),
                    software_version=sw_ver,
                    database_version=db_ver,
                    database_release_date=rel_dates.get(rid),
                    database_fingerprint=db_fps.get(rid),
                    raw_observation_count=len(r_obs),
                    positive_hit_count=pos_hits,
                    qualifying_hit_count=qual_hits,
                    retained_tier_c_count=len(tier_c_evs),
                    status_message=reason,
                    error_detail="; ".join(err_msgs) if err_msgs else None,
                    applied_thresholds=res_thresholds,
                )
            )
            comparisons.append(
                DatabaseComparisonRecord(
                    resource=rid,
                    execution_status=exec_status,
                    preflight_state=pf_states.get(rid, exec_status.value),
                    software_version=sw_ver,
                    database_version=db_ver,
                    database_release_date=rel_dates.get(rid),
                    database_fingerprint=db_fps.get(rid),
                    raw_observation_count=len(r_obs),
                    positive_hit_count=pos_hits,
                    qualifying_hit_count=qual_hits,
                    retained_tier_c_count=len(tier_c_evs),
                    deduplicated_locus_count=len(supporting_fids),
                    reconciled_locus_count=len(supporting_fids),
                    unique_determinant_count=len(dets),
                    canonical_determinant_count=len(canon_dets),
                    reported_gene_families=families,
                    best_relevant_alignment=best_align,
                    identity_percent=best_ev.detection.identity if best_ev else None,
                    query_coverage_percent=best_ev.detection.query_coverage if best_ev else None,
                    reference_coverage_percent=(
                        (best_ev.detection.reference_coverage if best_ev.detection.reference_coverage is not None else best_ev.detection.coverage)
                        if best_ev
                        else None
                    ),
                    relevant_mutations=muts,
                    antimicrobial_classes=classes,
                    supporting_finding_ids=supporting_fids,
                    status_reason=reason,
                    applied_thresholds=res_thresholds,
                )
            )

        return outcomes, comparisons


# Global singleton orchestrator
amr_orchestrator = AMROrchestrator()
