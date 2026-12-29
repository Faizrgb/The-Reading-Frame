"""
Phase 9: Dual-Mode Scientific Interpretation Engine.
Generates conservative, scientifically rigorous interpretations across:
  - Simple Mode: High-level summaries using approved non-clinical language
    ("Resistance-associated determinant detected", "Associated antimicrobial class")
  - Advanced Research Mode: In-depth bioinformatician breakdown (raw metrics,
    nomenclature mappings, discrepancy analyses, Level-4 mutations, provenance)
  - Mandatory Non-Diagnostic Disclaimers adhering to scientific integrity rules.
"""

from __future__ import annotations

from typing import List, Dict, Any, Optional, Set
from app.models_amr import (
    ReconciledFinding,
    NormalizedSourceEvidence,
    AnalysisManifest,
    ConcordanceState,
    MutationState,
    CrossResourceRelationship,
    SimpleModeFindingSummary,
    SimpleModeInterpretation,
    AdvancedModeDeterminantDetail,
    AdvancedModeInterpretation,
    ScientificInterpretation,
    _utcnow,
)


def format_mutation_screening_summary(
    manifest: Optional[AnalysisManifest],
    detected_mutation_count: int = 0,
) -> tuple[str, str]:
    """
    Returns (mutation_screen_status, human_readable_summary) with strict scientific accuracy.
    When organism-specific mutation screening did not execute (e.g. ORGANISM_REQUIRED with
    pointfinder_screen_run=False), NEVER states "No resistance-associated point mutations detected."
    """
    status = (manifest.mutation_screen_status if manifest and manifest.mutation_screen_status else "NOT_RUN")
    details = (manifest.mutation_screen_details if manifest and manifest.mutation_screen_details else {}) or {}
    pf_ran = bool(details.get("pointfinder_screen_run"))
    amrf_pt_ran = bool(details.get("amrfinder_point_screen_run"))

    if status == "ORGANISM_REQUIRED" or (status == "NOT_RUN" and not details.get("organism_supplied") and not pf_ran and not amrf_pt_ran and manifest is not None and manifest.completed_resources):
        if detected_mutation_count > 0:
            return (
                status,
                "Organism-specific mutation screening was not performed because organism information was missing "
                f"(organism-agnostic variant models reported {detected_mutation_count} mutation(s), "
                "but PointFinder/AMRFinderPlus chromosomal screening did not execute).",
            )
        return (
            status,
            "Organism-specific mutation screening was not performed because organism information was missing.",
        )

    if status == "COMPLETED_WITH_HITS" or (detected_mutation_count > 0 and (pf_ran or amrf_pt_ran)):
        return (
            status,
            f"Completed organism-specific mutation screening with {detected_mutation_count} resistance-associated point mutation(s) detected.",
        )

    if status == "COMPLETED_NO_HITS":
        return (
            status,
            "No resistance-associated point mutations detected under completed organism-specific screening.",
        )

    if status == "UNSUPPORTED_ORGANISM":
        org = details.get("organism_supplied") or "supplied organism"
        return (
            status,
            f"Organism-specific mutation screening was not performed because '{org}' is not supported by installed chromosomal mutation catalogues.",
        )

    if status in ("UNAVAILABLE", "FAILED", "SNP_SCREEN_UNAVAILABLE"):
        return (
            status,
            "Organism-specific mutation screening could not be completed because mutation-capable resource(s) were unavailable or failed.",
        )

    return (
        status,
        "Organism-specific mutation screening was not executed for the selected resources.",
    )


class AMRInterpretationEngine:
    """
    Bioinformatics interpretation engine generating conservative genotypic
    summaries and detailed research breakdowns without biological hardcoding.
    """

    MANDATORY_DISCLAIMERS: List[str] = [
        "Research Use Only. Not for diagnostic, therapeutic, or clinical decision-making.",
        "Computational genotypic AMR prediction does not guarantee clinical expression, functional activity, or in vitro phenotypic antimicrobial susceptibility.",
        "Absence of detected resistance determinants does not ensure phenotypic antimicrobial susceptibility."
    ]

    def generate_interpretation(
        self,
        reconciled_findings: List[ReconciledFinding],
        normalized_evidence: Optional[List[NormalizedSourceEvidence]] = None,
        manifest: Optional[AnalysisManifest] = None,
    ) -> ScientificInterpretation:
        """
        Synthesizes reconciled findings, normalized evidence, and manifest metadata
        into a structured dual-mode ScientificInterpretation.
        """
        evidence_by_id: Dict[str, NormalizedSourceEvidence] = {}
        if normalized_evidence:
            for ev in normalized_evidence:
                evidence_by_id[ev.evidence_id] = ev

        simple_mode = self._build_simple_mode(reconciled_findings, manifest=manifest)
        advanced_mode = self._build_advanced_mode(
            reconciled_findings=reconciled_findings,
            evidence_by_id=evidence_by_id,
            manifest=manifest,
        )

        return ScientificInterpretation(
            simple_mode=simple_mode,
            advanced_mode=advanced_mode,
            disclaimers=list(self.MANDATORY_DISCLAIMERS),
            timestamp=_utcnow(),
        )

    def _build_simple_mode(
        self,
        findings: List[ReconciledFinding],
        manifest: Optional[AnalysisManifest] = None,
    ) -> SimpleModeInterpretation:
        """
        Builds conservative Simple Mode interpretation.
        Avoids any clinical diagnostic phrasing (e.g. 'Predicted Resistance').
        """
        completed_resources = manifest.completed_resources if manifest else []
        total_dets = len(findings)
        total_muts = sum(len(f.reconciled_mutations) for f in findings)
        mut_status, mut_summary = format_mutation_screening_summary(manifest, detected_mutation_count=total_muts)

        if not completed_resources:
            return SimpleModeInterpretation(
                headline_summary="No biological conclusion available — required analysis resources were unavailable or failed during execution.",
                drug_classes_associated=[],
                total_determinants=0,
                mdr_potential_note=None,
                mutation_screening_status=mut_status,
                mutation_screening_summary=mut_summary,
                key_findings=[],
                narrative=(
                    "Analysis could not be completed because no analytical resources successfully "
                    "executed against the query sequence. Review resource availability and configuration."
                ),
            )

        if total_dets == 0:
            if mut_status == "COMPLETED_NO_HITS":
                zero_mut_clause = "no resistance-associated determinants or screened point mutations were detected."
            else:
                zero_mut_clause = f"no resistance-associated determinants were detected. {mut_summary}"
            return SimpleModeInterpretation(
                headline_summary="No resistance-associated determinants detected under active screening panels.",
                drug_classes_associated=[],
                total_determinants=0,
                mdr_potential_note=None,
                mutation_screening_status=mut_status,
                mutation_screening_summary=mut_summary,
                key_findings=[],
                narrative=(
                    f"Under the selected analytical resources ({', '.join(completed_resources)}) and search thresholds, "
                    f"{zero_mut_clause} Note that absence "
                    "of detected determinants does not ensure phenotypic antimicrobial susceptibility."
                ),
            )

        unique_classes: Set[str] = set()
        non_abx_classes: Set[str] = set()
        key_findings: List[SimpleModeFindingSummary] = []

        from app.bio.amr.canonical_registry import partition_normalized_classes

        for finding in findings:
            res = finding.reconciled_resistance
            raw_cls = getattr(res, "antimicrobial_class", []) if res else []
            if isinstance(raw_cls, str):
                raw_cls = [raw_cls] if raw_cls != "NOT_PROVIDED" else []
            raw_cls = [c for c in raw_cls if c and c != "NOT_PROVIDED"]

            part = partition_normalized_classes(raw_cls)
            abx_cls = getattr(res, "antibiotic_classes", None) or part["antibiotic_classes"]
            bio_cls = getattr(res, "biocide_classes", None) or part["biocide_classes"]
            met_cls = getattr(res, "heavy_metal_classes", None) or part["heavy_metal_classes"]
            display_cls = part["all_canonical_classes"] or raw_cls

            # Only count canonical antibiotic classes from confirmed/primary determinants
            is_primary_abx = getattr(finding, "is_primary_resistance_determinant", True)
            req_snp = getattr(finding, "requires_snp_confirmation", False)
            snp_stat = getattr(finding, "snp_confirmation_status", "NOT_REQUIRED")
            tier = getattr(finding, "confidence_tier", "TIER_A")

            if (
                is_primary_abx is not False
                and tier != "TIER_C"
                and not (req_snp and snp_stat != "SNP_CONFIRMED")
            ):
                for c in abx_cls:
                    unique_classes.add(c)

            for nc in (bio_cls + met_cls):
                non_abx_classes.add(nc)

            mech = getattr(res, "mechanism", "NOT_PROVIDED") if res else "NOT_PROVIDED"
            conc_str = (
                finding.concordance.value
                if isinstance(finding.concordance, ConcordanceState)
                else str(finding.concordance)
            )

            key_findings.append(
                SimpleModeFindingSummary(
                    determinant=finding.primary_determinant,
                    drug_classes=sorted(display_cls),
                    mechanism=mech if mech else "NOT_PROVIDED",
                    concordance=conc_str,
                )
            )

        sorted_classes = sorted(list(unique_classes))
        class_count = len(sorted_classes)

        headline = (
            f"{total_dets} resistance-associated determinant(s) detected "
            f"associated with {class_count} antimicrobial class(es)."
        )

        mdr_note = None
        if class_count >= 3:
            mdr_note = (
                f"Supported antibiotic-resistance determinants span {class_count} distinct antibiotic classes "
                f"({', '.join(sorted_classes)}). Note: clinical multidrug-resistant (MDR) status cannot be "
                "established from computational genotype alone; laboratory antimicrobial susceptibility testing (AST) is required."
            )

        narrative_parts = [
            f"Computational genotypic profiling identified {total_dets} resistance-associated determinant(s).",
            f"Associated antibiotic class(es): {', '.join(sorted_classes) if sorted_classes else 'None confirmed'}.",
        ]
        if non_abx_classes:
            narrative_parts.append(
                f"Non-antibiotic biocide/heavy-metal stress determinants also observed ({', '.join(sorted(non_abx_classes))}) and excluded from antibiotic class counts."
            )
        if mdr_note:
            narrative_parts.append(mdr_note)
        if mut_status not in ("COMPLETED_WITH_HITS", "COMPLETED_NO_HITS"):
            narrative_parts.append(mut_summary)
        narrative_parts.append(
            "Evidence concordance was evaluated across independent analytical resources. "
            "Phenotypic AST is required to verify functional resistance."
        )

        return SimpleModeInterpretation(
            headline_summary=headline,
            drug_classes_associated=sorted_classes,
            total_determinants=total_dets,
            mdr_potential_note=mdr_note,
            mutation_screening_status=mut_status,
            mutation_screening_summary=mut_summary,
            key_findings=key_findings,
            narrative=" ".join(narrative_parts),
        )

    def _build_advanced_mode(
        self,
        reconciled_findings: List[ReconciledFinding],
        evidence_by_id: Dict[str, NormalizedSourceEvidence],
        manifest: Optional[AnalysisManifest],
    ) -> AdvancedModeInterpretation:
        """
        Builds comprehensive bioinformatician Advanced Research Mode breakdown.
        """
        dets_breakdown: List[AdvancedModeDeterminantDetail] = []
        muts_breakdown: List[Dict[str, Any]] = []
        genomic_summaries: List[Dict[str, Any]] = []
        structural_summaries: List[Dict[str, Any]] = []
        discrepancies: List[str] = []

        for finding in reconciled_findings:
            # 1. Contributing evidence & metrics
            contributing_resources: Set[str] = set()
            identities: List[float] = []
            coverages: List[float] = []
            evalues: List[float] = []
            coords_list: List[str] = []

            for ev_id in finding.normalized_evidence_ids:
                ev = evidence_by_id.get(ev_id)
                if ev:
                    res_name = ev.provenance.source_resource if ev.provenance else "unknown"
                    contributing_resources.add(res_name)

                    if ev.detection:
                        if ev.detection.identity is not None:
                            identities.append(ev.detection.identity)
                        if ev.detection.coverage is not None:
                            coverages.append(ev.detection.coverage)
                        if ev.detection.e_value is not None:
                            evalues.append(ev.detection.e_value)
                        if ev.detection.coordinates:
                            coords_list.append(ev.detection.coordinates)

            metrics: Dict[str, Any] = {}
            if identities:
                metrics["mean_identity"] = round(sum(identities) / len(identities), 2)
                metrics["max_identity"] = round(max(identities), 2)
            if coverages:
                metrics["mean_coverage"] = round(sum(coverages) / len(coverages), 2)
                metrics["max_coverage"] = round(max(coverages), 2)
            if evalues:
                metrics["min_evalue"] = min(evalues)

            rel_dict: Dict[str, str] = {}
            for k, v in finding.relationships.items():
                rel_dict[k] = v.value if isinstance(v, CrossResourceRelationship) else str(v)

            conc_val = (
                finding.concordance.value
                if isinstance(finding.concordance, ConcordanceState)
                else str(finding.concordance)
            )

            det_detail = AdvancedModeDeterminantDetail(
                finding_id=finding.finding_id,
                determinant=finding.primary_determinant,
                gene_family=getattr(finding.reconciled_resistance, "gene_family", None) if finding.reconciled_resistance else None,
                concordance=conc_val,
                contributing_resources=sorted(list(contributing_resources)),
                evidence_count=len(finding.normalized_evidence_ids),
                relationships=rel_dict,
                metrics=metrics,
                coordinates="; ".join(coords_list) if coords_list else None,
            )
            dets_breakdown.append(det_detail)

            # Check for discrepancies or partial agreements (including gene-level vs non-unanimous allele resolution)
            ls = finding.locus_summary
            if finding.concordance == ConcordanceState.CONFLICTING_EVIDENCE:
                discrepancies.append(
                    f"Conflict detected for determinant '{finding.primary_determinant}' across contributing resources."
                )
            elif finding.concordance == ConcordanceState.MODERATE_CONCORDANCE and len(contributing_resources) > 1:
                discrepancies.append(
                    f"Moderate concordance for determinant '{finding.primary_determinant}': resources agree on gene family or mechanism but diverge on allele resolution."
                )
            elif ls and ls.agreement_level in ("CANONICAL_GENE_AGREEMENT", "GENE_FAMILY_AGREEMENT") and ls.agreement_summary:
                discrepancies.append(ls.agreement_summary)

            # 2. Mutations Breakdown
            for mut in finding.reconciled_mutations:
                state_str = (
                    mut.screening_state.value
                    if isinstance(mut.screening_state, MutationState)
                    else str(mut.screening_state)
                )
                muts_breakdown.append({
                    "finding_id": finding.finding_id,
                    "target": mut.target,
                    "mutation_notation": mut.mutation_notation,
                    "protein_position": mut.protein_position,
                    "amino_acid_ref": mut.amino_acid_ref,
                    "amino_acid_alt": mut.amino_acid_alt,
                    "screening_state": state_str,
                    "amr_association": mut.amr_association,
                    "disclaimer": mut.disclaimer,
                })

            # 3. Genomic Context Summary
            if finding.genomic_locus:
                gl = finding.genomic_locus
                genomic_summaries.append({
                    "finding_id": finding.finding_id,
                    "determinant": finding.primary_determinant,
                    "contig": gl.contig,
                    "start": gl.start,
                    "end": gl.end,
                    "strand": gl.strand,
                    "neighboring_features": gl.neighboring_features,
                    "nearby_amr_determinants": gl.nearby_amr_determinants,
                    "supported_plasmid_context": gl.supported_plasmid_context,
                    "supported_mobile_element_context": gl.supported_mobile_element_context,
                    "integrity_notice": gl.integrity_notice,
                })

            # 4. Structural Summary
            if finding.structural:
                st = finding.structural
                structural_summaries.append({
                    "finding_id": finding.finding_id,
                    "determinant": finding.primary_determinant,
                    "structure_id": st.structure_id,
                    "source": st.source,
                    "state": st.state.value if hasattr(st.state, "value") else str(st.state),
                    "resolution": st.resolution,
                    "experimental_method": st.experimental_method,
                    "coverage": st.coverage,
                    "identity": st.identity,
                    "mutation_mapping": st.mutation_mapping,
                })

        # Provenance Summary
        mut_status, mut_summary = format_mutation_screening_summary(manifest, detected_mutation_count=len(muts_breakdown))
        prov_summary: Dict[str, Any] = {}
        if manifest:
            prov_summary = {
                "analysis_id": manifest.analysis_id,
                "input_id": manifest.input_id,
                "input_hash": manifest.input_hash,
                "completed_resources": manifest.completed_resources,
                "engine_versions": manifest.engine_versions,
                "resource_versions": manifest.resource_versions,
                "parameters": manifest.parameters,
                "mutation_screen_status": mut_status,
                "mutation_screen_summary": mut_summary,
                "timestamp_start": manifest.timestamp_start.isoformat() if manifest.timestamp_start else None,
                "timestamp_end": manifest.timestamp_end.isoformat() if manifest.timestamp_end else None,
                "final_status": manifest.final_status.value if hasattr(manifest.final_status, "value") else str(manifest.final_status),
            }

        return AdvancedModeInterpretation(
            determinants_breakdown=dets_breakdown,
            mutations_breakdown=muts_breakdown,
            mutation_screening_status=mut_status,
            mutation_screening_summary=mut_summary,
            genomic_context_summary=genomic_summaries,
            structural_summary=structural_summaries,
            discrepancy_analysis=discrepancies,
            provenance_summary=prov_summary,
        )


amr_interpretation_engine = AMRInterpretationEngine()
