"""
AMR Cross-Resource Reconciliation Engine & Deterministic Concordance Tracker.
Establishes equivalence relationships across heterogeneous normalized evidence,
resolving cross-resource concordance using multi-factor deterministic logic,
canonical registry alias harmonization, confidence-tier gating, and genomic neighborhood context.
"""

from __future__ import annotations

from functools import lru_cache
import re
import uuid
from typing import Any, Dict, List, Optional, Set, Tuple

from app.models_amr import (
    AMRGenomicContext,
    AMRMutation,
    AMRResistance,
    ConcordanceState,
    EvidenceSupportState,
    LocusSummary,
    MutationState,
    NormalizedSourceEvidence,
    ReconciledFinding,
    RelationType,
    SourceEvidenceStatus,
)
from app.bio.amr.canonical_registry import (
    BiologicalRole,
    CanonicalDeterminantEntry,
    ConfidenceTier,
    ResistanceCategory,
    SNPConfirmationStatus,
    infer_role_and_category,
    lookup_canonical_entry,
    partition_normalized_classes,
)


_NON_ALNUM_RE = re.compile(r"[^a-z0-9]")
_OXA_ALLELE_RE = re.compile(r"oxa[-_]?(\d+[a-z]?)")


@lru_cache(maxsize=2048)
def _clean_gene_symbol_cached(name: str) -> str:
    n = name.lower().strip()
    for prefix in ("bla_", "bla-", "bla"):
        if n.startswith(prefix):
            n = n[len(prefix):]
            break
    return _NON_ALNUM_RE.sub("", n)


class AMRReconciliationEngine:
    """
    Engine for multi-factor deterministic concordance, canonical alias harmonization,
    confidence-tier filtering, and spatial locus aggregation.
    """

    def __init__(self, clustering_window_bp: int = 150):
        # Coordinates within this window on the same contig are candidates for locus clustering
        self.clustering_window_bp = clustering_window_bp
        self.last_retained_tier_c_summaries: List[Dict[str, Any]] = []

    @staticmethod
    def _clean_name(name: str) -> str:
        """Normalize gene/family symbol for cross-database equivalence matching."""
        return _clean_gene_symbol_cached(name or "")

    def _canonical_identity(
        self, ev: NormalizedSourceEvidence
    ) -> Tuple[str, Optional[CanonicalDeterminantEntry], bool]:
        """
        Returns (canonical_cluster_key, registry_entry, requires_snp_confirmation).
        Guarantees:
          - FOLP (requires_snp_confirmation=True) never shares a key with SULI/sul1.
          - MERR1 and MERR2 remain distinct keys.
          - Generic OXA family gets 'oxa_family' and only merges with specific blaOXA alleles by locus overlap.
        """
        gene = ev.detection.gene or ""
        fam = ev.detection.family if ev.detection.family != "NOT_PROVIDED" else ""
        req_snp = bool(ev.detection.requires_snp_confirmation)
        entry = lookup_canonical_entry(gene, fam)
        if entry and entry.requires_snp_confirmation:
            req_snp = True

        if req_snp:
            base = entry.canonical_gene if entry else gene
            return (f"snp_gated_{self._clean_name(base)}", entry, True)

        if entry:
            if entry.is_family_only:
                return ("oxa_family", entry, False)
            return (self._clean_name(entry.canonical_gene), entry, False)

        return (self._clean_name(gene), None, False)

    @staticmethod
    def _extract_oxa_allele_number(name: str) -> Optional[str]:
        m = _OXA_ALLELE_RE.search((name or "").lower())
        return m.group(1) if m else None

    def reconcile(self, evidences: List[NormalizedSourceEvidence]) -> List[ReconciledFinding]:
        """
        Main entry point:
        1. Separates actionable evidence into primary/Tier-B candidates vs Tier-C partial fragments.
        2. Spatially and canonically clusters primary/Tier-B evidence.
        3. Attaches overlapping same-gene Tier-C HSPs to existing clusters for complete raw accounting,
           while holding back unrelated Tier-C fragments from becoming false-positive primary findings.
        4. Establishes relationships, concordance, biological roles, and genomic neighborhoods.
        """
        self.last_retained_tier_c_summaries = []
        actionable_evidence = [
            e for e in evidences
            if e.status in (SourceEvidenceStatus.REPORTED, SourceEvidenceStatus.NEGATIVE)
        ]

        if not actionable_evidence:
            return []

        core_evidence: List[NormalizedSourceEvidence] = []
        tier_c_evidence: List[NormalizedSourceEvidence] = []

        for ev in actionable_evidence:
            rcov = ev.detection.reference_coverage
            tier = ev.detection.confidence_tier
            is_low_cov_fragment = (
                ev.status == SourceEvidenceStatus.REPORTED
                and (
                    tier == ConfidenceTier.TIER_C.value
                    or (tier is None and rcov is not None and rcov < 50.0)
                )
            )
            if is_low_cov_fragment:
                tier_c_evidence.append(ev)
            else:
                core_evidence.append(ev)

        # 1. Spatial & Canonical Clustering of Tier A / Tier B evidence
        clusters = self._cluster_evidence(core_evidence)

        # 2. Check if any Tier C record belongs to an already-established locus of the SAME canonical determinant
        unassigned_tier_c: List[NormalizedSourceEvidence] = []
        for tc in tier_c_evidence:
            tc_key, _tc_entry, tc_snp = self._canonical_identity(tc)
            tc_contig = tc.context.contig if tc.context else None
            tc_start = tc.context.start if tc.context else None
            tc_end = tc.context.end if tc.context else None
            attached = False
            if tc_contig and tc_start is not None:
                for cl in clusters:
                    ref_ev = cl[0]
                    cl_key, _cl_entry, cl_snp = self._canonical_identity(ref_ev)
                    cl_contig = ref_ev.context.contig if ref_ev.context else None
                    cl_start = ref_ev.context.start if ref_ev.context else None
                    cl_end = ref_ev.context.end if ref_ev.context else None
                    if (
                        tc_contig == cl_contig
                        and cl_start is not None
                        and tc_snp == cl_snp
                        and tc_key == cl_key
                    ):
                        min_dist = max(0, max(tc_start, cl_start) - min(tc_end or tc_start, cl_end or cl_start))
                        if min_dist <= self.clustering_window_bp:
                            cl.append(tc)
                            attached = True
                            break
            if not attached:
                unassigned_tier_c.append(tc)

        # Summarize unassigned Tier C partial fragments for research review (never promoted to primary findings)
        self._summarize_retained_tier_c(unassigned_tier_c)

        # 3. Relationship Mapping and Concordance Calculation
        findings: List[ReconciledFinding] = []

        for cluster in clusters:
            if not cluster:
                continue

            conflict = self._detect_explicit_conflicts(cluster)
            primary_det, relationships = self._establish_relationships(cluster)
            concordance = self._calculate_concordance(cluster, relationships, conflict)
            unique_res = sorted({
                e.provenance.source_resource
                for e in cluster
                if e.status == SourceEvidenceStatus.REPORTED and e.provenance
            })
            if conflict:
                ev_support = EvidenceSupportState.DISCREPANCY_REQUIRES_REVIEW.value
            elif len(unique_res) >= 2:
                ev_support = EvidenceSupportState.MULTI_RESOURCE_SUPPORT.value
            elif len(unique_res) == 1:
                ev_support = EvidenceSupportState.SINGLE_SOURCE_SUPPORT.value
            else:
                ev_support = EvidenceSupportState.NO_DETECTION_REPORTED.value

            context = self._aggregate_context(cluster)
            locus_sum = self._build_locus_summary(cluster, context, relationships, primary_det)
            merged_resistance = self._aggregate_resistance(cluster, locus_sum)
            merged_mutations = self._aggregate_mutations(cluster)

            orig_names = {
                r_name: str(ann.get("determinant") or ann.get("gene_symbol") or "")
                for r_name, ann in (locus_sum.database_annotations or {}).items()
            }

            canon_entry_for_find = lookup_canonical_entry(primary_det, locus_sum.gene_family)
            canon_det_name = (
                canon_entry_for_find.canonical_gene
                if (canon_entry_for_find and not canon_entry_for_find.is_family_only)
                else (locus_sum.resolved_allele or primary_det)
            )

            finding = ReconciledFinding(
                finding_id=f"find_{uuid.uuid4().hex[:8]}",
                primary_determinant=primary_det,
                canonical_determinant=canon_det_name,
                original_resource_names=orig_names,
                approved_aliases=locus_sum.approved_aliases,
                gene_family=locus_sum.gene_family,
                allele=locus_sum.resolved_allele,
                biological_role=locus_sum.biological_role,
                resistance_category=locus_sum.resistance_category,
                confidence_tier=locus_sum.confidence_tier,
                confidence_reason=locus_sum.confidence_reason,
                completeness_state=locus_sum.completeness_state,
                identification_level=locus_sum.identification_level,
                requires_snp_confirmation=locus_sum.requires_snp_confirmation,
                snp_confirmation_status=locus_sum.snp_confirmation_status,
                is_primary_resistance_determinant=locus_sum.is_primary_resistance_determinant,
                relevant_limitations=locus_sum.relevant_limitations,
                concordance=concordance,
                evidence_support=ev_support,
                supporting_resources=unique_res,
                supporting_resource_count=len(unique_res),
                normalized_evidence_ids=[e.evidence_id for e in cluster],
                relationships=relationships,
                reconciled_resistance=merged_resistance,
                reconciled_mutations=merged_mutations,
                genomic_locus=context,
                locus_summary=locus_sum,
            )
            findings.append(finding)

        # 3b. Sequence- & locus-aware physical-locus consolidation (DEF-004 & A1: 1 row per physical locus)
        findings = self._consolidate_physical_loci(findings)

        # 4. Assess genomic neighborhoods across all findings on the same contig
        self._enrich_genomic_neighborhoods(findings)

        return findings

    @staticmethod
    def _interval_overlap_metrics(
        s1: int, e1: int, s2: int, e2: int
    ) -> Tuple[int, float, float]:
        """Return (overlap_bp, reciprocal_overlap_of_shorter, containment_of_second)."""
        lo1, hi1 = min(s1, e1), max(s1, e1)
        lo2, hi2 = min(s2, e2), max(s2, e2)
        ov = max(0, min(hi1, hi2) - max(lo1, lo2) + 1)
        if ov <= 0:
            return 0, 0.0, 0.0
        len1 = max(1, hi1 - lo1 + 1)
        len2 = max(1, hi2 - lo2 + 1)
        return ov, ov / min(len1, len2), ov / len2

    def _consolidate_physical_loci(self, findings: List[ReconciledFinding]) -> List[ReconciledFinding]:
        """
        Enforces one row per physical genomic locus (DEF-004 & A1) using general,
        non-sample-specific sequence- and locus-aware rules:
          1. When >=2 independent engines confirm a gene at a physical locus (same contig & strand,
             >=50% reciprocal overlap or >=70% containment), an overlapping single-source finding
             from a database already supporting that locus (or carrying RequiresSNPConfirmation)
             is demoted into `alternative_labels` with an explicit reason code rather than emitted
             as a spurious additional primary determinant (e.g. MEGARes SULII/FOLP overlapping sul1,
             or MERR2 overlapping merR).
          2. When two single-source findings share the exact same physical ORF (>=85% reciprocal
             overlap on same contig & strand) AND resolve to the same canonical determinant entry
             (e.g. CARD/RGI tetR and MEGARes TETRM), they consolidate into one physical locus row
             with the SNP-gated/secondary label preserved in `alternative_labels`.
          3. Genuine distinct determinants at non-overlapping loci (e.g. a real sul2 at a separate
             locus) or distinct non-alias single-source genes (e.g. blaCTX-M-15 vs blaSHV-12) are
             never merged or demoted.
        """
        if len(findings) <= 1:
            return findings

        def _winner_rank(f: ReconciledFinding):
            ls = f.locus_summary
            tier_rank = 2 if f.confidence_tier == ConfidenceTier.TIER_A.value else (1 if f.confidence_tier == ConfidenceTier.TIER_B.value else 0)
            bitscore = float(ls.bitscore) if (ls and ls.bitscore is not None) else 0.0
            ident = float(ls.best_identity) if (ls and ls.best_identity is not None) else 0.0
            rcov = float(ls.best_reference_coverage) if (ls and ls.best_reference_coverage is not None) else 0.0
            return (
                f.supporting_resource_count,
                not f.requires_snp_confirmation,
                tier_rank,
                f.is_primary_resistance_determinant,
                bitscore,
                ident,
                rcov,
                f.primary_determinant,
            )

        ordered = sorted(findings, key=_winner_rank, reverse=True)
        accepted: List[ReconciledFinding] = []

        for cand in ordered:
            c_loc = cand.genomic_locus
            if not c_loc or not c_loc.contig or c_loc.start is None or c_loc.end is None:
                accepted.append(cand)
                continue

            c_entry = lookup_canonical_entry(cand.primary_determinant, cand.gene_family)
            c_canon_name = c_entry.canonical_gene.lower() if c_entry else (cand.canonical_determinant or cand.primary_determinant).lower()
            merged_into: Optional[Tuple[ReconciledFinding, str, str]] = None

            for winner in accepted:
                w_loc = winner.genomic_locus
                if not w_loc or w_loc.contig != c_loc.contig or w_loc.start is None or w_loc.end is None:
                    continue
                if w_loc.strand and c_loc.strand and w_loc.strand != c_loc.strand:
                    continue

                ov_bp, recip_ov, cand_cont = self._interval_overlap_metrics(
                    w_loc.start, w_loc.end, c_loc.start, c_loc.end
                )
                if ov_bp <= 0:
                    continue

                w_entry = lookup_canonical_entry(winner.primary_determinant, winner.gene_family)
                w_canon_name = w_entry.canonical_gene.lower() if w_entry else (winner.canonical_determinant or winner.primary_determinant).lower()

                # Rule 1: Multi-engine consensus locus (>=2 independent engines) absorbs overlapping
                # single-source cross-hits from an already-represented database or SNP-gated cross-hits.
                if (
                    winner.supporting_resource_count >= 2
                    and cand.supporting_resource_count == 1
                    and (recip_ov >= 0.50 or cand_cont >= 0.70)
                ):
                    cand_res = cand.supporting_resources[0] if cand.supporting_resources else ""
                    same_db_cross_hit = cand_res in set(winner.supporting_resources)
                    same_cat = (
                        winner.resistance_category == cand.resistance_category
                        or bool(
                            set(winner.reconciled_resistance.antimicrobial_class or [])
                            & set(cand.reconciled_resistance.antimicrobial_class or [])
                        )
                    )
                    if same_cat and (same_db_cross_hit or cand.requires_snp_confirmation):
                        if cand.requires_snp_confirmation:
                            reason_code = "SAME_LOCUS_SNP_DEPENDENT_CROSS_HIT"
                            reason_msg = (
                                f"Single-source SNP-dependent annotation '{cand.primary_determinant}' ({cand_res}) "
                                f"overlaps multi-engine consensus locus '{winner.primary_determinant}' "
                                f"({recip_ov * 100:.1f}% overlap on {c_loc.contig}:{c_loc.start}..{c_loc.end}); "
                                "retained as non-primary alternative label."
                            )
                        else:
                            reason_code = "SAME_LOCUS_MULTI_ENGINE_CONSENSUS_DEMOTED"
                            reason_msg = (
                                f"Single-source reference label '{cand.primary_determinant}' ({cand_res}, "
                                f"acc={cand.locus_summary.representative_accession if cand.locus_summary else 'N/A'}) "
                                f"overlaps multi-engine consensus locus '{winner.primary_determinant}' "
                                f"({winner.supporting_resource_count} independent engines, {recip_ov * 100:.1f}% overlap); "
                                "demoted to non-primary alternative label to prevent duplicate resistance counting."
                            )
                        merged_into = (winner, reason_code, reason_msg)
                        break

                # Rule 2: Exact same physical ORF (>=85% reciprocal overlap) sharing canonical determinant entry
                # where one record carried RequiresSNPConfirmation (e.g. CARD/RGI tetR + MEGARes TETRM).
                if (
                    recip_ov >= 0.85
                    and w_entry is not None
                    and c_entry is not None
                    and w_canon_name == c_canon_name
                    and winner.requires_snp_confirmation != cand.requires_snp_confirmation
                ):
                    cand_res = cand.supporting_resources[0] if cand.supporting_resources else "unknown"
                    reason_code = "SAME_LOCUS_EQUIVALENT_ALIAS_CONSOLIDATED"
                    reason_msg = (
                        f"Overlapping alias '{cand.primary_determinant}' ({cand_res}, RequiresSNPConfirmation={cand.requires_snp_confirmation}) "
                        f"maps to the same canonical determinant '{winner.canonical_determinant or winner.primary_determinant}' "
                        f"at the same physical ORF ({recip_ov * 100:.1f}% overlap); consolidated as alternative label."
                    )
                    merged_into = (winner, reason_code, reason_msg)
                    break

            if merged_into is not None:
                winner, reason_code, reason_msg = merged_into
                c_ls = cand.locus_summary
                alt_entry = {
                    "label": cand.primary_determinant,
                    "canonical_determinant": cand.canonical_determinant,
                    "resource": cand.supporting_resources[0] if cand.supporting_resources else "unknown",
                    "reference_accession": c_ls.representative_accession if c_ls else None,
                    "identity_percent": c_ls.best_identity if c_ls else None,
                    "reference_coverage_percent": c_ls.best_reference_coverage if c_ls else None,
                    "coordinates": f"{c_loc.contig}:{c_loc.start}..{c_loc.end}({c_loc.strand or '+'})",
                    "requires_snp_confirmation": cand.requires_snp_confirmation,
                    "snp_confirmation_status": cand.snp_confirmation_status,
                    "raw_observation_count": c_ls.raw_reference_match_count if c_ls else len(cand.normalized_evidence_ids),
                    "reason_code": reason_code,
                    "reason": reason_msg,
                }
                winner.alternative_labels.append(alt_entry)
                # Preserve traceability of normalized evidence & alternative reference accessions
                for eid in cand.normalized_evidence_ids:
                    if eid not in winner.normalized_evidence_ids:
                        winner.normalized_evidence_ids.append(eid)
                if winner.locus_summary and c_ls and c_ls.representative_accession:
                    if c_ls.representative_accession not in winner.locus_summary.alternative_reference_ids:
                        winner.locus_summary.alternative_reference_ids.append(c_ls.representative_accession)
            else:
                accepted.append(cand)

        # Deterministic output ordering by genomic coordinate
        accepted.sort(
            key=lambda f: (
                (f.genomic_locus.contig or "") if f.genomic_locus else "",
                (f.genomic_locus.start if (f.genomic_locus and f.genomic_locus.start is not None) else 10**12),
                (f.genomic_locus.end if (f.genomic_locus and f.genomic_locus.end is not None) else 10**12),
                f.primary_determinant,
            )
        )
        return accepted

    def _summarize_retained_tier_c(self, unassigned_tier_c: List[NormalizedSourceEvidence]) -> None:
        """Group retained Tier C partial alignments by (gene, contig, coordinate_window) for research review."""
        grouped: Dict[Tuple[str, str, int], List[NormalizedSourceEvidence]] = {}
        for ev in unassigned_tier_c:
            g = ev.detection.gene or "UNKNOWN"
            c = (ev.context.contig if ev.context and ev.context.contig else "contig")
            s_bin = ((ev.context.start or 0) // 500) if (ev.context and ev.context.start is not None) else 0
            grouped.setdefault((g, c, s_bin), []).append(ev)

        summaries: List[Dict[str, Any]] = []
        for (gene, contig, _sbin), evs in sorted(grouped.items(), key=lambda x: (x[0][1], x[0][2], x[0][0])):
            best = max(
                evs,
                key=lambda e: (e.detection.reference_coverage or 0.0, e.detection.identity or 0.0),
            )
            starts = [e.context.start for e in evs if e.context and e.context.start is not None]
            ends = [e.context.end for e in evs if e.context and e.context.end is not None]
            summaries.append({
                "gene_or_family": gene,
                "resource": best.provenance.source_resource if best.provenance else "unknown",
                "confidence_tier": ConfidenceTier.TIER_C.value,
                "completeness_state": best.detection.completeness_state or "PARTIAL_GENE_MATCH",
                "identification_level": best.detection.identification_level or "PARTIAL_SEQUENCE_SIMILARITY",
                "contig": contig,
                "start": min(starts) if starts else None,
                "end": max(ends) if ends else None,
                "strand": best.context.strand if best.context else None,
                "best_identity_percent": best.detection.identity,
                "best_reference_coverage_percent": best.detection.reference_coverage,
                "best_query_coverage_percent": best.detection.query_coverage,
                "raw_hit_count": len(evs),
                "representative_accession": best.detection.reference_accession or best.detection.reference_id,
                "reason": best.detection.confidence_reason or "Partial low-coverage alignment retained for research review only.",
            })
        self.last_retained_tier_c_summaries = summaries

    def _can_merge_pair(
        self,
        ref_ev: NormalizedSourceEvidence,
        tgt_ev: NormalizedSourceEvidence,
        spatial_overlap: bool,
    ) -> bool:
        """Scientifically guarded equivalence check between two normalized evidence records."""
        c_key, c_entry, c_snp = self._canonical_identity(ref_ev)
        t_key, t_entry, t_snp = self._canonical_identity(tgt_ev)

        # Rule A: Never merge an SNP-confirmation-required gene (e.g. FOLP) with a non-SNP gene (e.g. SULI/sul1)
        if c_snp != t_snp:
            return False

        # Rule B: Never merge distinct MerR paralogues (MERR1 vs MERR2)
        if {c_key, t_key} == {"merr1", "merr2"}:
            return False

        # Rule C: Never merge two distinct OXA allele numbers (e.g. blaOXA-1 vs blaOXA-48)
        c_oxa_num = self._extract_oxa_allele_number(ref_ev.detection.gene)
        t_oxa_num = self._extract_oxa_allele_number(tgt_ev.detection.gene)
        if c_oxa_num and t_oxa_num and c_oxa_num != t_oxa_num:
            return False

        # Rule D: Generic OXA family only merges with specific blaOXA allele if spatially overlapping at the same locus
        if "oxa_family" in (c_key, t_key):
            if not spatial_overlap:
                return c_key == t_key
            other_gene = (tgt_ev.detection.gene if c_key == "oxa_family" else ref_ev.detection.gene).lower()
            return "oxa" in other_gene

        # Rule E: Canonical registry alias equivalence (e.g. SULI == sul1, ANT3-DPRIME == aadA1, CATA == catA1, TETB == tet(B), TETC == tet(C), TETRM == tetR)
        if c_key and c_key == t_key:
            return True

        c_gene = ref_ev.detection.gene.lower()
        t_gene = tgt_ev.detection.gene.lower()
        c_gene_clean = self._clean_name(c_gene)
        t_gene_clean = self._clean_name(t_gene)

        if c_gene == t_gene or (c_gene_clean and c_gene_clean == t_gene_clean):
            return True

        # Point mutations on the exact same target gene reconcile cleanly:
        #   - At the same genomic locus (spatial_overlap=True): combine all mutations on that gene (e.g. gyrA S83L + D87N)
        #   - Without coordinates: merge when same position or same mutation notation
        if ref_ev.mutation and tgt_ev.mutation:
            c_mt = self._extract_mutation_target_gene(ref_ev.mutation.target)
            t_mt = self._extract_mutation_target_gene(tgt_ev.mutation.target)
            if c_mt and c_mt == t_mt:
                if spatial_overlap:
                    return True
                if (
                    (ref_ev.mutation.protein_position is not None and ref_ev.mutation.protein_position == tgt_ev.mutation.protein_position)
                    or (ref_ev.mutation.mutation_notation != "NOT_PROVIDED" and ref_ev.mutation.mutation_notation == tgt_ev.mutation.mutation_notation)
                ):
                    return True

        # DEF-007: Never merge distinct genes via broad family names (e.g. blaCTX-M-15 vs blaSHV-12)
        # or naive substring matching (e.g. SULI vs SULII). Only allow:
        #   (a) numbered alleles of the EXACT same specific gene stem (e.g. blaTEM-1 vs blaTEM-116 -> 'tem',
        #       aac(6')-Ib-cr vs AAC(6')-Ib10 -> "aac(6')-ib"), or
        #   (b) a generic family label (e.g. MEGARes 'CTX'/'CTX-M'/'SHV'/'TEM'/'MCR') with its own numbered
        #       allele (e.g. 'blaCTX-M-14', 'mcr-1.1') when spatially overlapping at the exact same locus.
        if spatial_overlap:
            c_stem = self._extract_numbered_gene_stem(ref_ev.detection.gene)
            t_stem = self._extract_numbered_gene_stem(tgt_ev.detection.gene)
            if c_stem and t_stem and c_stem == t_stem:
                return True
            _GENERIC_STEM_FAMILIES = {"ctx": "ctxm", "mcr": "mcr"}
            if c_stem:
                c_stem_clean = self._clean_name(c_stem)
                if t_gene_clean == c_stem_clean:
                    return True
                if t_gene_clean in _GENERIC_STEM_FAMILIES and c_stem_clean.startswith(_GENERIC_STEM_FAMILIES[t_gene_clean]):
                    return True
            if t_stem:
                t_stem_clean = self._clean_name(t_stem)
                if c_gene_clean == t_stem_clean:
                    return True
                if c_gene_clean in _GENERIC_STEM_FAMILIES and t_stem_clean.startswith(_GENERIC_STEM_FAMILIES[c_gene_clean]):
                    return True

        return False

    @staticmethod
    def _extract_mutation_target_gene(target: Optional[str]) -> str:
        """
        Extract concise canonical gene target from mutation target strings across tools, e.g.:
          'gyrA' -> 'gyra'
          'gyrA_S83L' -> 'gyra'
          'Escherichia coli gyrA conferring resistance to fluoroquinolones' -> 'gyra'
          'Escherichia coli PtsI with mutation conferring resistance to fosfomycin' -> 'ptsi'
          'GyrA with mutation conferring fluoroquinolone resistance' -> 'gyra'
        """
        raw = (target or "").strip()
        if not raw:
            return ""
        # Handle gene_MUT notation like gyrA_S83L
        if "_" in raw and " " not in raw:
            return raw.split("_", 1)[0].strip().lower()
        if " " not in raw:
            return raw.lower()
        # Handle CARD verbose ARO names: '<Genus> <species> <gene> conferring/with ...' or '<Gene> with ...'
        m = re.search(r"\b([A-Za-z][A-Za-z0-9]{1,7})\s+(?:conferring|with\s+mutation|mutants?)\b", raw, re.I)
        if m:
            return m.group(1).lower()
        return raw.split()[0].lower()

    @staticmethod
    def _extract_numbered_gene_stem(gene: str) -> Optional[str]:
        """
        Extract specific beta-lactamase/AMR gene stem for numbered alleles like:
          - 'blaTEM-1'/'blaTEM-116' -> 'tem'
          - 'blaCTX-M-15' -> 'ctx-m'
          - 'blaSHV-12' -> 'shv'
          - 'mcr-1.1' -> 'mcr-1'
          - "aac(6')-Ib-cr" / "aac(6')-Ib-cr5" / "AAC(6')-Ib10" -> "aac(6')-ib"
        Returns None for unnumbered or protected distinct names (e.g. OXA alleles are guarded separately).
        """
        g = (gene or "").strip().lower()
        # Specific aminoglycoside acetyltransferase subclass aac(6')-Ib alleles (Ib, Ib-cr, Ib-cr5, Ib10, etc.)
        if re.fullmatch(r"aac\(6'\)-ib(?:[-]?[a-z]*\d*|\d+)", g):
            return "aac(6')-ib"
        # Mobile colistin resistance alleles (mcr-1.1 -> mcr-1; never merges mcr-1 with mcr-2)
        m_mcr = re.fullmatch(r"(mcr-\d+)(?:\.\d+)?", g)
        if m_mcr:
            return m_mcr.group(1)
        for prefix in ("bla_", "bla-", "bla"):
            if g.startswith(prefix):
                g = g[len(prefix):]
                break
        m = re.fullmatch(r"([a-z][a-z0-9]*(?:-[a-z]+)?)-\d+[a-z]?", g)
        if not m:
            return None
        stem = m.group(1)
        if stem == "oxa":
            return None
        return stem

    def _cluster_evidence(self, evidences: List[NormalizedSourceEvidence]) -> List[List[NormalizedSourceEvidence]]:
        """
        Deterministically and spatially clusters evidence by contig and coordinate overlap/proximity
        within `clustering_window_bp`, using canonical alias harmonization and non-merge guards.
        Sorting input evidence first ensures reconciliation is completely permutation-invariant.
        """
        sorted_evs = sorted(
            evidences,
            key=lambda e: (
                (e.context.contig or "") if e.context else "",
                (e.context.start if (e.context and e.context.start is not None) else 10**12),
                (e.context.end if (e.context and e.context.end is not None) else 10**12),
                (e.context.strand or "") if e.context else "",
                0 if (e.provenance and e.provenance.source_resource in ("amrfinderplus", "resfinder", "card_rgi")) else 1,
                (e.provenance.source_resource if e.provenance else ""),
                (e.detection.gene or "").lower(),
                (e.detection.reference_accession or e.detection.reference_id or ""),
                e.evidence_id,
            ),
        )
        clusters: List[List[NormalizedSourceEvidence]] = []
        visited = set()

        for i, ref_ev in enumerate(sorted_evs):
            if i in visited:
                continue

            current_cluster = [ref_ev]
            visited.add(i)

            c_contig = ref_ev.context.contig if ref_ev.context else None
            c_start = ref_ev.context.start if ref_ev.context else None
            c_end = ref_ev.context.end if ref_ev.context else None

            for j, tgt_ev in enumerate(sorted_evs):
                if j in visited:
                    continue

                t_contig = tgt_ev.context.contig if tgt_ev.context else None
                t_start = tgt_ev.context.start if tgt_ev.context else None
                t_end = tgt_ev.context.end if tgt_ev.context else None

                should_cluster = False

                # Case 1: Both records have coordinates on the same contig
                if c_contig and t_contig and c_contig == t_contig and c_start is not None and t_start is not None:
                    min_dist = max(0, max(c_start, t_start) - min(c_end or c_start, t_end or t_start))
                    if min_dist <= self.clustering_window_bp:
                        should_cluster = self._can_merge_pair(ref_ev, tgt_ev, spatial_overlap=True)

                # Case 2: Semantic / canonical fallback when one or both records lack coordinates
                if not should_cluster and (not c_contig or not t_contig or c_start is None or t_start is None):
                    ident = self._can_merge_pair(ref_ev, tgt_ev, spatial_overlap=True)
                    mut = False
                    if ref_ev.mutation and tgt_ev.mutation:
                        mut = (
                            ref_ev.mutation.target.lower() == tgt_ev.mutation.target.lower()
                            and ref_ev.mutation.mutation_notation == tgt_ev.mutation.mutation_notation
                        )
                    if ident or mut:
                        should_cluster = True

                if should_cluster:
                    current_cluster.append(tgt_ev)
                    visited.add(j)

            clusters.append(current_cluster)

        return clusters

    def _establish_relationships(self, cluster: List[NormalizedSourceEvidence]) -> Tuple[str, Dict[str, str]]:
        """
        Determines the primary determinant string and the inter-resource semantic
        relationships (SAME_DETERMINANT, SAME_ALLELE, SAME_GENE_FAMILY, etc).
        """
        relationships: Dict[str, str] = {}
        if not cluster:
            return "UNKNOWN", relationships

        def _is_specific_allele_or_gene(ev: NormalizedSourceEvidence) -> bool:
            g = ev.detection.gene or ""
            if " " in g:
                return False
            entry = lookup_canonical_entry(g, ev.detection.family)
            if entry and entry.is_family_only:
                return False
            return not g.isupper()

        # Select primary representative (prioritize TIER_A, FULL, concise specific symbol over all-caps/verbose CARD prose, highest identity/coverage)
        sorted_ev = sorted(
            cluster,
            key=lambda x: (
                x.detection.confidence_tier == ConfidenceTier.TIER_A.value,
                x.detection.partial_full_state == "FULL",
                _is_specific_allele_or_gene(x),
                x.detection.identity or 0.0,
                x.detection.reference_coverage or x.detection.coverage or 0.0,
            ),
            reverse=True,
        )
        primary = sorted_ev[0]
        primary_det = primary.detection.allele if primary.detection.allele != "NOT_PROVIDED" else primary.detection.gene

        # If cluster holds multiple distinct point mutations on the same target gene (e.g. gyrA S83L + D87N),
        # represent the locus by its concise target gene symbol (e.g. 'gyrA') while preserving all mutations in reconciled_mutations.
        cluster_mut_notations = {
            (e.mutation.mutation_notation or "").upper()
            for e in cluster
            if e.mutation and e.mutation.mutation_notation
        }
        if len(cluster_mut_notations) >= 2:
            concise_targets = [
                e.mutation.target
                for e in sorted_ev
                if e.mutation and e.mutation.target and " " not in e.mutation.target and "_" not in e.mutation.target
            ]
            if concise_targets:
                primary_det = concise_targets[0]
            elif primary.mutation:
                primary_det = self._extract_mutation_target_gene(primary.mutation.target) or primary_det

        # If multiple resources support a curated canonical determinant (e.g. blaTEM-1 across AMRFinderPlus/CARD/MEGARes/ResFinder),
        # prefer the canonical gene name when source-specific sub-alleles or group aliases differ across databases (e.g. ResFinder blaTEM-1A
        # vs AMRFinderPlus blaTEM-1, CARD TEM-1, MEGARes TEM) rather than presenting one resource's sub-allele as unanimous.
        unique_res = {e.provenance.source_resource for e in cluster if e.provenance}
        p_key, p_entry, _p_snp = self._canonical_identity(primary)
        if p_entry and not p_entry.is_family_only and len(unique_res) >= 2:
            per_res_raw_dets = {
                e.provenance.source_resource: (e.detection.allele if e.detection.allele != "NOT_PROVIDED" else e.detection.gene)
                for e in sorted_ev
                if e.provenance and (e.detection.allele != "NOT_PROVIDED" or e.detection.gene)
            }
            distinct_norm_dets = {
                self._clean_name(v) for v in per_res_raw_dets.values() if v
            }
            if primary_det.isupper() or len(distinct_norm_dets) > 1:
                primary_det = p_entry.canonical_gene

        p_gene = primary.detection.gene.lower()
        p_fam = primary.detection.family.lower() if primary.detection.family != "NOT_PROVIDED" else p_gene
        p_gene_clean = self._clean_name(primary.detection.gene)
        p_allele_clean = self._clean_name(primary.detection.allele) if primary.detection.allele != "NOT_PROVIDED" else None
        p_fam_clean = self._clean_name(primary.detection.family) if primary.detection.family != "NOT_PROVIDED" else p_gene_clean

        for ev in cluster:
            t_gene = ev.detection.gene.lower()
            t_fam = ev.detection.family.lower() if ev.detection.family != "NOT_PROVIDED" else t_gene
            t_gene_clean = self._clean_name(ev.detection.gene)
            t_allele_clean = self._clean_name(ev.detection.allele) if ev.detection.allele != "NOT_PROVIDED" else None
            t_fam_clean = self._clean_name(ev.detection.family) if ev.detection.family != "NOT_PROVIDED" else t_gene_clean
            t_key, _t_entry, _t_snp = self._canonical_identity(ev)

            rel = RelationType.UNRESOLVED_RELATIONSHIP.value

            if primary.mutation and ev.mutation:
                p_mt = self._extract_mutation_target_gene(primary.mutation.target)
                t_mt = self._extract_mutation_target_gene(ev.mutation.target)
                if p_mt and p_mt == t_mt:
                    if primary.mutation.protein_position == ev.mutation.protein_position:
                        rel = RelationType.SAME_MUTATION.value
                    else:
                        rel = RelationType.SAME_DETERMINANT.value
            elif (
                (primary.detection.allele != "NOT_PROVIDED" and ev.detection.allele != "NOT_PROVIDED" and primary.detection.allele.lower() == ev.detection.allele.lower())
                or (p_allele_clean is not None and t_allele_clean is not None and p_allele_clean == t_allele_clean)
            ):
                rel = RelationType.SAME_ALLELE.value
            elif p_gene == t_gene or p_gene_clean == t_gene_clean or (p_key and p_key == t_key and p_key != "oxa_family"):
                rel = RelationType.SAME_DETERMINANT.value
            elif (
                t_key == "oxa_family"
                or p_key == "oxa_family"
                or p_fam == t_fam
                or p_fam_clean == t_fam_clean
                or p_fam in t_gene
                or t_fam in p_gene
                or p_fam_clean in t_gene_clean
                or t_fam_clean in p_gene_clean
            ):
                rel = RelationType.SAME_GENE_FAMILY.value
            elif set(primary.resistance.antimicrobial_class) & set(ev.resistance.antimicrobial_class):
                rel = RelationType.RELATED_FINDING.value

            relationships[ev.provenance.source_resource] = rel

        return primary_det, relationships

    def _detect_explicit_conflicts(self, cluster: List[NormalizedSourceEvidence]) -> bool:
        """Detects if a cluster contains both a REPORTED and NEGATIVE call for the exact same target."""
        reported_targets = set()
        negative_targets = set()

        for ev in cluster:
            t_gene = ev.detection.gene.lower()
            t_fam = ev.detection.family.lower() if ev.detection.family != "NOT_PROVIDED" else t_gene

            tgt = f"{t_fam}|{t_gene}"
            if ev.mutation:
                tgt = f"{t_fam}|{ev.mutation.target.lower()}|{ev.mutation.protein_position}"

            if ev.status == SourceEvidenceStatus.REPORTED:
                reported_targets.add(tgt)
            elif ev.status == SourceEvidenceStatus.NEGATIVE:
                negative_targets.add(tgt)

        return len(reported_targets & negative_targets) > 0

    def _calculate_concordance(
        self,
        cluster: List[NormalizedSourceEvidence],
        relationships: Dict[str, str],
        has_conflict: bool,
    ) -> str:
        """
        Quality-aware deterministic decision tree for concordance categorization.
        Weak fragments or unconfirmed SNP-gated hits cannot achieve HIGH_CONCORDANCE.
        """
        if has_conflict:
            return ConcordanceState.CONFLICTING_EVIDENCE.value

        reported = [ev for ev in cluster if ev.status == SourceEvidenceStatus.REPORTED]
        unique_resources = {ev.provenance.source_resource for ev in reported if ev.provenance}

        # Quality check: if all records are TIER_C, never report HIGH or MODERATE concordance
        has_strong_or_probable = any(
            ev.detection.confidence_tier in (None, ConfidenceTier.TIER_A.value, ConfidenceTier.TIER_B.value)
            for ev in reported
        )
        if not has_strong_or_probable:
            return ConcordanceState.LOW_CONCORDANCE.value

        if len(unique_resources) >= 2:
            rels_values = list(relationships.values())
            strong_matches = sum(
                1 for v in rels_values if v in (
                    RelationType.SAME_DETERMINANT.value,
                    RelationType.SAME_ALLELE.value,
                    RelationType.SAME_MUTATION.value,
                )
            )
            if strong_matches >= 2:
                return ConcordanceState.HIGH_CONCORDANCE.value
            return ConcordanceState.MODERATE_CONCORDANCE.value

        if len(unique_resources) == 1:
            return ConcordanceState.SINGLE_SOURCE_SUPPORT.value

        return ConcordanceState.NO_DETECTION_REPORTED.value

    def _build_locus_summary(
        self,
        cluster: List[NormalizedSourceEvidence],
        context: Optional[AMRGenomicContext],
        relationships: Optional[Dict[str, str]] = None,
        primary_determinant: Optional[str] = None,
    ) -> LocusSummary:
        """Aggregate overlapping reference matches into a single locus-level summary with role & tier metadata."""
        reported = [e for e in cluster if e.status == SourceEvidenceStatus.REPORTED] or cluster
        tier_ab = [e for e in reported if e.detection.confidence_tier != ConfidenceTier.TIER_C.value] or reported
        # Select ONE coherent representative alignment prioritizing completeness, coverage, identity, and curated resources
        # so displayed identity, reference coverage, query coverage, accession, and confidence explanation always refer
        # to the exact same alignment (never combining maxima across separate HSPs).
        best = max(
            tier_ab,
            key=lambda x: (
                x.detection.confidence_tier == ConfidenceTier.TIER_A.value,
                x.detection.partial_full_state == "FULL",
                round(
                    x.detection.reference_coverage
                    if x.detection.reference_coverage is not None
                    else (x.detection.coverage or 0.0),
                    4,
                ),
                round(x.detection.identity or 0.0, 4),
                1 if (x.provenance and x.provenance.source_resource in ("amrfinderplus", "resfinder", "card_rgi")) else 0,
                x.detection.score or 0.0,
            ),
        )
        ref_ids = list(dict.fromkeys(
            (e.detection.reference_accession or e.detection.reference_id)
            for e in reported
            if (e.detection.reference_accession or e.detection.reference_id)
        ))
        rep_acc = best.detection.reference_accession or best.detection.reference_id or None
        alt_refs = [r for r in ref_ids if r != rep_acc][:25]

        res_counts: Dict[str, int] = {}
        db_annots: Dict[str, Dict[str, object]] = {}
        raw_gene_names: Set[str] = set()
        source_allele_annots: Dict[str, str] = {}
        all_hsp_records: List[Dict[str, Any]] = []
        total_hsp_count = 0

        for e in reported:
            res_name = e.provenance.source_resource if e.provenance else "unknown"
            h_cnt = max(1, e.detection.hsp_count or 1)
            res_counts[res_name] = res_counts.get(res_name, 0) + h_cnt
            total_hsp_count += h_cnt
            if e.detection.hsp_records:
                all_hsp_records.extend(e.detection.hsp_records[:10])
            det_name = e.detection.allele if e.detection.allele != "NOT_PROVIDED" else e.detection.gene
            raw_gene_names.add((e.detection.gene or "").strip().lower())
            if res_name not in db_annots:
                fam_val = e.detection.family if e.detection.family not in (None, "", "NOT_PROVIDED") else None
                acc_val = e.detection.reference_accession or e.detection.reference_id or None
                rel_val = relationships.get(res_name) if relationships else None
                db_annots[res_name] = {
                    "determinant": det_name,
                    "gene_symbol": e.detection.gene,
                    "gene_family": fam_val,
                    "reference_accession": acc_val,
                    "relationship": rel_val,
                    "raw_observation_count": 0,
                }
                if det_name and det_name != "NOT_PROVIDED":
                    source_allele_annots[res_name] = det_name
            db_annots[res_name]["raw_observation_count"] = res_counts[res_name]

        exact_gene_agree = len(raw_gene_names) <= 1 if raw_gene_names else None

        # Alignment metrics strictly from the single selected representative alignment `best`
        # (never splice max identity from one alignment with max coverage from another).
        best_ident = best.detection.identity
        best_rcov = (
            best.detection.reference_coverage
            if best.detection.reference_coverage is not None
            else best.detection.coverage
        )
        best_qcov = best.detection.query_coverage
        if best_qcov is None and best.context and best.context.start is not None and best.context.end is not None:
            # Compute query contig coverage solely from `best`'s own alignment span when the true nucleotide
            # contig length is available (must be >= alignment end; never divide nt span by an aa Target length).
            best_span = abs(best.context.end - best.context.start) + 1
            min_valid_contig_len = max(best.context.start, best.context.end, best_span)
            contig_lens = [
                e.detection.query_length
                for e in reported
                if e.detection.query_length
                and e.detection.query_length >= min_valid_contig_len
                and (not e.provenance or e.provenance.source_resource != "amrfinderplus")
            ]
            if contig_lens:
                qlen_known = max(contig_lens)
                best_qcov = round(min(100.0, (best_span / qlen_known) * 100.0), 2)

        # Canonical registry lookup for family, aliases, role, category, and SNP gate
        p_det = primary_determinant or best.detection.gene
        canon_entry = lookup_canonical_entry(p_det, best.detection.family)
        if not canon_entry:
            for e in tier_ab:
                canon_entry = lookup_canonical_entry(e.detection.gene, e.detection.family)
                if canon_entry:
                    break

        # Distinguish canonical gene-level agreement from unanimous exact allele agreement
        n_res = len(db_annots)
        canonical_keys_per_res: Set[str] = set()
        allele_tokens_per_res: Set[str] = set()
        has_family_only_annot = False
        for r_name, r_det in sorted(source_allele_annots.items()):
            r_entry = lookup_canonical_entry(r_det, None)
            if r_entry and not r_entry.is_family_only:
                canonical_keys_per_res.add(r_entry.canonical_gene.lower())
            else:
                canonical_keys_per_res.add(self._clean_name(r_det))
            if r_det.isupper() or (r_entry and r_entry.is_family_only):
                has_family_only_annot = True
            allele_tokens_per_res.add(r_det.strip().lower())

        if n_res <= 1:
            canon_gene_agree: Optional[bool] = True if n_res == 1 else None
            exact_allele_agree: Optional[bool] = None
            agree_level = "SINGLE_SOURCE"
            agree_summary = f"Single-source detection ({next(iter(db_annots.keys()), 'unknown')}: {p_det})."
        else:
            canon_gene_agree = len(canonical_keys_per_res) == 1
            exact_allele_agree = (len(allele_tokens_per_res) == 1) and not has_family_only_annot
            annot_str = "; ".join(f"{k}: {v}" for k, v in sorted(source_allele_annots.items()))
            if exact_allele_agree:
                agree_level = "EXACT_ALLELE_AGREEMENT"
                agree_summary = f"Unanimous exact allele agreement on {p_det} across {n_res} resources ({annot_str})."
            elif canon_gene_agree:
                agree_level = "CANONICAL_GENE_AGREEMENT"
                canon_lbl = canon_entry.canonical_gene if (canon_entry and not canon_entry.is_family_only) else p_det
                agree_summary = (
                    f"Gene-level agreement on canonical {canon_lbl} across {n_res} resources; "
                    f"exact allele identification is not unanimous ({annot_str})."
                )
            else:
                agree_level = "GENE_FAMILY_AGREEMENT"
                agree_summary = (
                    f"Gene-family agreement across {n_res} resources without unanimous allele identification ({annot_str})."
                )

        fam = (
            canon_entry.gene_family
            if canon_entry
            else (best.detection.family if best.detection.family not in (None, "", "NOT_PROVIDED") else None)
        )
        allele = p_det if p_det not in (None, "", "NOT_PROVIDED") else None
        approved_aliases = list(canon_entry.approved_aliases) if canon_entry else sorted({e.detection.gene for e in reported if e.detection.gene})

        has_confirmed_mutation = any(
            e.mutation is not None and e.mutation.screening_state == MutationState.KNOWN_AMR_ASSOCIATED
            for e in tier_ab
        )
        req_snp = (
            (any(e.detection.requires_snp_confirmation for e in tier_ab) or bool(canon_entry and canon_entry.requires_snp_confirmation))
            and not has_confirmed_mutation
        )
        snp_status = (
            SNPConfirmationStatus.SNP_CONFIRMED.value
            if has_confirmed_mutation
            else (
                best.detection.snp_confirmation_status
                or (SNPConfirmationStatus.SNP_CONFIRMATION_REQUIRED.value if req_snp else SNPConfirmationStatus.NOT_REQUIRED.value)
            )
        )

        raw_classes = [c for e in tier_ab for c in (e.resistance.antimicrobial_class or [])]
        role, res_cat, _c_sym = infer_role_and_category(
            gene=p_det,
            family=fam,
            mechanism=best.resistance.mechanism,
            raw_classes=raw_classes,
            requires_snp=req_snp,
            is_point_mutation=(has_confirmed_mutation or best.detection.determinant_type == "POINT_MUTATION"),
        )

        # Preserve explicit source-ontology classifications established during normalization
        # (AMRFinderPlus Type=VIRULENCE/STRESS/Scope=plus/Method=INTERNAL_STOP, MEGARes Metals/Biocides/intrinsic Drugs, CARD overexpression).
        # Authoritative AMRFinderPlus Type=VIRULENCE or Scope=plus intrinsic classifications are NOT overridden by uncurated MEGARes-only hits
        # unless independently called as an acquired resistance gene by ResFinder or CARD/RGI.
        ev_roles = {e.detection.biological_role for e in tier_ab if e.detection.biological_role}
        ev_cats = {e.detection.resistance_category for e in tier_ab if e.detection.resistance_category}
        has_acquired_corroboration = any(
            e.provenance
            and e.provenance.source_resource in ("resfinder", "card_rgi")
            and e.detection.biological_role == BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE.value
            for e in tier_ab
        )
        has_amrf_virulence = any(
            e.provenance
            and e.provenance.source_resource == "amrfinderplus"
            and e.detection.resistance_category == ResistanceCategory.VIRULENCE.value
            for e in tier_ab
        )
        has_amrf_intrinsic = any(
            e.provenance
            and e.provenance.source_resource == "amrfinderplus"
            and e.detection.biological_role == BiologicalRole.INTRINSIC_RESISTANCE_DETERMINANT.value
            for e in tier_ab
        )
        has_disrupted_pseudogene = BiologicalRole.DISRUPTED_PSEUDOGENE.value in ev_roles or any(
            "INTERNAL_STOP" in (e.detection.detection_method or "").upper() for e in tier_ab
        )
        if has_disrupted_pseudogene:
            role = BiologicalRole.DISRUPTED_PSEUDOGENE
        elif (ev_cats and ev_cats == {ResistanceCategory.VIRULENCE.value}) or (has_amrf_virulence and not has_acquired_corroboration):
            role = BiologicalRole.VIRULENCE_FACTOR
            res_cat = ResistanceCategory.VIRULENCE
        elif ev_cats and ev_cats == {ResistanceCategory.HEAVY_METAL.value}:
            res_cat = ResistanceCategory.HEAVY_METAL
            if role not in (BiologicalRole.HEAVY_METAL_RESISTANCE_DETERMINANT, BiologicalRole.RESISTANCE_ASSOCIATED_REGULATOR):
                role = BiologicalRole.HEAVY_METAL_RESISTANCE_DETERMINANT
        elif ev_cats and ev_cats == {ResistanceCategory.BIOCIDE.value}:
            res_cat = ResistanceCategory.BIOCIDE
            role = BiologicalRole.BIOCIDE_RESISTANCE_DETERMINANT
        elif ev_cats and ev_cats == {ResistanceCategory.STRESS_OR_OTHER.value}:
            res_cat = ResistanceCategory.STRESS_OR_OTHER
            role = BiologicalRole.ACCESSORY_OR_CONTEXTUAL_GENE
        elif (has_amrf_intrinsic and not has_acquired_corroboration and not has_confirmed_mutation) or (
            ev_roles
            and not has_confirmed_mutation
            and ev_roles.issubset(
                {
                    BiologicalRole.INTRINSIC_RESISTANCE_DETERMINANT.value,
                    BiologicalRole.ACCESSORY_OR_CONTEXTUAL_GENE.value,
                    BiologicalRole.RESISTANCE_ASSOCIATED_REGULATOR.value,
                    BiologicalRole.SNP_DEPENDENT_DETERMINANT.value,
                }
            )
        ):
            if has_amrf_intrinsic or BiologicalRole.INTRINSIC_RESISTANCE_DETERMINANT.value in ev_roles:
                role = BiologicalRole.INTRINSIC_RESISTANCE_DETERMINANT
            elif BiologicalRole.ACCESSORY_OR_CONTEXTUAL_GENE.value in ev_roles:
                role = BiologicalRole.ACCESSORY_OR_CONTEXTUAL_GENE
            elif BiologicalRole.RESISTANCE_ASSOCIATED_REGULATOR.value in ev_roles:
                role = BiologicalRole.RESISTANCE_ASSOCIATED_REGULATOR

        # Confidence tier & primary determinant eligibility
        has_tier_a = any(e.detection.confidence_tier == ConfidenceTier.TIER_A.value for e in tier_ab)
        conf_tier = ConfidenceTier.TIER_A.value if (has_tier_a and not req_snp) else (best.detection.confidence_tier or ConfidenceTier.TIER_A.value)
        is_primary_abx = (
            res_cat == ResistanceCategory.ANTIBIOTIC
            and role in (
                BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE,
                BiologicalRole.TARGET_MODIFICATION_OR_MUTATION,
                BiologicalRole.EFFLUX_TRANSPORTER,
            )
            and not (req_snp and snp_status != SNPConfirmationStatus.SNP_CONFIRMED.value)
            and conf_tier in (ConfidenceTier.TIER_A.value, ConfidenceTier.TIER_B.value)
        )

        limitations: List[str] = []
        if has_disrupted_pseudogene:
            limitations.append(
                "Internal premature stop codon detected (AMRFinderPlus INTERNAL_STOP); likely non-functional pseudogene excluded from primary AMR calls."
            )
        if req_snp and snp_status != SNPConfirmationStatus.SNP_CONFIRMED.value:
            limitations.append(
                f"RequiresSNPConfirmation ({snp_status}): gene presence alone is not counted as confirmed antibiotic resistance."
            )
        if res_cat == ResistanceCategory.VIRULENCE:
            limitations.append("Virulence factor (non-AMR); excluded from antibiotic resistance counts.")
        elif res_cat == ResistanceCategory.HEAVY_METAL:
            limitations.append("Heavy-metal resistance determinant; excluded from antibiotic class counts.")
        elif res_cat == ResistanceCategory.BIOCIDE:
            limitations.append("Biocide/quaternary ammonium efflux determinant; excluded from antibiotic class counts.")
        elif res_cat == ResistanceCategory.STRESS_OR_OTHER:
            limitations.append("General stress-response determinant; excluded from antibiotic class counts.")
        elif role == BiologicalRole.INTRINSIC_RESISTANCE_DETERMINANT:
            limitations.append("Intrinsic chromosomal/housekeeping determinant; excluded from acquired AMR counts.")
        elif role == BiologicalRole.ACCESSORY_OR_CONTEXTUAL_GENE:
            limitations.append("Accessory/operon contextual gene; not counted as a standalone acquired resistance determinant.")
        elif role == BiologicalRole.RESISTANCE_ASSOCIATED_REGULATOR:
            limitations.append("Transcriptional regulator associated with resistance operon; not a standalone resistance effector.")

        total_match_count = sum(res_counts.values()) or len(reported)

        return LocusSummary(
            raw_reference_match_count=total_match_count,
            unique_reference_entry_count=len(ref_ids) or len(reported),
            contig=context.contig if context else None,
            query_start=context.start if context else None,
            query_end=context.end if context else None,
            strand=context.strand if context else None,
            gene_family=fam,
            resolved_allele=allele,
            best_identity=best_ident,
            best_query_coverage=best_qcov,
            best_reference_coverage=best_rcov,
            alignment_length=best.detection.alignment_length,
            mismatches=best.detection.mismatches,
            gaps=best.detection.gaps,
            evalue=best.detection.e_value,
            bitscore=best.detection.score,
            representative_accession=rep_acc,
            alternative_reference_ids=alt_refs,
            source_database=best.provenance.source_resource if best.provenance else None,
            source_database_version=best.provenance.database_version if best.provenance else None,
            resource_evidence_counts=dict(sorted(res_counts.items())),
            database_annotations=dict(sorted(db_annots.items())),
            exact_gene_agreement=exact_gene_agree,
            canonical_gene_agreement=canon_gene_agree,
            exact_allele_agreement=exact_allele_agree,
            agreement_level=agree_level,
            agreement_summary=agree_summary,
            source_allele_annotations=dict(sorted(source_allele_annots.items())),
            confidence_tier=conf_tier,
            confidence_reason=best.detection.confidence_reason,
            completeness_state=best.detection.completeness_state,
            identification_level=best.detection.identification_level,
            biological_role=role.value,
            resistance_category=res_cat.value,
            requires_snp_confirmation=req_snp,
            snp_confirmation_status=snp_status,
            is_primary_resistance_determinant=is_primary_abx,
            approved_aliases=approved_aliases,
            hsp_count=total_hsp_count,
            individual_hsp_evidence=all_hsp_records[:15],
            relevant_limitations=limitations,
        )

    def _aggregate_resistance(
        self,
        cluster: List[NormalizedSourceEvidence],
        locus_sum: Optional[LocusSummary] = None,
    ) -> AMRResistance:
        mechs = set()
        raw_classes = set()
        compounds = set()
        phenos = set()
        ontologies = set()

        for ev in cluster:
            if ev.status == SourceEvidenceStatus.REPORTED:
                if ev.resistance.mechanism != "NOT_PROVIDED":
                    mechs.add(ev.resistance.mechanism)
                raw_classes.update(ev.resistance.antimicrobial_class)
                compounds.update(ev.resistance.antimicrobial_compound)
                phenos.update(ev.resistance.predicted_phenotypes)
                ontologies.update(ev.resistance.ontology_ids)

        has_normalized_partitions = any(
            ev.resistance.antibiotic_classes or ev.resistance.biocide_classes or ev.resistance.heavy_metal_classes
            for ev in cluster
            if ev.status == SourceEvidenceStatus.REPORTED
        )
        part = partition_normalized_classes(list(raw_classes) + list(compounds))
        if has_normalized_partitions:
            canonical_classes = part["all_canonical_classes"] or sorted(list(raw_classes))
        else:
            canonical_classes = sorted(list(raw_classes)) or part["all_canonical_classes"]

        return AMRResistance(
            mechanism=", ".join(sorted(mechs)) if mechs else "NOT_PROVIDED",
            antimicrobial_class=canonical_classes,
            antibiotic_classes=part["antibiotic_classes"],
            biocide_classes=part["biocide_classes"],
            heavy_metal_classes=part["heavy_metal_classes"],
            antimicrobial_compound=sorted(list(compounds)),
            predicted_phenotypes=sorted(list(phenos or compounds)),
            ontology_ids=sorted(list(ontologies)),
            resistance_category=locus_sum.resistance_category if locus_sum else None,
            biological_role=locus_sum.biological_role if locus_sum else None,
        )

    def _aggregate_mutations(self, cluster: List[NormalizedSourceEvidence]) -> List[AMRMutation]:
        muts: Dict[Tuple[str, str], AMRMutation] = {}
        for ev in cluster:
            m = ev.mutation
            if m:
                t_norm = self._extract_mutation_target_gene(m.target)
                n_norm = (m.mutation_notation or "").strip().upper()
                key = (t_norm, n_norm)
                if key not in muts:
                    muts[key] = m
                else:
                    # Prefer concise gene target symbol (e.g. 'gyrA') over verbose CARD ARO descriptions
                    existing = muts[key]
                    if " " in (existing.target or "") and " " not in (m.target or ""):
                        muts[key] = m
        return list(muts.values())

    def _aggregate_context(self, cluster: List[NormalizedSourceEvidence]) -> Optional[AMRGenomicContext]:
        """
        Determines locus coordinates from the highest-confidence full-length (Tier A/B)
        alignments in the cluster rather than taking min(starts)..max(ends) across flanking tails.
        """
        core = [
            ev for ev in cluster
            if ev.context and ev.context.start is not None and ev.detection.confidence_tier != ConfidenceTier.TIER_C.value
        ]
        if not core:
            core = [ev for ev in cluster if ev.context and ev.context.start is not None]
        if not core:
            contig_only = next((ev.context.contig for ev in cluster if ev.context and ev.context.contig), None)
            return AMRGenomicContext(contig=contig_only) if contig_only else None

        # Prefer curated gene-level coordinates from AMRFinderPlus/ResFinder/CARD or highest ref-coverage MEGARes hit.
        # On exact (curated, tier_a, ref_coverage, identity) ties, prefer full-CDS nucleotide/ORF coordinate engines
        # (ResFinder / CARD Prodigal ORF, which include the terminal 3-bp stop codon per GenBank CDS convention)
        # over translated protein-only coordinates (AMRFinderPlus BLASTX/ALLELEX, which exclude the stop codon).
        best_coord_ev = max(
            core,
            key=lambda x: (
                x.provenance.source_resource in ("amrfinderplus", "resfinder", "card_rgi") if x.provenance else False,
                x.detection.confidence_tier == ConfidenceTier.TIER_A.value,
                round(
                    x.detection.reference_coverage
                    if x.detection.reference_coverage is not None
                    else (x.detection.coverage or 0.0),
                    4,
                ),
                round(x.detection.identity or 0.0, 4),
                1 if (x.provenance and x.provenance.source_resource in ("resfinder", "card_rgi")) else 0,
            ),
        )
        c_ctx = best_coord_ev.context
        strand = c_ctx.strand
        if not strand:
            strands = [ev.context.strand for ev in core if ev.context and ev.context.strand in ("+", "-")]
            strand = strands[0] if strands else None

        orientation = "FORWARD" if strand == "+" else ("REVERSE" if strand == "-" else "NOT_ASSESSED")
        feat_id = c_ctx.feature_id or f"{c_ctx.contig or 'contig'}_{c_ctx.start}_{c_ctx.end}"

        return AMRGenomicContext(
            contig=c_ctx.contig,
            start=c_ctx.start,
            end=c_ctx.end,
            strand=strand,
            feature_id=feat_id,
            orientation=orientation,
            context_assessment_status="ASSESSED_NO_NEARBY_FEATURES",
        )

    def _enrich_genomic_neighborhoods(self, findings: List[ReconciledFinding], window_bp: int = 5000) -> None:
        """
        Evaluates spatial neighborhoods across all reconciled findings on the same contig,
        populating neighboring_features, distances, nearby_amr_determinants, and integron context markers.
        """
        positioned = [
            f for f in findings
            if f.genomic_locus and f.genomic_locus.contig and f.genomic_locus.start is not None and f.genomic_locus.end is not None
        ]
        if not positioned:
            return

        # Check if Class 1 integron 3'-CS markers (qacEdelta1 + sul1) co-occur on a contig
        contig_genes: Dict[str, Set[str]] = {}
        for f in positioned:
            c = f.genomic_locus.contig
            g_low = (f.canonical_determinant or f.primary_determinant or "").lower()
            contig_genes.setdefault(c, set()).add(g_low)

        for f in positioned:
            ctx = f.genomic_locus
            neighbors: List[str] = []
            distances: Dict[str, int] = {}
            nearby_amr: List[str] = []

            for other in positioned:
                if other.finding_id == f.finding_id:
                    continue
                o_ctx = other.genomic_locus
                if o_ctx.contig != ctx.contig:
                    continue
                dist = max(0, max(ctx.start, o_ctx.start) - min(ctx.end, o_ctx.end))
                if dist <= window_bp:
                    label = other.primary_determinant
                    neighbors.append(f"{label} ({o_ctx.start}..{o_ctx.end}, {o_ctx.strand or '+'})")
                    distances[label] = dist
                    if label not in nearby_amr:
                        nearby_amr.append(label)

            ctx.neighboring_features = neighbors[:6]
            ctx.distances = distances
            ctx.nearby_amr_determinants = nearby_amr[:6]

            # DEF-013: Require actual physical proximity (<= window_bp) between sul1 and qacEdelta1,
            # and distinguish a partial 3'-CS neighborhood from an integrase-bearing element (intI1).
            local_genes = {(f.canonical_determinant or f.primary_determinant or "").lower()} | {
                n.lower() for n in nearby_amr
            }
            has_local_3cs = (
                ("sul1" in local_genes or "suli" in local_genes)
                and ("qacedelta1" in local_genes or "qace" in local_genes)
            )
            has_integrase = any(g.startswith("inti") for g in local_genes)
            if has_local_3cs and has_integrase:
                ctx.integron_context_marker = (
                    "Class 1 integron integrase (intI1) and 3'-conserved segment (qacEdelta1-sul1) co-localized"
                )
                ctx.supported_mobile_element_context = True
                ctx.context_assessment_status = "ASSESSED_WITH_MGE_MARKERS"
            elif has_local_3cs:
                ctx.integron_context_marker = (
                    "Partial Class 1 integron 3'-conserved segment proximity (qacEdelta1-sul1 within 5 kb); "
                    "intI1 integrase not detected — does not establish a complete integron"
                )
                ctx.context_assessment_status = "ASSESSED_NEIGHBORHOOD_ONLY"
            elif nearby_amr:
                ctx.context_assessment_status = "ASSESSED_NEIGHBORHOOD_ONLY"
            else:
                ctx.context_assessment_status = "ASSESSED_NO_NEARBY_FEATURES"


amr_reconciliation_engine = AMRReconciliationEngine()
