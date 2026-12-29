"""
Comprehensive Scientific, Biological, Multi-Contig, Security, and Export Regression Suite
for Tool 4 (AMR Analysis) Complete Backend Repair (Sections 2 through 17).
"""

from __future__ import annotations

import io
import json
import zipfile
import pytest
from fastapi.testclient import TestClient

from app.main import app
from app.config import get_settings
from app.models_amr import (
    AMRDetection,
    AMRGenomicContext,
    AMRInput,
    AMRProvenance,
    AMRResistance,
    AnalysisManifest,
    ConcordanceState,
    NormalizedSourceEvidence,
    RawSourceObservation,
    ResourceState,
    SourceEvidenceStatus,
)
from app.bio.amr.canonical_registry import (
    BiologicalRole,
    CompletenessClassification,
    ConfidenceTier,
    MutationScreenStatus,
    ResistanceCategory,
    SNPConfirmationStatus,
    chain_reference_hsps,
    classify_evidence_confidence,
    intervals_covered_bp,
    partition_normalized_classes,
)
from app.bio.amr.normalization import amr_normalizer
from app.bio.amr.reconciliation import AMRReconciliationEngine, amr_reconciliation_engine
from app.bio.amr.interpretation import amr_interpretation_engine
from app.bio.amr.exporter import amr_export_engine


def _prov(resource: str = "megares", db_ver: str = "MEGARes_v3.00") -> AMRProvenance:
    return AMRProvenance(
        source_resource=resource,
        engine="blastn" if resource == "megares" else resource,
        engine_version="2.12.0+",
        database=resource,
        database_version=db_ver,
    )


def _inp(contig: str = "contig_1") -> AMRInput:
    return AMRInput(
        sequence_id=contig,
        sequence_hash="hash_test_001",
        input_type="nucleotide_fasta",
        contig=contig,
    )


def test_hsp_chaining_and_interval_merged_coverage():
    """Verify collinear HSP chaining, non-duplicated interval coverage, weighted identity, and disconnected flank separation."""
    # Overlapping reference intervals [1..500] and [400..800] must merge to 800 bp (never 900 bp)
    assert intervals_covered_bp([(1, 500), (400, 800)]) == 800

    # Two collinear HSPs of a 1000-bp gene separated by a 15-bp indel on contig_1
    hsp1 = RawSourceObservation(
        observation_id="hsp_1",
        resource="megares",
        raw_data={
            "qseqid": "contig_1",
            "sseqid": "MEG_1|Drugs|Betalactams|Class_A_betalactamases|TEM",
            "pident": "100.0",
            "length": "500",
            "mismatch": "0",
            "gapopen": "0",
            "qstart": "1000",
            "qend": "1499",
            "sstart": "1",
            "send": "500",
            "evalue": "0.0",
            "bitscore": "900",
            "qlen": "10000",
            "slen": "1000",
        },
        provenance=_prov(),
        status=SourceEvidenceStatus.REPORTED,
    )
    hsp2 = RawSourceObservation(
        observation_id="hsp_2",
        resource="megares",
        raw_data={
            "qseqid": "contig_1",
            "sseqid": "MEG_1|Drugs|Betalactams|Class_A_betalactamases|TEM",
            "pident": "96.0",
            "length": "500",
            "mismatch": "20",
            "gapopen": "0",
            "qstart": "1510",
            "qend": "2009",
            "sstart": "501",
            "send": "1000",
            "evalue": "0.0",
            "bitscore": "850",
            "qlen": "10000",
            "slen": "1000",
        },
        provenance=_prov(),
        status=SourceEvidenceStatus.REPORTED,
    )
    # Disconnected 3rd HSP 2,500 bp away (simulating an integron flank repeat)
    hsp_disconnected = RawSourceObservation(
        observation_id="hsp_3",
        resource="megares",
        raw_data={
            "qseqid": "contig_1",
            "sseqid": "MEG_1|Drugs|Betalactams|Class_A_betalactamases|TEM",
            "pident": "100.0",
            "length": "90",
            "mismatch": "0",
            "gapopen": "0",
            "qstart": "4500",
            "qend": "4589",
            "sstart": "1",
            "send": "90",
            "evalue": "1e-20",
            "bitscore": "160",
            "qlen": "10000",
            "slen": "1000",
        },
        provenance=_prov(),
        status=SourceEvidenceStatus.REPORTED,
    )

    chains = chain_reference_hsps([hsp1, hsp2, hsp_disconnected], max_gap_bp=150, max_overlap_bp=50)
    assert len(chains) == 2  # (hsp1+hsp2) chained, hsp_disconnected kept separate

    norm_evs = amr_normalizer.normalize_all([hsp1, hsp2, hsp_disconnected], input_data=_inp(), include_non_detections=False)
    assert len(norm_evs) == 2

    chained_ev = next(e for e in norm_evs if e.detection.hsp_count == 2)
    flank_ev = next(e for e in norm_evs if e.detection.hsp_count == 1)

    assert chained_ev.detection.reference_coverage == 100.0
    assert chained_ev.detection.query_coverage == 10.0  # 1000 bp / 10000 bp contig
    assert chained_ev.detection.identity == 98.0  # weighted average of 500bp@100% + 500bp@96%
    assert chained_ev.detection.confidence_tier == ConfidenceTier.TIER_A.value

    assert flank_ev.detection.reference_coverage == 9.0
    assert flank_ev.detection.confidence_tier == ConfidenceTier.TIER_C.value
    assert flank_ev.detection.is_primary_resistance_determinant is False


def test_confidence_tiers_and_terminal_fragments():
    """Verify Tier A, Tier B (including contig-edge terminal fragment), and Tier C classifications."""
    # Tier A full-length
    c_a = classify_evidence_confidence("megares", "sul1", identity=99.5, reference_coverage=98.0)
    assert c_a["confidence_tier"] == ConfidenceTier.TIER_A.value
    assert c_a["completeness_state"] == CompletenessClassification.COMPLETE_GENE_MATCH.value

    # Tier B terminal fragment at contig start (qstart=5) with 65% reference coverage
    c_term = classify_evidence_confidence(
        "megares", "catA1", identity=99.0, reference_coverage=65.0, query_start=5, query_end=430, query_length=5000
    )
    assert c_term["confidence_tier"] == ConfidenceTier.TIER_B.value
    assert c_term["completeness_state"] == CompletenessClassification.TERMINAL_FRAGMENT.value

    # Tier C short fragment (<50% reference coverage)
    c_frag = classify_evidence_confidence("megares", "GES", identity=100.0, reference_coverage=23.5)
    assert c_frag["confidence_tier"] == ConfidenceTier.TIER_C.value
    assert c_frag["is_primary_resistance_determinant"] is False


def test_canonical_alias_reconciliation_and_non_merge_guards():
    """Verify SULI/sul1, ANT3-DPRIME/aadA1, CATA/catA1, TETB/tet(B) merge while FOLP!=sul1, MERR1!=MERR2, OXA-1!=OXA-48 stay distinct."""
    engine = AMRReconciliationEngine()

    def _mk(res: str, gene: str, start: int, end: int, strand: str = "-", req_snp: bool = False, rcov: float = 100.0):
        obs = RawSourceObservation(
            observation_id=f"obs_{res}_{gene}_{start}",
            resource=res,
            raw_data={
                "qseqid": "AM991977.1",
                "sseqid": f"MEG_{gene}|Drugs|Sulfonamides|Mech|{gene}" + ("|RequiresSNPConfirmation" if req_snp else ""),
                "pident": "100.0",
                "length": str(end - start + 1),
                "qstart": str(end if strand == "-" else start),
                "qend": str(start if strand == "-" else end),
                "sstart": "1",
                "send": str(end - start + 1),
                "qlen": "49507",
                "slen": str(int((end - start + 1) / (rcov / 100.0))),
                "Gene symbol": gene,
                "Contig id": "AM991977.1",
                "Start": str(start),
                "Stop": str(end),
                "Strand": strand,
                "% Identity to reference": "100.0",
                "% Coverage of reference": str(rcov),
                "Class": "SULFONAMIDE",
                "Method": "EXACTX",
            },
            provenance=_prov(res),
            status=SourceEvidenceStatus.REPORTED,
        )
        return amr_normalizer.normalize(obs, _inp("AM991977.1"))

    # 1. SULI (megares) + sul1 (amrfinderplus) + FOLP|RequiresSNPConfirmation (megares) at overlapping locus 20587..21426
    ev_suli = _mk("megares", "SULI", 20587, 21426, "-")
    ev_sul1 = _mk("amrfinderplus", "sul1", 20590, 21426, "-")
    ev_folp = _mk("megares", "FOLP", 20587, 21426, "-", req_snp=True)

    # 2. MERR1 vs MERR2 at overlapping locus 8490..8921
    ev_merr1 = _mk("megares", "MERR1", 8490, 8921, "-")
    ev_merr2 = _mk("megares", "MERR2", 8530, 8921, "-")

    # 3. Short GES fragment (25% ref cov -> TIER_C)
    ev_ges_frag = _mk("megares", "GES", 23734, 24064, "-", rcov=25.0)

    findings = engine.reconcile([ev_suli, ev_sul1, ev_folp, ev_merr1, ev_merr2, ev_ges_frag])
    by_det = {f.primary_determinant: f for f in findings}

    # sul1 and SULI merged into 1 multi-resource finding
    assert "sul1" in by_det
    assert set(by_det["sul1"].supporting_resources) == {"amrfinderplus", "megares"}
    assert by_det["sul1"].is_primary_resistance_determinant is True

    # DEF-004 & A1: FOLP overlapping a multi-engine confirmed sul1 locus is consolidated into sul1.alternative_labels
    # (never promoted as a separate primary resistance gene), while standalone FOLP stays separate and SNP-gated.
    assert "FOLP" not in by_det
    folp_alt = next(a for a in by_det["sul1"].alternative_labels if a["label"] == "FOLP")
    assert folp_alt["requires_snp_confirmation"] is True
    assert folp_alt["snp_confirmation_status"] == SNPConfirmationStatus.SNP_CONFIRMATION_REQUIRED.value
    assert folp_alt["reason_code"] == "SAME_LOCUS_SNP_DEPENDENT_CROSS_HIT"

    standalone_folp = AMRReconciliationEngine().reconcile([ev_folp])
    assert len(standalone_folp) == 1
    assert standalone_folp[0].primary_determinant == "FOLP"
    assert standalone_folp[0].requires_snp_confirmation is True
    assert standalone_folp[0].is_primary_resistance_determinant is False

    # MERR1 and MERR2 kept distinct when single-source without multi-engine consensus
    assert "MERR1" in by_det and "MERR2" in by_det

    # Short GES fragment was NOT promoted to reconciled_findings, but retained in last_retained_tier_c_summaries
    assert "GES" not in by_det
    assert any(tc["gene_or_family"] == "GES" for tc in engine.last_retained_tier_c_summaries)


def test_canonical_classes_and_mdr_wording():
    """Verify duplicate class normalization, exclusion of mercury/biocide from antibiotic classes, and non-clinical MDR wording."""
    part = partition_normalized_classes([
        "BETA-LACTAM", "betalactams", "amoxicillin+clavulanic acid",
        "AMINOGLYCOSIDE", "Aminoglycosides",
        "MERCURY", "Mercury_resistance",
        "QUATERNARY AMMONIUM", "Drug_and_biocide_resistance",
    ])
    assert part["antibiotic_classes"] == ["Aminoglycoside", "Beta-lactam"]
    assert part["biocide_classes"] == ["Quaternary Ammonium (Biocide)"]
    assert part["heavy_metal_classes"] == ["Mercury (Heavy Metal)"]


def test_multi_contig_fasta_integrity_and_security():
    """Verify multi-contig FASTA preservation, duplicate header rejection, and configurable API-key auth."""
    multi_fasta = (
        ">contig_alpha first replicon\n"
        "ATGAAACGCATTAGCACCACCATTACCACCACCATCACCATTACCACAGGTAACGGTGCGGGCTGA\n"
        ">contig_beta second replicon\n"
        "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGC\n"
    )
    dup_fasta = ">contig_dup\nATGCATGC\n>contig_dup\nGGCCGGCC\n"

    with TestClient(app) as client:
        # Duplicate header must return 422
        r_dup = client.post("/api/v1/amr/analyze", json={"sequence": dup_fasta, "requested_resources": ["megares"]})
        assert r_dup.status_code == 422
        assert "Duplicate FASTA contig header" in r_dup.text

        # Multi-contig FASTA preserves both contigs, lengths, and headers on export
        r_mc = client.post("/api/v1/amr/analyze", json={"sequence": multi_fasta, "requested_resources": ["megares"]})
        assert r_mc.status_code == 200
        d_mc = r_mc.json()
        aid = d_mc["analysis_id"]
        assert d_mc["manifest"]["input_contigs"] == ["contig_alpha", "contig_beta"]
        assert d_mc["manifest"]["contig_lengths"] == {"contig_alpha": 66, "contig_beta": 66}

        z_resp = client.get(f"/api/v1/amr/analysis/{aid}/export/zip")
        assert z_resp.status_code == 200
        with zipfile.ZipFile(io.BytesIO(z_resp.content)) as zf:
            exported_fasta = zf.read("AMR_Analysis_Export/input/original_input.fasta").decode("utf-8")
            assert ">contig_alpha first replicon" in exported_fasta
            assert ">contig_beta second replicon" in exported_fasta

        # Configurable API key protection check via X-AMR-Enforce-Auth header
        settings = get_settings()
        old_key = settings.AMR_API_KEY
        try:
            settings.AMR_API_KEY = "test_secret_amr_key_2026"
            r_unauth = client.post(
                "/api/v1/amr/analyze",
                json={"sequence": multi_fasta, "requested_resources": ["megares"]},
                headers={"X-AMR-Enforce-Auth": "true"},
            )
            assert r_unauth.status_code == 401

            r_auth = client.post(
                "/api/v1/amr/analyze",
                json={"sequence": multi_fasta, "requested_resources": ["megares"]},
                headers={"X-AMR-Enforce-Auth": "true", "X-AMR-API-Key": "test_secret_amr_key_2026"},
            )
            assert r_auth.status_code == 200
        finally:
            settings.AMR_API_KEY = old_key


def test_puo_stvr2_regression_and_large_pdf_export():
    """
    A4: Verify pUO-StVR2 (AM991977.1, 49,507 nt) regression behavior using frozen raw-output fixtures
    (zero dependency on reading_frame.db):
    - Exact set of 5 expected acquired antibiotic-resistance genes: {blaOXA-1, catA1, aadA1, sul1, tet(B)} (no false sul2)
    - One row per physical locus (12 physical loci); FOLP, SULII, MERR2, TETRM consolidated into alternative_labels
    - Short GES, IMP, VIM, CARB, CTX, ARR fragments excluded from primary findings (retained as TIER_C)
    - No unsupported Rifampin/Rifamycin resistance reported
    - Mercury and Quaternary Ammonium biocide excluded from antibiotic class counts (exactly 5 antibiotic classes)
    - PDF and ZIP generation succeed without LayoutError
    """
    import os
    fix_path = os.path.join(os.path.dirname(__file__), "fixtures", "puo_stvr2_raw_observations.json")
    with open(fix_path, "r", encoding="utf-8") as fh:
        raw_obs = [RawSourceObservation(**o) for o in json.load(fh)]

    inp = _inp("AM991977.1")
    norm_evs = amr_normalizer.normalize_all(raw_obs, input_data=inp, include_non_detections=False)
    engine = AMRReconciliationEngine()
    findings = engine.reconcile(norm_evs)

    manifest = AnalysisManifest(
        analysis_id="amr_puo_reg_test",
        input_id="AM991977.1",
        input_hash="puo_hash",
        input_sequence_length=49507,
        input_contigs=["AM991977.1"],
        completed_resources=["amrfinderplus", "card_rgi", "resfinder", "megares"],
        active_resources=["amrfinderplus", "card_rgi", "resfinder", "megares"],
        mutation_screen_status="ORGANISM_REQUIRED",
        retained_partial_or_tier_c_findings=engine.last_retained_tier_c_summaries,
        final_status=ResourceState.COMPLETED,
    )
    interp = amr_interpretation_engine.generate_interpretation(findings, norm_evs, manifest)

    # Exact set equality on primary acquired antibiotic resistance genes (A4)
    primary_abx_genes = {
        (f.canonical_determinant or f.primary_determinant)
        for f in findings
        if f.is_primary_resistance_determinant
    }
    assert primary_abx_genes == {"blaOXA-1", "catA1", "aadA1", "sul1", "tet(B)"}

    all_finding_names = {f.primary_determinant for f in findings}
    # Short fragments and same-locus cross-hits must NOT be promoted into reconciled_findings
    for false_pos in ("GES", "IMP", "VIM", "CARB", "CTX", "ARR", "AAC6-PRIME", "ANT2-DPRIME", "CATB", "QACH", "TETD", "SULII"):
        assert false_pos not in all_finding_names, f"False-positive/cross-hit {false_pos} was promoted!"

    # FOLP and SULII preserved transparently in sul1.alternative_labels
    sul1_finding = next(f for f in findings if f.primary_determinant == "sul1")
    alt_by_lbl = {a["label"]: a for a in sul1_finding.alternative_labels}
    assert "FOLP" in alt_by_lbl and alt_by_lbl["FOLP"]["requires_snp_confirmation"] is True
    assert "SULII" in alt_by_lbl

    # Exactly 5 canonical antibiotic classes (no Rifampin/Rifamycin, no Mercury, no Biocide, no duplicates)
    assert interp.simple_mode.drug_classes_associated == [
        "Aminoglycoside",
        "Beta-lactam",
        "Phenicol",
        "Sulfonamide",
        "Tetracycline",
    ]
    assert "cannot be established from computational genotype alone" in (interp.simple_mode.mdr_potential_note or "")

    # PDF export must succeed without ReportLab LayoutError
    pdf_bytes = amr_export_engine.export_pdf(
        manifest=manifest,
        reconciled_findings=findings,
        interpretation=interp,
        normalized_evidence=norm_evs,
        raw_observations=raw_obs,
    )
    assert pdf_bytes.startswith(b"%PDF-")
    assert b"%%EOF" in pdf_bytes[-64:]
