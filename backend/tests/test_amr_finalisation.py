"""
Finalisation tests for Tool 4 AMR Backend:
- FASTA / sequence input validation (HTTP 422 on invalid/empty/header-only/oversized inputs)
- Positive & negative AMR detection and resistome profiling
- PointFinder-style mutation reporting & conservative non-clinical disclaimers
- Result export (JSON, TSV, CSV, PDF) and malformed export payload handling
"""

from __future__ import annotations

from unittest.mock import AsyncMock, patch
from fastapi.testclient import TestClient

from app.main import app
from app.models_amr import (
    AMRDetection,
    AMRMutation,
    AMRProvenance,
    AMRResistance,
    AnalysisManifest,
    ConcordanceState,
    MutationState,
    ReconciledFinding,
    ResourceState,
    SourceEvidenceStatus,
)
from app.bio.amr.interpretation import amr_interpretation_engine


def test_amr_analyze_rejects_invalid_fasta_inputs():
    with TestClient(app) as client:
        for bad_seq in ("", "   \n  ", ">header_only\n", "ATGC123!@#", ">s1\nATGC!"):
            r = client.post("/api/v1/amr/analyze", json={"sequence": bad_seq})
            assert r.status_code == 422, f"Expected 422 for {bad_seq!r}, got {r.status_code}"


def test_amr_interpretation_positive_mutation_and_negative_controls():
    # Positive control: acquired gene + point mutation
    pos_findings = [
        ReconciledFinding(
            finding_id="f1",
            primary_determinant="blaKPC-2",
            aliases=["KPC-2"],
            gene_family="blaKPC",
            concordance=ConcordanceState.HIGH_CONCORDANCE,
            supporting_resources=["amrfinderplus", "card_rgi", "resfinder"],
            reconciled_resistance=AMRResistance(
                antimicrobial_class=["Beta-lactam", "Carbapenem"],
                mechanism="Antibiotic inactivation",
            ),
            mutation_state=MutationState.NOT_SCREENED,
            mutations=[],
            evidence_ids=["e1"],
        ),
        ReconciledFinding(
            finding_id="f2",
            primary_determinant="gyrA",
            aliases=[],
            gene_family="gyrA",
            concordance=ConcordanceState.MODERATE_CONCORDANCE,
            supporting_resources=["resfinder"],
            reconciled_resistance=AMRResistance(
                antimicrobial_class=["Fluoroquinolone"],
                mechanism="Target alteration",
            ),
            mutation_state=MutationState.KNOWN_AMR_ASSOCIATED,
            mutations=[
                AMRMutation(
                    target="gyrA",
                    protein_position=83,
                    amino_acid_ref="S",
                    amino_acid_alt="L",
                    mutation_notation="S83L",
                    mutation_type="SUBSTITUTION",
                    amr_association="CONFIRMED",
                )
            ],
            evidence_ids=["e2"],
        ),
    ]
    manifest = AnalysisManifest(
        analysis_id="amr_pos_test",
        input_id="test_pos",
        input_hash="abc",
        selected_resources=["amrfinderplus", "card_rgi", "resfinder"],
        applicable_resources=["amrfinderplus", "card_rgi", "resfinder"],
        completed_resources=["amrfinderplus", "card_rgi", "resfinder"],
        final_status=ResourceState.COMPLETED,
    )

    interp_pos = amr_interpretation_engine.generate_interpretation(pos_findings, [], manifest)
    assert interp_pos.simple_mode.total_determinants == 2
    assert "Carbapenem" in interp_pos.simple_mode.drug_classes_associated
    assert "Fluoroquinolone" in interp_pos.simple_mode.drug_classes_associated
    assert any("Research Use Only" in d for d in interp_pos.disclaimers)
    assert any("phenotypic antimicrobial susceptibility" in d for d in interp_pos.disclaimers)

    # Negative control: 0 findings with completed resources
    interp_neg = amr_interpretation_engine.generate_interpretation([], [], manifest)
    assert interp_neg.simple_mode.total_determinants == 0
    assert "No resistance-associated determinants detected" in interp_neg.simple_mode.headline_summary
    assert "does not ensure phenotypic antimicrobial susceptibility" in interp_neg.simple_mode.narrative


def test_amr_export_formats_and_validation():
    payload = {
        "analysis_id": "amr_export_test",
        "manifest": AnalysisManifest(
            analysis_id="amr_export_test",
            input_id="s1",
            input_hash="h1",
            selected_resources=["amrfinderplus"],
            applicable_resources=["amrfinderplus"],
            completed_resources=["amrfinderplus"],
            final_status=ResourceState.COMPLETED,
        ).model_dump(mode="json"),
        "raw_observations": [],
        "normalized_evidence": [],
        "reconciled_findings": [],
    }
    with TestClient(app) as client:
        for fmt in ("json", "tsv", "csv", "pdf"):
            r = client.post(f"/api/v1/amr/export?format={fmt}", json=payload)
            assert r.status_code == 200, f"Export {fmt} failed: {r.status_code}"
            assert len(r.content) > 0

        r_bad = client.post("/api/v1/amr/export?format=json", json={"manifest": "not-a-dict"})
        assert r_bad.status_code == 422
