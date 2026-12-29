"""
Automated tests for AMR Complete Analysis ZIP Export:
- Complete successful analysis export (DB-backed GET /export/zip & ?format=zip)
- Partial analysis export with unavailable AMRFinderPlus & failed resource with error message
- Empty mutations / genomic context explicit statuses
- Preservation of raw observations & raw_outputs/ files
- Manifest correctness & ZIP integrity
- Nonexistent analysis ID (HTTP 404)
- Export never reruns or modifies the original analysis
"""

from __future__ import annotations

import io
import json
import uuid
import zipfile
from datetime import datetime, timezone
from unittest.mock import patch

import pytest
from fastapi.testclient import TestClient

from app.database import AsyncSessionLocal, init_db
from app.main import app
from app.models import AMRAnalysis, Sequence
from app.models_amr import (
    AMRDetection,
    AMRInput,
    AMRProvenance,
    AMRResistance,
    AnalysisManifest,
    ConcordanceState,
    MutationState,
    NormalizedSourceEvidence,
    RawSourceObservation,
    ReconciledFinding,
    ResourceState,
    SourceEvidenceStatus,
)


async def _seed_amr_record(
    analysis_id: str,
    final_status: ResourceState,
    completed: list[str],
    unavailable: list[str],
    failed: list[str],
    raw_observations: list[RawSourceObservation],
    normalized_evidence: list[NormalizedSourceEvidence],
    reconciled_findings: list[ReconciledFinding],
    raw_fasta: str | None = None,
) -> str:
    await init_db()
    async with AsyncSessionLocal() as session:
        seq_id = None
        if raw_fasta:
            seq = Sequence(
                clean_sequence="ATGGAGGAGAAGCTGAAGAAGA",
                sequence_hash="deadbeef" * 8,
                sequence_type="dna",
                length=22,
                fasta_id="test_seq_1",
            )
            session.add(seq)
            await session.flush()
            seq_id = seq.id

        manifest = AnalysisManifest(
            analysis_id=analysis_id,
            input_id="test_seq_1",
            input_hash="deadbeef" * 8,
            selected_resources=completed + unavailable + failed,
            applicable_resources=completed + unavailable + failed,
            completed_resources=completed,
            unavailable_resources=unavailable,
            failed_resources=failed,
            engine_versions={r: "1.0.0" for r in completed},
            resource_versions={r: "db_2026" for r in completed},
            parameters={"identity_min": 90.0},
            final_status=final_status,
            raw_observation_count=len(raw_observations),
            normalized_evidence_count=len(normalized_evidence),
            reconciled_finding_count=len(reconciled_findings),
        )
        rec = AMRAnalysis(
            sequence_id=seq_id,
            sequence_hash="deadbeef" * 8,
            analysis_id=analysis_id,
            final_status=final_status.value,
            manifest=manifest.model_dump(mode="json"),
            raw_observations=[o.model_dump(mode="json") for o in raw_observations],
            normalized_evidence=[e.model_dump(mode="json") for e in normalized_evidence],
            reconciled_findings=[f.model_dump(mode="json") for f in reconciled_findings],
            completed_at=datetime.now(timezone.utc),
        )
        session.add(rec)
        await session.commit()
    return analysis_id


@pytest.mark.asyncio
async def test_complete_amr_zip_export_and_no_rerun():
    aid = f"amr_zip_complete_{uuid.uuid4().hex[:8]}"
    prov = AMRProvenance(source_resource="megares", engine="blastn", engine_version="2.12.0+", database_version="MEGARes_v3.0.0")
    raw_obs = [
        RawSourceObservation(
            observation_id="obs_1",
            resource="megares",
            raw_data={"gene": "blaTEM-1", "identity": 100.0},
            raw_payload="contig_1\tblaTEM-1\t100.0\n",
            provenance=prov,
            status=SourceEvidenceStatus.REPORTED,
        )
    ]
    norm_ev = [
        NormalizedSourceEvidence(
            evidence_id="ev_1",
            raw_observation_id="obs_1",
            input=AMRInput(sequence_id="test_seq_1", sequence_hash="deadbeef" * 8, input_type="nucleotide_fasta"),
            detection=AMRDetection(gene_name="blaTEM-1", identity=100.0, coverage=100.0),
            resistance=AMRResistance(antimicrobial_class=["Beta-lactam"], mechanism="Antibiotic inactivation"),
            provenance=prov,
            status=SourceEvidenceStatus.REPORTED,
        )
    ]
    findings = [
        ReconciledFinding(
            finding_id="f_1",
            primary_determinant="blaTEM-1",
            gene_family="blaTEM",
            concordance=ConcordanceState.HIGH_CONCORDANCE,
            supporting_resources=["megares"],
            reconciled_resistance=AMRResistance(antimicrobial_class=["Beta-lactam"], mechanism="Antibiotic inactivation"),
            mutation_state=MutationState.NOT_SCREENED,
            normalized_evidence_ids=["ev_1"],
        )
    ]

    await _seed_amr_record(
        analysis_id=aid,
        final_status=ResourceState.COMPLETED,
        completed=["megares"],
        unavailable=[],
        failed=[],
        raw_observations=raw_obs,
        normalized_evidence=norm_ev,
        reconciled_findings=findings,
        raw_fasta=">test_seq_1\nATGGAGGAGAAGCTGAAGAAGA\n",
    )

    with patch("app.routers.amr.amr_orchestrator.analyze", side_effect=AssertionError("Must not rerun analysis")):
        with TestClient(app) as client:
            r = client.get(f"/api/v1/amr/analysis/{aid}/export/zip")
            assert r.status_code == 200
            assert r.headers["content-type"] == "application/zip"
            assert f"{aid}_amr_export.zip" in r.headers["content-disposition"]

            # Also verify ?format=zip
            r2 = client.get(f"/api/v1/amr/analysis/{aid}/export?format=zip")
            assert r2.status_code == 200

    with zipfile.ZipFile(io.BytesIO(r.content), "r") as zf:
        assert zf.testzip() is None
        names = set(zf.namelist())
        expected = {
            "AMR_Analysis_Export/README.txt",
            "AMR_Analysis_Export/manifest.json",
            "AMR_Analysis_Export/complete_analysis.json",
            "AMR_Analysis_Export/input/sequence_metadata.json",
            "AMR_Analysis_Export/input/original_input.fasta",
            "AMR_Analysis_Export/reports/complete_report.pdf",
            "AMR_Analysis_Export/sections/overview.json",
            "AMR_Analysis_Export/sections/resource_status.json",
            "AMR_Analysis_Export/sections/findings.json",
            "AMR_Analysis_Export/sections/cross_resource_evidence.json",
            "AMR_Analysis_Export/sections/mutations.json",
            "AMR_Analysis_Export/sections/discrepancy_matrix.json",
            "AMR_Analysis_Export/sections/genomic_context.json",
            "AMR_Analysis_Export/sections/structural_mapping.json",
            "AMR_Analysis_Export/sections/raw_evidence.json",
            "AMR_Analysis_Export/sections/provenance.json",
            "AMR_Analysis_Export/raw_outputs/megares_raw.json",
            "AMR_Analysis_Export/raw_outputs/megares_payload.txt",
            "AMR_Analysis_Export/tables/findings.csv",
            "AMR_Analysis_Export/tables/findings.tsv",
            "AMR_Analysis_Export/tables/mutations.csv",
            "AMR_Analysis_Export/tables/resource_summary.csv",
        }
        assert expected.issubset(names)

        manifest_json = json.loads(zf.read("AMR_Analysis_Export/manifest.json"))
        assert manifest_json["analysis_id"] == aid
        assert manifest_json["overall_status"] == "COMPLETED"
        assert manifest_json["completed_resources"] == ["megares"]
        assert manifest_json["input_sequence_length"] == 22

        mut_sec = json.loads(zf.read("AMR_Analysis_Export/sections/mutations.json"))
        assert mut_sec["status"] == "not_run"
        ctx_sec = json.loads(zf.read("AMR_Analysis_Export/sections/genomic_context.json"))
        assert ctx_sec["status"] == "no_findings_detected"
        raw_sec = json.loads(zf.read("AMR_Analysis_Export/sections/raw_evidence.json"))
        assert raw_sec["count"] == 1


@pytest.mark.asyncio
async def test_partial_amr_zip_export_with_unavailable_and_failed_resources():
    aid = f"amr_zip_partial_{uuid.uuid4().hex[:8]}"
    prov_rgi = AMRProvenance(source_resource="card_rgi", engine="rgi", engine_version="6.0.8", database_version="4.0.2")
    prov_amrf = AMRProvenance(source_resource="amrfinderplus", engine="amrfinder", engine_version="UNAVAILABLE", database_version="UNAVAILABLE")
    prov_mega = AMRProvenance(source_resource="megares", engine="blastn", engine_version="2.12.0+", database_version="MEGARes_v3.0.0")

    raw_obs = [
        RawSourceObservation(
            observation_id="obs_ok",
            resource="megares",
            raw_data={"gene": "tet(C)"},
            provenance=prov_mega,
            status=SourceEvidenceStatus.REPORTED,
        ),
        RawSourceObservation(
            observation_id="obs_unavail",
            resource="amrfinderplus",
            raw_data={"reason": "amrfinder binary not found"},
            provenance=prov_amrf,
            status=SourceEvidenceStatus.UNAVAILABLE,
        ),
        RawSourceObservation(
            observation_id="obs_fail",
            resource="card_rgi",
            raw_data={"error": "RGI subprocess timed out after 30s"},
            provenance=prov_rgi,
            status=SourceEvidenceStatus.FAILED,
        ),
    ]

    await _seed_amr_record(
        analysis_id=aid,
        final_status=ResourceState.PARTIAL,
        completed=["megares"],
        unavailable=["amrfinderplus"],
        failed=["card_rgi"],
        raw_observations=raw_obs,
        normalized_evidence=[],
        reconciled_findings=[],
    )

    with TestClient(app) as client:
        r = client.get(f"/api/v1/amr/analysis/{aid}/export/zip")
        assert r.status_code == 200

    with zipfile.ZipFile(io.BytesIO(r.content), "r") as zf:
        assert zf.testzip() is None
        res_status = json.loads(zf.read("AMR_Analysis_Export/sections/resource_status.json"))
        assert res_status["overall_status"] == "PARTIAL"
        assert res_status["completed_resources"] == ["megares"]
        assert res_status["unavailable_resources"] == ["amrfinderplus"]
        assert res_status["failed_resources"] == ["card_rgi"]

        by_name = {row["resource"]: row for row in res_status["resources"]}
        assert by_name["amrfinderplus"]["status"] == "unavailable"
        assert "amrfinder binary not found" in by_name["amrfinderplus"]["errors_or_reasons"][0]
        assert by_name["card_rgi"]["status"] == "failed"
        assert "timed out" in by_name["card_rgi"]["errors_or_reasons"][0]


def test_amr_zip_export_nonexistent_returns_404():
    with TestClient(app) as client:
        r = client.get("/api/v1/amr/analysis/nonexistent_id_999/export/zip")
        assert r.status_code == 404
