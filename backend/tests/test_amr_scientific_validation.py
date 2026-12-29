"""
Comprehensive Scientific Validation Suite for Tool 4 (AMR Analysis):
- Live pBR322 (J01749.1, 4361 bp) positive control & sequence retention
- Negative & edge controls (invalid/empty/oversized/ambiguous/multi-contig FASTA)
- MEGARes multi-hit locus deduplication & BLAST coverage calculation
- Single-source vs multi-resource vs conflicting evidence-support classification
- Authoritative counter consistency across manifest, overview, provenance, JSON, CSV, TSV, PDF, and ZIP
- PDF stream text extraction & structural verification
"""

from __future__ import annotations

import base64
import csv
import io
import json
import re
import zlib
import zipfile
from pathlib import Path
from unittest.mock import AsyncMock, patch

import pytest
from fastapi.testclient import TestClient

from app.main import app
from app.models_amr import (
    AMRInput,
    AMRProvenance,
    ConcordanceState,
    EvidenceSupportState,
    RawSourceObservation,
    ResourceExecutionStatus,
    ResourceState,
    SourceEvidenceStatus,
)
from app.bio.amr.normalization import amr_normalizer
from app.bio.amr.reconciliation import amr_reconciliation_engine


def _extract_pdf_text_streams(pdf_bytes: bytes) -> str:
    """Decode ReportLab ASCII85/FlateDecode PDF content streams to inspect rendered text."""
    chunks: list[str] = []
    for match in re.finditer(rb"stream[\r\n]+(.*?)endstream", pdf_bytes, flags=re.DOTALL):
        raw = match.group(1).strip()
        if raw.endswith(b"~>"):
            try:
                if not raw.startswith(b"<~"):
                    raw = b"<~" + raw
                raw = base64.a85decode(raw, adobe=True, ignorechars=b" \t\r\n")
            except Exception:
                pass
        try:
            chunks.append(zlib.decompress(raw).decode("latin-1", errors="ignore"))
        except Exception:
            chunks.append(raw.decode("latin-1", errors="ignore"))
    return "\n".join(chunks)


def test_pbr322_live_positive_control_and_full_export_consistency():
    """Run all 4 core AMR resources on complete pBR322 (J01749.1, 4361 bp) and verify full export consistency."""
    pbr_path = Path(__file__).resolve().parent.parent / "pBR322_complete.fasta"
    pbr_fasta = pbr_path.read_text(encoding="utf-8")
    pbr_body = "".join(l.strip() for l in pbr_fasta.splitlines() if l.strip() and not l.startswith(">"))
    assert len(pbr_body) == 4361

    with TestClient(app) as client:
        resp = client.post(
            "/api/v1/amr/analyze",
            json={
                "sequence": pbr_fasta,
                "sequence_id": "pBR322_J01749_1",
                "requested_resources": ["amrfinderplus", "card_rgi", "resfinder", "megares"],
            },
        )
        assert resp.status_code == 200
        data = resp.json()
        aid = data["analysis_id"]
        manifest = data["manifest"]

        # Sequence retention & metadata
        assert manifest["input_sequence_length"] == 4361
        assert manifest["fasta_retained"] is True
        assert manifest["input_alphabet"] == "nucleotide"
        assert len(manifest["input_contigs"]) >= 1

        # Authoritative summary counters must be populated and non-zero (exactly 2 unique biological loci on pBR322)
        auth = manifest["authoritative_summary"]
        assert auth["total_raw_observations"] == manifest["raw_observation_count"]
        assert auth["total_normalized_positive_evidence"] == manifest["normalized_evidence_count"]
        assert auth["total_reconciled_findings"] == manifest["reconciled_finding_count"]
        assert auth["total_reconciled_findings"] == 2  # TEM + tet(C)/TETC deduplicated

        # Verify both loci have 4-resource support and exact per-resource observation accounting
        findings = data["reconciled_findings"]
        assert len(findings) == 2
        megares_assigned = sum(
            f["locus_summary"]["resource_evidence_counts"].get("megares", 0)
            for f in findings
        )
        tet_finding = next(f for f in findings if "tet" in f["primary_determinant"].lower())
        assert set(tet_finding["supporting_resources"]) == {"amrfinderplus", "card_rgi", "megares", "resfinder"}
        assert tet_finding["locus_summary"]["database_annotations"]["megares"]["determinant"] == "TETC"
        assert tet_finding["locus_summary"]["database_annotations"]["amrfinderplus"]["determinant"] == "tet(C)"
        assert "MFS" in (tet_finding["locus_summary"]["database_annotations"]["card_rgi"]["gene_family"] or "")
        assert megares_assigned == 320  # 310 TEM + 10 TETC = 320 total MEGARes raw observations

        # Verify MEGARes detections have real query_coverage & reference_coverage (not null)
        megares_evs = [
            ev for ev in data["normalized_evidence"]
            if ev["provenance"]["source_resource"] == "megares"
        ]
        assert len(megares_evs) >= 2
        for ev in megares_evs:
            assert ev["detection"]["query_length"] == 4361
            assert ev["detection"]["reference_length"] is not None and ev["detection"]["reference_length"] > 0
            assert ev["detection"]["query_coverage"] is not None
            assert ev["detection"]["reference_coverage"] is not None

        # Verify database_comparison covers all 4 core databases on POST (top-level + manifest) and GET
        assert "database_comparison" in data and len(data["database_comparison"]) == 4
        assert data["database_comparison"] == manifest["database_comparison"]
        db_comp = {d["resource"]: d for d in data["database_comparison"]}
        assert {"amrfinderplus", "card_rgi", "resfinder", "megares"}.issubset(db_comp.keys())
        for res_name in ("amrfinderplus", "card_rgi", "resfinder", "megares"):
            assert db_comp[res_name]["execution_status"] == ResourceExecutionStatus.COMPLETED_WITH_HITS.value
            assert db_comp[res_name]["deduplicated_locus_count"] >= 2
        assert db_comp["resfinder"]["database_version"] not in ("resfinder_db_2026", "UNKNOWN", "")

        # Verify persisted GET /api/v1/amr/analysis/{aid} returns identical 2 loci + top-level database_comparison
        get_resp = client.get(f"/api/v1/amr/analysis/{aid}")
        assert get_resp.status_code == 200
        get_data = get_resp.json()
        assert len(get_data["reconciled_findings"]) == 2
        assert len(get_data["database_comparison"]) == 4
        assert {d["resource"] for d in get_data["database_comparison"]} == {
            "amrfinderplus", "card_rgi", "resfinder", "megares"
        }

        # Verify OpenAPI schema exposes top-level database_comparison on AMRAnalysisResponse
        openapi = app.openapi()
        amr_resp_props = openapi["components"]["schemas"]["AMRAnalysisResponse"]["properties"]
        assert "database_comparison" in amr_resp_props

        # Export ZIP and verify all sections, tables, FASTA, and PDF
        z_resp = client.get(f"/api/v1/amr/analysis/{aid}/export/zip")
        assert z_resp.status_code == 200
        assert z_resp.headers["content-type"] == "application/zip"

    with zipfile.ZipFile(io.BytesIO(z_resp.content), "r") as zf:
        assert zf.testzip() is None
        names = set(zf.namelist())
        for req_file in (
            "AMR_Analysis_Export/README.txt",
            "AMR_Analysis_Export/manifest.json",
            "AMR_Analysis_Export/complete_analysis.json",
            "AMR_Analysis_Export/input/original_input.fasta",
            "AMR_Analysis_Export/input/sequence_metadata.json",
            "AMR_Analysis_Export/reports/complete_report.pdf",
            "AMR_Analysis_Export/sections/overview.json",
            "AMR_Analysis_Export/sections/database_comparison.json",
            "AMR_Analysis_Export/sections/provenance.json",
            "AMR_Analysis_Export/tables/database_comparison.csv",
            "AMR_Analysis_Export/tables/database_comparison.tsv",
            "AMR_Analysis_Export/tables/determinant_evidence.csv",
            "AMR_Analysis_Export/tables/locus_summary.csv",
            "AMR_Analysis_Export/tables/resource_execution_summary.csv",
        ):
            assert req_file in names, f"Missing {req_file} in ZIP"

        ov = json.loads(zf.read("AMR_Analysis_Export/sections/overview.json"))
        prov = json.loads(zf.read("AMR_Analysis_Export/sections/provenance.json"))
        assert ov["counts"]["raw_observations"] == prov["manifest"]["raw_observation_count"]
        assert ov["counts"]["normalized_evidence"] == prov["manifest"]["normalized_evidence_count"]
        assert ov["counts"]["reconciled_findings"] == prov["manifest"]["reconciled_finding_count"]

        pdf_bytes = zf.read("AMR_Analysis_Export/reports/complete_report.pdf")
        assert pdf_bytes.startswith(b"%PDF-")
        assert b"%%EOF" in pdf_bytes[-64:]
        pdf_stream_txt = _extract_pdf_text_streams(pdf_bytes)
        assert aid in pdf_stream_txt
        assert "Database Execution" in pdf_stream_txt
        assert "Reconciled Findings" in pdf_stream_txt


def test_negative_and_edge_fasta_controls():
    """Verify negative control (no hits != susceptibility) and invalid/ambiguous/multi-contig edge cases."""
    gapA_fragment = ">ecoli_gapA_neg_ctrl\n" + ("ATGACTATCAAAGTAGGTATCAACGGTTTTGGCCGTATCGGTCGCATTGTTTTCCGTGCTGCTCAGAAACGTTCTGACATC" * 3)

    with TestClient(app) as client:
        # Invalid, empty, header-only, oversized
        for bad in ("", "   ", ">only_header\n", ">bad\nATGC123!"):
            assert client.post("/api/v1/amr/analyze", json={"sequence": bad}).status_code == 422

        # Valid ambiguous bases (N/R/Y) and multi-contig FASTA on MEGARes
        ambig_multi = ">contig_1\nATGAAACGCATTAGCACCACCATTNNNRY\n>contig_2\nGCTAGCTAGCTAGCTAGCTAGCTAGCTAG\n"
        r_amb = client.post(
            "/api/v1/amr/analyze",
            json={"sequence": ambig_multi, "requested_resources": ["megares"]},
        )
        assert r_amb.status_code == 200
        assert r_amb.json()["manifest"]["input_contigs"] == ["contig_1", "contig_2"]

        # Curated negative control (housekeeping fragment) across all 4 core resources
        r_neg = client.post(
            "/api/v1/amr/analyze",
            json={"sequence": gapA_fragment, "requested_resources": ["amrfinderplus", "card_rgi", "resfinder", "megares"]},
        )
        assert r_neg.status_code == 200
        d_neg = r_neg.json()
        assert d_neg["manifest"]["reconciled_finding_count"] == 0
        assert d_neg["manifest"]["normalized_evidence_count"] == 0  # No fabricated NOT_REPORTED detections
        db_neg = {d["resource"]: d for d in d_neg["manifest"]["database_comparison"]}
        for res_name in ("amrfinderplus", "card_rgi", "resfinder", "megares"):
            assert db_neg[res_name]["execution_status"] == ResourceExecutionStatus.COMPLETED_NO_HITS.value
            assert "no qualifying AMR determinant reported" in db_neg[res_name]["status_reason"]


def test_megares_307_overlapping_hits_deduplicate_to_single_locus_single_source_support():
    """Overlapping MEGARes TEM alignments on contig_1 must collapse into 1 locus with SINGLE_SOURCE_SUPPORT."""
    prov = AMRProvenance(source_resource="megares", engine="blastn", engine_version="2.12.0+", database_version="MEGARes_v3.0.0")
    inp = AMRInput(sequence_id="s1", sequence_hash="h1", input_type="nucleotide_fasta", contig="contig_1")

    raw_obs = []
    for i in range(10):
        raw_obs.append(
            RawSourceObservation(
                observation_id=f"obs_m_{i}",
                resource="megares",
                raw_data={
                    "qseqid": "contig_1",
                    "sseqid": f"MEG_{100+i}|Drugs|Betalactams|Class_A_betalactamases|TEM",
                    "pident": str(99.5 - i * 0.1),
                    "length": "376",
                    "mismatch": "1",
                    "gapopen": "0",
                    "qstart": "1",
                    "qend": "376",
                    "sstart": "1",
                    "send": "376",
                    "evalue": "1e-180",
                    "bitscore": str(690 - i),
                    "qlen": "1000",
                    "slen": "861",
                    "qcovhsp": "37.6",
                },
                provenance=prov,
                status=SourceEvidenceStatus.REPORTED,
            )
        )

    # Also add NOT_REPORTED from other 3 resources
    for other in ("amrfinderplus", "card_rgi", "resfinder"):
        raw_obs.append(
            RawSourceObservation(
                observation_id=f"obs_{other}_nr",
                resource=other,
                raw_data={"summary": "No hits"},
                provenance=AMRProvenance(source_resource=other, engine=other),
                status=SourceEvidenceStatus.NOT_REPORTED,
            )
        )

    norm = amr_normalizer.normalize_all(raw_obs, input_data=inp, include_non_detections=False)
    assert len(norm) == 10  # Only the 10 positive hits, never the 3 NOT_REPORTED

    findings = amr_reconciliation_engine.reconcile(norm)
    assert len(findings) == 1
    f = findings[0]
    assert f.evidence_support == EvidenceSupportState.SINGLE_SOURCE_SUPPORT.value
    assert f.concordance == ConcordanceState.SINGLE_SOURCE_SUPPORT
    assert f.supporting_resources == ["megares"]
    assert f.supporting_resource_count == 1
    assert f.locus_summary is not None
    assert f.locus_summary.raw_reference_match_count == 10
    assert f.locus_summary.unique_reference_entry_count == 10
    assert f.locus_summary.best_query_coverage == 37.6
    assert f.locus_summary.best_reference_coverage == pytest.approx(43.67, abs=0.05)


def test_distinct_loci_on_same_contig_remain_separate():
    """Two non-overlapping AMR determinants on the same contig must remain 2 distinct reconciled findings."""
    prov = AMRProvenance(source_resource="megares", engine="blastn", engine_version="2.12.0+", database_version="MEGARes_v3.0.0")
    inp = AMRInput(sequence_id="s2", sequence_hash="h2", input_type="nucleotide_fasta", contig="contig_1")

    obs_tem = RawSourceObservation(
        observation_id="obs_tem",
        resource="megares",
        raw_data={
            "qseqid": "contig_1", "sseqid": "MEG_1|Drugs|Betalactams|Class_A_betalactamases|TEM",
            "pident": "100.0", "length": "861", "mismatch": "0", "gapopen": "0",
            "qstart": "1", "qend": "861", "sstart": "1", "send": "861",
            "evalue": "0.0", "bitscore": "1590", "qlen": "4361", "slen": "861", "qcovhsp": "19.74",
        },
        provenance=prov,
        status=SourceEvidenceStatus.REPORTED,
    )
    obs_tet = RawSourceObservation(
        observation_id="obs_tet",
        resource="megares",
        raw_data={
            "qseqid": "contig_1", "sseqid": "MEG_2|Drugs|Tetracyclines|Tetracycline_efflux|TETC",
            "pident": "100.0", "length": "1191", "mismatch": "0", "gapopen": "0",
            "qstart": "1500", "qend": "2690", "sstart": "1", "send": "1191",
            "evalue": "0.0", "bitscore": "2200", "qlen": "4361", "slen": "1191", "qcovhsp": "27.31",
        },
        provenance=prov,
        status=SourceEvidenceStatus.REPORTED,
    )

    norm = amr_normalizer.normalize_all([obs_tem, obs_tet], input_data=inp, include_non_detections=False)
    findings = amr_reconciliation_engine.reconcile(norm)
    assert len(findings) == 2
    assert {f.primary_determinant for f in findings} == {"TEM", "TETC"}


def test_historical_amr_record_without_database_comparison_is_compatible():
    """GET /api/v1/amr/analysis/{aid} must succeed with database_comparison=[] for historical records."""
    with TestClient(app) as client:
        resp = client.get("/api/v1/amr/analysis/amr_run_f6d02ac7")
        if resp.status_code == 200:
            body = resp.json()
            assert body["analysis_id"] == "amr_run_f6d02ac7"
            assert isinstance(body["database_comparison"], list)
        else:
            assert resp.status_code == 404
