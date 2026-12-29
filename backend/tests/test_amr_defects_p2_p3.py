"""
Focused P2 & P3 Regression Tests reproducing and verifying DEF-011 through DEF-016 and A4.
"""

from __future__ import annotations

import csv
import io
import json
import time
import zipfile
from unittest.mock import AsyncMock, patch

import pytest
from fastapi.testclient import TestClient

from app.main import app
from app.config import Settings, get_settings
from app.models_amr import (
    AMRDetection,
    AMRGenomicContext,
    AMRInput,
    AMRProvenance,
    AMRResistance,
    AnalysisManifest,
    ConcordanceState,
    LocusSummary,
    NormalizedSourceEvidence,
    RawSourceObservation,
    ReconciledFinding,
    ResourceState,
    SourceEvidenceStatus,
)
from app.bio.amr.adapters.base import clear_preflight_cache
from app.bio.amr.exporter import amr_export_engine
from app.bio.amr.normalization import amr_normalizer
from app.bio.amr.reconciliation import AMRReconciliationEngine
from app.bio.amr.registry import amr_registry
from app.routers import amr as amr_router


@pytest.mark.asyncio
async def test_def011_warm_status_cached_under_2s():
    """DEF-011: All 4 adapters and structural probes must use TTL caching so warm /status completes well under 2s."""
    clear_preflight_cache()
    # First warm-up call
    _ = await amr_registry.detect_system_capabilities()
    # Second (warm) call must use cached preflight + cached structural checks (< 2.0s)
    t0 = time.perf_counter()
    st2 = await amr_registry.detect_system_capabilities()
    elapsed = time.perf_counter() - t0
    assert len(st2.capabilities) >= 4
    assert elapsed < 2.0, f"Warm detect_system_capabilities() took {elapsed:.3f}s (target < 2.0s)"


def test_def012_extra_cors_origins_and_config_defaults():
    """DEF-012 & DEF-015: AMR_EXTRA_CORS_ORIGINS is wired, and default CORS_ORIGINS has no hardcoded Lovable preview origin."""
    s = Settings(_env_file=None)
    assert "https://preview--bio-insight-frame.lovable.app" not in s.CORS_ORIGINS
    s_extra = Settings(_env_file=None, AMR_EXTRA_CORS_ORIGINS="https://app.example.org, https://lab.example.org")
    resolved = s_extra.resolved_cors_origins()
    assert "https://app.example.org" in resolved
    assert "https://lab.example.org" in resolved


def test_def013_integron_proximity_and_intI1_distinction():
    """DEF-013: sul1 and qacEdelta1 far apart on same contig must NOT trigger MGE/integron; adjacent without intI1 must NOT be ASSESSED_WITH_MGE_MARKERS."""
    eng = AMRReconciliationEngine()

    def _ev(eid, gene, start, end):
        return NormalizedSourceEvidence(
            evidence_id=eid,
            raw_observation_id=f"r_{eid}",
            input=AMRInput(sequence_id="c1", sequence_hash="h", input_type="nucleotide_fasta", contig="c1"),
            detection=AMRDetection(gene=gene, family=gene, allele=gene, identity=100.0, reference_coverage=100.0, confidence_tier="TIER_A"),
            resistance=AMRResistance(antimicrobial_class=["Sulfonamide"]),
            context=AMRGenomicContext(contig="c1", start=start, end=end, strand="-"),
            provenance=AMRProvenance(source_resource="amrfinderplus", engine="amrfinder"),
            status=SourceEvidenceStatus.REPORTED,
        )

    # Far apart (20 kb) on same contig: no integron marker at all
    far = eng.reconcile([_ev("1", "sul1", 1000, 1840), _ev("2", "qacEdelta1", 22000, 22350)])
    assert all(f.genomic_locus.integron_context_marker is None for f in far)
    assert all(f.genomic_locus.context_assessment_status == "ASSESSED_NO_NEARBY_FEATURES" for f in far)

    # Adjacent (5 bp) WITHOUT intI1: neighborhood only, NOT ASSESSED_WITH_MGE_MARKERS
    near_no_int = eng.reconcile([_ev("3", "sul1", 1000, 1840), _ev("4", "qacEdelta1", 1845, 2190)])
    assert all(f.genomic_locus.context_assessment_status == "ASSESSED_NEIGHBORHOOD_ONLY" for f in near_no_int)
    assert all(f.genomic_locus.integron_context_marker and "intI1 integrase not detected" in f.genomic_locus.integron_context_marker for f in near_no_int)

    # Adjacent WITH intI1 integrase: ASSESSED_WITH_MGE_MARKERS
    near_with_int = eng.reconcile([
        _ev("5", "sul1", 1000, 1840),
        _ev("6", "qacEdelta1", 1845, 2190),
        _ev("7", "intI1", 2500, 3500),
    ])
    assert all(f.genomic_locus.context_assessment_status == "ASSESSED_WITH_MGE_MARKERS" for f in near_with_int)


def test_def014_safe_filenames_and_trusted_proxy_rate_limit():
    """DEF-014: Content-Disposition sanitizes analysis_id across all formats; rate limiting honors trusted proxy XFF and returns Retry-After/X-RateLimit headers."""
    settings = get_settings()
    old_rl = settings.AMR_RATE_LIMIT_PER_MINUTE
    old_proxies = list(settings.AMR_TRUSTED_PROXIES)
    amr_router._CLIENT_RATE_BUCKETS.clear()
    try:
        with TestClient(app) as client:
            # Unsafe analysis_id in POST /export across json/csv/tsv/pdf
            unsafe_id = 'bad"../../name\r\nX-Injected: 1'
            for fmt in ("json", "csv", "tsv", "pdf"):
                r = client.post(
                    f"/api/v1/amr/export?format={fmt}",
                    json={"analysis_id": unsafe_id, "reconciled_findings": []},
                )
                assert r.status_code == 200
                cd = r.headers.get("Content-Disposition", "")
                assert ".." not in cd and "\r" not in cd and "\n" not in cd and "X-Injected" not in cd

            # Rate limiting with headers + trusted proxy isolation
            amr_router._CLIENT_RATE_BUCKETS.clear()
            settings.AMR_RATE_LIMIT_PER_MINUTE = 2
            settings.AMR_TRUSTED_PROXIES = ["testclient", "127.0.0.1"]

            r1 = client.post("/api/v1/amr/export?format=json", json={"analysis_id": "a1", "reconciled_findings": []}, headers={"CF-Connecting-IP": "198.51.100.10"})
            r2 = client.post("/api/v1/amr/export?format=json", json={"analysis_id": "a1", "reconciled_findings": []}, headers={"CF-Connecting-IP": "198.51.100.10"})
            r3 = client.post("/api/v1/amr/export?format=json", json={"analysis_id": "a1", "reconciled_findings": []}, headers={"CF-Connecting-IP": "198.51.100.10"})
            assert r1.status_code == 200 and r1.headers.get("X-RateLimit-Limit") == "2"
            assert r2.status_code == 200 and r2.headers.get("X-RateLimit-Remaining") == "0"
            assert r3.status_code == 429 and int(r3.headers.get("Retry-After", "0")) >= 1

            # Different client IP behind trusted proxy is isolated and succeeds
            r_other = client.post("/api/v1/amr/export?format=json", json={"analysis_id": "a1", "reconciled_findings": []}, headers={"CF-Connecting-IP": "198.51.100.99"})
            assert r_other.status_code == 200
    finally:
        settings.AMR_RATE_LIMIT_PER_MINUTE = old_rl
        settings.AMR_TRUSTED_PROXIES = old_proxies
        amr_router._CLIENT_RATE_BUCKETS.clear()


def test_def015_amrfinder_method_not_in_mechanism_and_findings_csv_columns():
    """DEF-015: AMRFinderPlus Method stays in detection_method (not mechanism); findings.csv includes Confidence_Tier, Biological_Role, and SNP fields."""
    raw = RawSourceObservation(
        observation_id="obs_amrf_1",
        resource="amrfinderplus",
        raw_data={
            "Contig id": "c1",
            "Start": "100",
            "Stop": "940",
            "Strand": "-",
            "Element symbol": "sul1",
            "Element name": "sulfonamide-resistant dihydropteroate synthase Sul1",
            "Type": "AMR",
            "Subtype": "AMR",
            "Class": "SULFONAMIDE",
            "Subclass": "SULFONAMIDE",
            "Method": "EXACTX",
            "% Coverage of reference": "100.0",
            "% Identity to reference": "100.0",
        },
        provenance=AMRProvenance(source_resource="amrfinderplus", engine="amrfinder", database_version="2026-01-21.1"),
        status=SourceEvidenceStatus.REPORTED,
    )
    ev = amr_normalizer.normalize(raw, AMRInput(sequence_id="c1", sequence_hash="h", input_type="nucleotide_fasta"))
    assert ev.detection.detection_method == "EXACTX"
    assert "EXACTX" not in ev.resistance.mechanism

    findings = AMRReconciliationEngine().reconcile([ev])
    csv_text = amr_export_engine.export_csv(findings, [ev])
    rows = list(csv.DictReader(io.StringIO(csv_text)))
    assert len(rows) == 1
    for col in ("Confidence_Tier", "Biological_Role", "Resistance_Category", "Requires_SNP_Confirmation", "SNP_Confirmation_Status"):
        assert col in rows[0], f"Missing column {col} in findings.csv"


def test_def016_mutations_json_status_consistency_and_negative_control():
    """DEF-016 & A4: sections/mutations.json never says no_findings_detected when ORGANISM_REQUIRED/NOT_RUN/UNAVAILABLE; negative control has 0 primary determinants."""
    for mut_status in ("ORGANISM_REQUIRED", "NOT_RUN", "UNAVAILABLE", "SNP_SCREEN_NOT_RUN", "SNP_SCREEN_UNAVAILABLE"):
        manifest = AnalysisManifest(
            analysis_id="amr_mut_test",
            input_id="neg_ctrl",
            input_hash="h_neg",
            completed_resources=["amrfinderplus", "megares"],
            mutation_screen_status=mut_status,
            final_status=ResourceState.COMPLETED,
        )
        zbytes = amr_export_engine.export_zip(
            analysis_id="amr_mut_test",
            manifest=manifest,
            raw_observations=[],
            normalized_evidence=[],
            reconciled_findings=[],
        )
        with zipfile.ZipFile(io.BytesIO(zbytes)) as zf:
            mut_sec = json.loads(zf.read("AMR_Analysis_Export/sections/mutations.json"))
            assert mut_sec["status"] != "no_findings_detected", (
                f"mutations.json falsely claimed no_findings_detected for execution_status={mut_status}"
            )
            assert mut_sec["execution_status"] == mut_status

    # Negative control (zero AMR hits -> zero primary determinants)
    nr_obs = [
        RawSourceObservation(
            observation_id="nr1",
            resource="megares",
            raw_data={"summary": "No hits"},
            provenance=AMRProvenance(source_resource="megares", engine="blastn"),
            status=SourceEvidenceStatus.NOT_REPORTED,
        )
    ]
    norm = amr_normalizer.normalize_all(nr_obs, include_non_detections=False)
    findings = AMRReconciliationEngine().reconcile(norm)
    assert len(findings) == 0

