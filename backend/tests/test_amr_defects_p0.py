"""
Focused P0 Regression Tests reproducing DEF-001, DEF-002, DEF-003, DEF-004, and A1.
"""

from __future__ import annotations

import json
import os
from unittest.mock import AsyncMock, patch

import pytest
from fastapi.testclient import TestClient

from app.main import app
from app.config import get_settings
from app.models_amr import (
    AMRInput,
    AMRProvenance,
    RawSourceObservation,
    ResourceState,
    SourceEvidenceStatus,
)
from app.bio.amr.adapters.amrfinder import AMRFinderPlusAdapter
from app.bio.amr.adapters.base import CommandResult
from app.bio.amr.adapters.megares import MEGAResAdapter
from app.bio.amr.adapters.resfinder import ResFinderAdapter
from app.bio.amr.normalization import amr_normalizer
from app.bio.amr.reconciliation import AMRReconciliationEngine
from app.routers import amr as amr_router


INJECTION_PAYLOADS = [
    "Escherichia; touch /tmp/pwned",
    "$(whoami)",
    "`id`",
    "Escherichia\nrm -rf /",
    'Escherichia" && echo pwn',
    "Escherichia' || echo pwn",
]


@pytest.mark.asyncio
async def test_def001_no_wsl_shell_and_injection_rejected():
    """DEF-001: Shell injection payloads must be rejected (422) at API, and adapters must use argv arrays with no bash -c."""
    with TestClient(app) as client:
        for payload in INJECTION_PAYLOADS:
            r = client.post(
                "/api/v1/amr/analyze",
                json={
                    "sequence": ">c1\nATGCATGCATGCATGCATGCATGC\n",
                    "requested_resources": ["megares"],
                    "parameters": {"organism": payload},
                },
            )
            assert r.status_code == 422, f"Expected 422 for payload {payload!r}, got {r.status_code}"

        # Unknown keys and user-supplied DB paths must be rejected with 422
        r_db = client.post(
            "/api/v1/amr/analyze",
            json={
                "sequence": ">c1\nATGCATGCATGCATGCATGCATGC\n",
                "requested_resources": ["megares"],
                "parameters": {"megares_db_path": "/etc/passwd; id"},
            },
        )
        assert r_db.status_code == 422

        r_unk = client.post(
            "/api/v1/amr/analyze",
            json={
                "sequence": ">c1\nATGCATGCATGCATGCATGCATGC\n",
                "requested_resources": ["megares"],
                "parameters": {"arbitrary_unknown_flag": "1"},
            },
        )
        assert r_unk.status_code == 422

    # Adapter-level mock runner recording argv: must never pass wsl_bash_cmd or invoke bash -c
    recorded = []

    async def fake_exec(args, cwd, timeout_seconds=60.0, env=None, **kwargs):
        recorded.append({"args": list(args), "kwargs": dict(kwargs)})
        return CommandResult(command=list(args), command_str=" ".join(args), exit_code=0, stdout="", stderr="", duration_seconds=0.01)

    inp = AMRInput(sequence_id="s1", sequence_hash="h1", input_type="nucleotide_fasta", contig="c1")
    for adapter in (AMRFinderPlusAdapter(), ResFinderAdapter(), MEGAResAdapter()):
        with (
            patch.object(adapter, "check_availability", new=AsyncMock(return_value=ResourceState.AVAILABLE)),
            patch.object(adapter, "get_version_info", new=AsyncMock(return_value={"engine_version": "1.0", "database_version": "1.0"})),
            patch.object(adapter, "execute_sandboxed_command", side_effect=fake_exec),
        ):
            await adapter.analyze(inp, {"organism": "Escherichia"}, ">c1\nATGCATGCATGC\n")

    assert len(recorded) == 3
    for call in recorded:
        assert "wsl_bash_cmd" not in call["kwargs"] or call["kwargs"].get("wsl_bash_cmd") is None
        assert "bash" not in call["args"]
        assert "-c" not in call["args"]


def test_def002_fail_closed_production_auth():
    """DEF-002: In production with AMR_REQUIRE_AUTH_IN_PRODUCTION=True and AMR_API_KEY=None, endpoints must fail closed (503)."""
    settings = get_settings()
    old_env, old_req, old_key = settings.APP_ENV, settings.AMR_REQUIRE_AUTH_IN_PRODUCTION, settings.AMR_API_KEY
    amr_router._CLIENT_RATE_BUCKETS.clear()
    try:
        settings.APP_ENV = "production"
        settings.AMR_REQUIRE_AUTH_IN_PRODUCTION = True
        settings.AMR_API_KEY = None
        with TestClient(app) as client:
            r = client.post(
                "/api/v1/amr/analyze",
                json={"sequence": ">c1\nATGCATGCATGCATGCATGCATGC\n", "requested_resources": ["megares"]},
            )
            assert r.status_code in (401, 503), f"Fail-open detected! Expected 503/401, got {r.status_code}"
    finally:
        settings.APP_ENV, settings.AMR_REQUIRE_AUTH_IN_PRODUCTION, settings.AMR_API_KEY = old_env, old_req, old_key
        amr_router._CLIENT_RATE_BUCKETS.clear()


def test_def003_compare_and_exports_protected_and_limited():
    """DEF-003: /compare and exports must share auth/rate-limit protection and enforce max sequence count."""
    settings = get_settings()
    old_env, old_req, old_key = settings.APP_ENV, settings.AMR_REQUIRE_AUTH_IN_PRODUCTION, settings.AMR_API_KEY
    amr_router._CLIENT_RATE_BUCKETS.clear()
    try:
        settings.APP_ENV = "production"
        settings.AMR_REQUIRE_AUTH_IN_PRODUCTION = True
        settings.AMR_API_KEY = "prod_test_key_def003"
        with TestClient(app) as client:
            # /compare without API key must be rejected with 401
            r_cmp = client.post(
                "/api/v1/amr/compare",
                json={"sequences": [{"sequence": ">c1\nATGCATGCATGC\n", "requested_resources": ["megares"]}]},
            )
            assert r_cmp.status_code == 401

            # /export without API key must be rejected with 401
            r_exp = client.post(
                "/api/v1/amr/export",
                json={"analysis_id": "a1", "reconciled_findings": []},
            )
            assert r_exp.status_code == 401

            # Exceeding max compare sequence count must return 422 even with valid key
            too_many = [{"sequence": f">c{i}\nATGCATGCATGC\n", "requested_resources": ["megares"]} for i in range(25)]
            r_many = client.post(
                "/api/v1/amr/compare",
                json={"sequences": too_many},
                headers={"X-AMR-API-Key": "prod_test_key_def003"},
            )
            assert r_many.status_code == 422
    finally:
        settings.APP_ENV, settings.AMR_REQUIRE_AUTH_IN_PRODUCTION, settings.AMR_API_KEY = old_env, old_req, old_key
        amr_router._CLIENT_RATE_BUCKETS.clear()


def test_def004_and_a1_puo_frozen_one_row_per_locus_no_false_sul2():
    """DEF-004 & A1: Frozen pUO-StVR2 raw fixture must produce exactly 5 primary antibiotic genes (no sul2) and 1 row per physical locus."""
    fix_path = os.path.join(os.path.dirname(__file__), "fixtures", "puo_stvr2_raw_observations.json")
    with open(fix_path, "r", encoding="utf-8") as fh:
        raw_obs = [RawSourceObservation(**o) for o in json.load(fh)]

    inp = AMRInput(sequence_id="AM991977.1", sequence_hash="puo_hash", input_type="nucleotide_fasta", contig="AM991977.1")
    norm = amr_normalizer.normalize_all(raw_obs, input_data=inp, include_non_detections=False)
    engine = AMRReconciliationEngine()
    findings = engine.reconcile(norm)

    # Exactly 5 primary acquired antibiotic resistance genes (no false SULII/sul2!)
    primary_abx = {
        (f.canonical_determinant or f.primary_determinant)
        for f in findings
        if f.is_primary_resistance_determinant
    }
    assert primary_abx == {"blaOXA-1", "catA1", "aadA1", "sul1", "tet(B)"}, f"Unexpected primary set: {primary_abx}"

    # One row per physical locus (12 physical loci on AM991977.1: 5 mer + sul1 + qacEdelta1 + aadA1 + blaOXA-1 + catA1 + tetR + tet(B))
    finding_names = [f.primary_determinant for f in findings]
    assert len(findings) == 12, f"Expected 12 physical loci (1 row/locus), got {len(findings)}: {finding_names}"
    assert "SULII" not in finding_names
    assert "FOLP" not in finding_names
    assert "MERR2" not in finding_names
    assert "TETRM" not in finding_names

    # SULII and FOLP must be preserved transparently in sul1.alternative_labels with reason codes
    sul1_f = next(f for f in findings if f.primary_determinant == "sul1")
    alt_names = {a["label"] for a in sul1_f.alternative_labels}
    assert "SULII" in alt_names
    assert "FOLP" in alt_names
    assert all(a.get("reason_code") for a in sul1_f.alternative_labels)

    # Genuine sul2 at a DISTINCT non-overlapping locus must still be preserved as primary
    prov_meg = AMRProvenance(source_resource="megares", engine="blastn", database_version="MEGARes_v3.00")
    genuine_sul2_obs = RawSourceObservation(
        observation_id="obs_genuine_sul2",
        resource="megares",
        raw_data={
            "qseqid": "AM991977.1",
            "sseqid": "MEG_6634|Drugs|Sulfonamides|Sulfonamide-resistant_dihydropteroate_synthases|SULII",
            "pident": "100.0",
            "length": "819",
            "mismatch": "0",
            "gapopen": "0",
            "qstart": "40000",
            "qend": "40818",
            "sstart": "1",
            "send": "819",
            "evalue": "0.0",
            "bitscore": "1510",
            "qlen": "49507",
            "slen": "819",
            "qcovhsp": "1.65",
        },
        provenance=prov_meg,
        status=SourceEvidenceStatus.REPORTED,
    )
    norm_with_sul2 = amr_normalizer.normalize_all(raw_obs + [genuine_sul2_obs], input_data=inp, include_non_detections=False)
    findings_with_sul2 = engine.reconcile(norm_with_sul2)
    primary_with_sul2 = {
        (f.canonical_determinant or f.primary_determinant)
        for f in findings_with_sul2
        if f.is_primary_resistance_determinant
    }
    assert "sul2" in primary_with_sul2

