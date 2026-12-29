"""Tests for HomologyJobManagerV2 retention cleanup, pin protection, crash recovery, and ProMod3 availability caching."""

from __future__ import annotations

import os
import time
from pathlib import Path
from unittest.mock import MagicMock, patch

from app.bio.structure.homology_v2.job_manager import HomologyJobManagerV2
from app.bio.structure.homology_v2.modelling_pipeline import save_job_artifacts
from app.bio.structure.homology_v2.promod3_engine import ProMod3Engine
from app.bio.structure.homology_v2.schemas import HomologyV2ModellingReport
from app.bio.structure.models import ModellingLifecycleStatus


def _make_report(job_id: str, status: ModellingLifecycleStatus, model_available: bool = True) -> HomologyV2ModellingReport:
    return HomologyV2ModellingReport(
        job_id=job_id,
        generated_structure_id=f"PM3-2C9Y-A-{job_id[:8].upper()}",
        lifecycle_status=status,
        status_message="OK",
        target_sequence="MEEK",
        target_length=4,
        template_pdb_id="2C9Y",
        template_chain_id="A",
        model_available=model_available,
    )


def test_cleanup_expired_jobs_respects_retention_and_pins(tmp_path: Path):
    mgr = HomologyJobManagerV2(storage_dir=str(tmp_path))

    old_job = "aaaa1111-2222-3333-4444-555555555555"
    pinned_job = "bbbb1111-2222-3333-4444-555555555555"
    fresh_job = "cccc1111-2222-3333-4444-555555555555"

    for jid in (old_job, pinned_job, fresh_job):
        save_job_artifacts(
            jid,
            _make_report(jid, ModellingLifecycleStatus.COMPLETED),
            "ATOM      1  CA  MET A   1       0.000   0.000   0.000  1.00  0.00           C\n",
            "ATOM      1  CA  MET A   1       0.000   0.000   0.000  1.00  0.00           C\n",
            ">target\nMEEK\n",
            tmp_path,
        )

    # Backdate report.json for old_job and pinned_job by 20 days
    old_ts = time.time() - (20 * 86400.0)
    for jid in (old_job, pinned_job):
        rp = tmp_path / jid / "report.json"
        os.utime(rp, (old_ts, old_ts))

    with mgr.pin_job(pinned_job):
        stats = mgr.cleanup_expired_jobs(retention_days=14.0)

    assert stats["expired_jobs"] == 1
    assert stats["files_removed"] == 3
    assert not (tmp_path / old_job / "model.pdb").exists()
    assert (tmp_path / old_job / "report.json").is_file()
    old_report = mgr.get_job_report(old_job)
    assert old_report is not None
    assert old_report.model_available is False

    # Pinned old job and fresh job remain untouched
    assert (tmp_path / pinned_job / "model.pdb").is_file()
    assert (tmp_path / fresh_job / "model.pdb").is_file()


def test_recover_interrupted_jobs_marks_orphaned_modeling_failed(tmp_path: Path):
    mgr = HomologyJobManagerV2(storage_dir=str(tmp_path))
    stuck_id = "dddd1111-2222-3333-4444-555555555555"
    save_job_artifacts(
        stuck_id,
        _make_report(stuck_id, ModellingLifecycleStatus.MODELING, model_available=False),
        None,
        None,
        None,
        tmp_path,
    )

    recovered = mgr.recover_interrupted_jobs()
    assert recovered == 1
    rep = mgr.get_job_report(stuck_id)
    assert rep is not None
    assert rep.lifecycle_status == ModellingLifecycleStatus.FAILED
    assert "interrupted" in (rep.error_message or "").lower()


def test_promod3_engine_is_available_caches_result(tmp_path: Path):
    eng = ProMod3Engine(work_dir=str(tmp_path))
    proc = MagicMock(returncode=0, stdout="Usage: pm build-model")
    with patch("app.bio.structure.homology_v2.promod3_engine.subprocess.run", return_value=proc) as mock_run:
        assert eng.is_available() is True
        assert eng.is_available() is True
        assert mock_run.call_count == 1


def test_list_homology_v2_jobs_returns_lightweight_summaries(tmp_path: Path):
    from fastapi.testclient import TestClient
    from app.main import app

    mgr = HomologyJobManagerV2(storage_dir=str(tmp_path))
    job_id = "eeee1111-2222-3333-4444-555555555555"
    rep = _make_report(job_id, ModellingLifecycleStatus.COMPLETED).model_copy(
        update={
            "label": "Human AK1",
            "sequence_identity_percent": 31.17,
            "sequence_coverage_percent": 93.3,
        }
    )
    save_job_artifacts(
        job_id,
        rep,
        "ATOM      1  CA  MET A   1       0.000   0.000   0.000  1.00  0.00           C\n" * 50,
        None,
        None,
        tmp_path,
    )

    with patch("app.routers.structures.global_homology_manager_v2", mgr):
        client = TestClient(app)
        resp = client.get("/api/v1/structures/homology/v2/jobs")

    assert resp.status_code == 200
    items = resp.json()
    assert len(items) == 1
    item = items[0]
    assert item["job_id"] == job_id
    assert item["short_job_id"] == "eeee1111"
    assert item["label"] == "Human AK1"
    assert item["template_pdb_id"] == "2C9Y"
    assert item["template_chain_id"] == "A"
    assert item["target_length"] == 4
    assert item["sequence_identity_percent"] == 31.17
    assert item["sequence_coverage_percent"] == 93.3
    assert item["lifecycle_status"] == "completed"
    assert item["model_available"] is True
    assert "created_at" in item
    # Heavy fields must be excluded
    for excluded in ("model_pdb_text", "target_sequence", "evaluated_candidates", "independent_quality", "accuracy_benchmark"):
        assert excluded not in item

