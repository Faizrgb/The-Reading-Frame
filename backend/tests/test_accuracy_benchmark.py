"""
Automated tests for Phase 2 Structural Assessment & Accuracy Benchmarking
(`app.bio.structure.homology_v2.accuracy_benchmark` and `/api/v1/structures/homology/v2/jobs/{job_id}/benchmark`).

All external network services (SWISS-MODEL QMEAN, RCSB) and WSL2 subprocesses are mocked
so no external protein structure uploads or network calls occur during test runs.
"""

from __future__ import annotations

import json
from pathlib import Path
from unittest.mock import AsyncMock, MagicMock, patch

import httpx
import pytest
from fastapi.testclient import TestClient

from app.main import app
from app.bio.structure.homology_v2.accuracy_benchmark import (
    _parse_qmean_result_json,
    analyze_dihedrals_and_cbeta,
    run_openstructure_accuracy_benchmark,
    run_qmean_web_assessment,
)
from app.bio.structure.homology_v2.job_manager import HomologyJobManagerV2
from app.bio.structure.homology_v2.schemas import (
    HomologyV2BenchmarkRequest,
    HomologyV2ModellingReport,
    IndependentModelQualityReport,
    MolProbityAndStereochemistryReport,
    QMEANAssessmentReport,
    StructuralAccuracyBenchmarkReport,
    TemplatePreparationResult,
)
from app.bio.structure.homology_v2.modelling_pipeline import save_job_artifacts
from app.bio.structure.models import ModellingLifecycleStatus, StructureQualityMetrics


_MINIMAL_PDB = """\
ATOM      1  N   MET A   1      11.278  10.738 -26.818  1.00 36.66           N
ATOM      2  CA  MET A   1      10.554  10.333 -25.587  1.00 34.13           C
ATOM      3  C   MET A   1      10.149   8.877 -25.592  1.00 35.78           C
ATOM      4  O   MET A   1      10.910   8.048 -26.082  1.00 35.79           O
ATOM      5  N   GLU A   2       8.940   8.586 -25.085  1.00 32.81           N
ATOM      6  CA  GLU A   2       8.348   7.281 -24.929  1.00 31.34           C
ATOM      7  C   GLU A   2       6.899   7.444 -25.362  1.00 28.66           C
ATOM      8  O   GLU A   2       6.440   8.564 -25.566  1.00 24.41           O
ATOM      9  N   GLU A   3       6.112   6.378 -25.550  1.00  0.00           N
ATOM     10  CA  GLU A   3       6.462   4.974 -25.599  1.00  0.00           C
ATOM     11  C   GLU A   3       6.889   4.576 -27.014  1.00  0.00           C
ATOM     12  O   GLU A   3       6.974   5.406 -27.912  1.00  0.00           O
ATOM     13  N   LYS A   4       7.260   3.300 -27.247  1.00  0.00           N
ATOM     14  CA  LYS A   4       7.906   2.911 -28.499  1.00  0.00           C
ATOM     15  C   LYS A   4       6.982   2.542 -29.675  1.00  0.00           C
ATOM     16  O   LYS A   4       7.416   2.437 -30.825  1.00  0.00           O
END
"""


@pytest.mark.asyncio
async def test_qmean_consent_and_email_guards_block_external_upload():
    """External SWISS-MODEL upload must be blocked unless run_qmean=True, user_consent=True, and valid email."""
    mock_client = MagicMock(spec=httpx.AsyncClient)
    mock_client.post = AsyncMock()
    mock_client.get = AsyncMock()

    # 1. Not requested
    r1 = await run_qmean_web_assessment(_MINIMAL_PDB, run_qmean=False, user_consent=False, client=mock_client)
    assert r1.status == "not_requested"
    assert r1.user_consent_granted is False
    mock_client.post.assert_not_called()

    # 2. Requested without consent
    r2 = await run_qmean_web_assessment(
        _MINIMAL_PDB, run_qmean=True, user_consent=False, email="user@example.org", client=mock_client
    )
    assert r2.status == "consent_required"
    assert r2.user_consent_granted is False
    mock_client.post.assert_not_called()

    # 3. Consent granted but missing or invalid email (no fabricated fallback!)
    for bad_email in (None, "", "   ", "not-an-email", "user@localhost", "bad email@example.org"):
        r3 = await run_qmean_web_assessment(
            _MINIMAL_PDB, run_qmean=True, user_consent=True, email=bad_email, client=mock_client
        )
        assert r3.status == "email_required"
        mock_client.post.assert_not_called()


@pytest.mark.asyncio
async def test_qmean_response_parsing_and_mocked_submission():
    """Verify QMEAN JSON parsing for COMPLETED, RUNNING, FAILED and mocked client submission."""
    completed_payload = {
        "status": "COMPLETED",
        "project_name": "TestProj",
        "method": "QMEANDisCo",
        "qmean_version": "4.6.0",
        "smtl_version": "2026-11-11",
        "results_page": "https://swissmodel.expasy.org/qmean/ABC",
        "models": {
            "model_1": {
                "scores": {
                    "global_scores": {
                        "avg_local_score": 0.5604,
                        "avg_local_score_error": 0.06,
                        "qmean4_norm_score": 0.6648,
                        "qmean4_z_score": -2.8668,
                        "qmean6_norm_score": 0.6247,
                        "qmean6_z_score": -3.4424,
                        "torsion_z_score": -2.08,
                        "cbeta_z_score": -2.41,
                    },
                    "local_scores": {
                        "A": [0.1884, 0.2738, 0.2457, 0.3419],
                    },
                }
            }
        },
    }

    parsed = _parse_qmean_result_json(completed_payload, "https://swissmodel.expasy.org/qmean/ABC.json", True)
    assert parsed.status == "completed"
    assert parsed.qmeandisco_global == 0.5604
    assert parsed.qmean4_norm_score == 0.6648
    assert parsed.qmean4_z_score == -2.8668
    assert parsed.qmean6_norm_score == 0.6247
    assert parsed.qmean6_z_score == -3.4424
    assert parsed.per_residue_qmeandisco == {1: 0.1884, 2: 0.2738, 3: 0.2457, 4: 0.3419}

    running_parsed = _parse_qmean_result_json({"status": "RUNNING"}, "https://example.org/r.json", True)
    assert running_parsed.status == "running"

    failed_parsed = _parse_qmean_result_json({"status": "FAILED"}, "https://example.org/r.json", True)
    assert failed_parsed.status == "failed"

    # Mocked async submit + poll
    submit_resp = MagicMock()
    submit_resp.status_code = 200
    submit_resp.json.return_value = {"status": "QUEUEING", "results_json": "https://swissmodel.expasy.org/qmean/ABC.json"}

    poll_resp = MagicMock()
    poll_resp.status_code = 200
    poll_resp.json.return_value = completed_payload

    mock_client = MagicMock(spec=httpx.AsyncClient)
    mock_client.post = AsyncMock(return_value=submit_resp)
    mock_client.get = AsyncMock(return_value=poll_resp)

    res = await run_qmean_web_assessment(
        _MINIMAL_PDB,
        run_qmean=True,
        user_consent=True,
        email="researcher@example.org",
        client=mock_client,
    )
    assert res.status == "completed"
    assert res.qmeandisco_global == 0.5604
    assert mock_client.post.call_count == 1
    assert mock_client.post.call_args.kwargs["data"]["email"] == "researcher@example.org"


def test_dihedral_and_cis_peptide_calculation_detects_glu3():
    """Verify Biopython dihedral calculation detects the GLU3 cis-peptide (omega ~ -10.3 deg)."""
    summary, per_res = analyze_dihedrals_and_cbeta(_MINIMAL_PDB, chain_id="A")
    assert summary["cis_non_proline_count"] == 1
    assert any("GLU3" in lbl and "-10.3" in lbl for lbl in summary["cis_non_proline_residues"])
    assert per_res[3]["omega_degrees"] == pytest.approx(-10.34, abs=0.1)
    assert per_res[3]["has_stereochemical_violation"] is True
    assert summary["ramachandran_evaluated_residues"] == 2


@pytest.mark.asyncio
async def test_blind_benchmark_guard_rejects_template_as_reference():
    """Using the modelling template as the benchmark reference must fail unless explicitly allowed."""
    with pytest.raises(ValueError, match="Blind benchmark safeguard violation"):
        await run_openstructure_accuracy_benchmark(
            model_pdb_text=_MINIMAL_PDB,
            template_pdb_id="2C9Y",
            reference_pdb_id="2C9Y",
            reference_chain_id="A",
            allow_template_as_reference=False,
        )


@pytest.mark.asyncio
async def test_openstructure_benchmark_parsing_and_coverage():
    """Verify parsing of OpenStructure compare-structures JSON, residue mapping, and coverage."""
    ost_payload = {
        "status": "SUCCESS",
        "ost_version": "2.12.0",
        "tm_score": 0.6481,
        "lddt": 0.4592,
        "bb_lddt": 0.5214,
        "oligo_gdtts": 0.4783,
        "oligo_gdtha": 0.3181,
        "rmsd": 8.3894,
        "chain_mapping": {"A": "A"},
        "inconsistent_residues": ["A.4.-A.4."],
        "local_lddt": {"A.1.": 0.155, "A.2.": 0.235, "A.3.": 0.290, "A.4.": 0.265},
        "bb_local_lddt": {"A.1.": 0.115, "A.2.": 0.222, "A.3.": 0.267, "A.4.": 0.282},
        "aligned_residues": [
            {
                "model": {
                    "chain": "A",
                    "residues": [
                        {"num": "1.", "olc": "M"},
                        {"num": "2.", "olc": "E"},
                        {"num": "3.", "olc": "E"},
                        {"num": "4.", "olc": "K"},
                    ],
                },
                "reference": {
                    "chain": "A",
                    "residues": [
                        {"num": "1.", "olc": "M"},
                        {"num": "2.", "olc": "E"},
                        {"num": "3.", "olc": "E"},
                        {"num": "4.", "olc": "R"},
                    ],
                },
            }
        ],
        "aln": [">ref\nSMEER\n>mdl\n-MEEK\n"],
        "model_clashes": [],
        "model_bad_bonds": [],
        "model_bad_angles": [],
        "reference_clashes": [],
        "reference_bad_bonds": [],
        "reference_bad_angles": [],
    }

    fake_ref_prep = TemplatePreparationResult(
        pdb_id="2C95",
        requested_chain_id="A",
        resolved_auth_chain_id="A",
        title="ADENYLATE KINASE 1",
        experimental_method="X-RAY DIFFRACTION",
        resolution_angstrom=1.71,
        available_chains=["A"],
        coordinate_sequence="SMEER",
        coordinate_residue_count=5,
        first_residue_number=0,
        last_residue_number=4,
        extracted_chain_pdb_text=_MINIMAL_PDB,
    )

    def _fake_subprocess_run(cmd, **kwargs):
        out_idx = cmd.index("-o") + 1
        wsl_out = cmd[out_idx]
        # Convert /mnt/<drive>/... back to Windows path for writing mocked JSON
        if wsl_out.startswith("/mnt/") and len(wsl_out) > 7:
            win_out = f"{wsl_out[5].upper()}:{wsl_out[6:]}"
        else:
            win_out = wsl_out
        Path(win_out).write_text(json.dumps(ost_payload), encoding="utf-8")
        proc = MagicMock()
        proc.returncode = 0
        proc.stderr = ""
        proc.stdout = ""
        return proc

    with patch(
        "app.bio.structure.homology_v2.accuracy_benchmark.prepare_template_structure",
        new=AsyncMock(return_value=fake_ref_prep),
    ), patch("app.bio.structure.homology_v2.accuracy_benchmark.subprocess.run", side_effect=_fake_subprocess_run):
        bench = await run_openstructure_accuracy_benchmark(
            model_pdb_text=_MINIMAL_PDB,
            template_pdb_id="2C9Y",
            reference_pdb_id="2C95",
            reference_chain_id="A",
            reference_structure_text="HETATM    1  P   B4P A 201       0.000   0.000   0.000  1.00  0.00           P\n" + _MINIMAL_PDB,
        )

    assert bench.status == "completed"
    assert bench.tm_score == 0.6481
    assert bench.lddt_global == 0.4592
    assert bench.bb_lddt_global == 0.5214
    assert bench.gdt_ts == 0.4783
    assert bench.gdt_ha == 0.3181
    assert bench.ca_rmsd_angstrom == 8.389
    assert bench.mapped_residue_pairs_count == 4
    assert bench.comparison_coverage_of_model_percent == 100.0
    assert bench.comparison_coverage_of_reference_percent == 80.0
    assert bench.inconsistent_residues == ["A.4.-A.4."]
    assert "B4P" in bench.reference_ligands_present


def test_benchmark_api_endpoint_and_report_persistence(tmp_path: Path):
    """POST /api/v1/structures/homology/v2/jobs/{job_id}/benchmark updates report.json without touching model.pdb."""
    job_id = "11111111-2222-3333-4444-555555555555"
    mgr = HomologyJobManagerV2(storage_dir=tmp_path)

    initial_report = HomologyV2ModellingReport(
        job_id=job_id,
        generated_structure_id="PM3-2C9Y-A-11111111",
        lifecycle_status=ModellingLifecycleStatus.COMPLETED,
        status_message="Completed",
        target_sequence="MEEK",
        target_length=4,
        template_pdb_id="2C9Y",
        template_chain_id="A",
        quality_metrics=StructureQualityMetrics(mean_plddt=None, sequence_identity=31.2, sequence_coverage=100.0, quality_rating="medium"),
        model_available=True,
    )
    save_job_artifacts(job_id, initial_report, _MINIMAL_PDB, None, None, storage_root=tmp_path)

    mock_quality = IndependentModelQualityReport(
        qmean=QMEANAssessmentReport(status="not_requested", status_message="Not requested", user_consent_granted=False),
        stereochemistry_and_molprobity=MolProbityAndStereochemistryReport(
            status="completed_openstructure_and_dihedrals",
            status_message="OST ok",
            phenix_molprobity_available=False,
            openstructure_stereo_available=True,
            ramachandran_evaluated_residues=2,
            ramachandran_favored_percent=100.0,
            cis_non_proline_count=1,
            cis_non_proline_residues=["GLU3 (omega=-10.3°)"],
        ),
    )
    mock_bench = StructuralAccuracyBenchmarkReport(
        status="completed",
        status_message="OST benchmark completed",
        reference_pdb_id="2C95",
        reference_resolved_auth_chain_id="A",
        tm_score=0.648,
        lddt_global=0.459,
        bb_lddt_global=0.521,
        gdt_ts=0.478,
        gdt_ha=0.318,
        ca_rmsd_angstrom=8.389,
    )

    with patch("app.routers.structures.global_homology_manager_v2", mgr), patch(
        "app.bio.structure.homology_v2.job_manager.evaluate_model_quality_and_benchmark",
        new=AsyncMock(return_value=(mock_quality, mock_bench)),
    ):
        client = TestClient(app)
        resp = client.post(
            f"/api/v1/structures/homology/v2/jobs/{job_id}/benchmark",
            json={"reference_pdb_id": "2C95", "reference_chain_id": "A", "run_qmean": False},
        )

    assert resp.status_code == 200
    body = resp.json()
    assert body["accuracy_benchmark"]["tm_score"] == 0.648
    assert body["independent_quality"]["stereochemistry_and_molprobity"]["cis_non_proline_count"] == 1

    # Persisted report.json updated and model.pdb untouched
    persisted_mgr = HomologyJobManagerV2(storage_dir=tmp_path)
    persisted = persisted_mgr.get_job_report(job_id)
    assert persisted is not None
    assert persisted.accuracy_benchmark is not None
    assert persisted.accuracy_benchmark.lddt_global == 0.459
    assert (tmp_path / job_id / "model.pdb").read_text(encoding="utf-8") == _MINIMAL_PDB


def test_assess_generated_model_separates_template_coverage_and_model_completeness():
    """Template-supported target coverage (e.g. 93.3%) and modelled target completeness (100.0%) must be kept distinct."""
    from app.bio.structure.homology_v2.quality_assessment import assess_generated_model

    assessment, metrics = assess_generated_model(
        model_pdb_text=_MINIMAL_PDB,
        target_sequence="MEEK",
        sequence_identity_percent=31.17,
        sequence_coverage_percent=93.3,
        template_id="2C9Y_A",
    )
    assert assessment.modelled_coverage_of_target_percent == 100.0
    assert metrics.template_target_coverage_percent == 93.3
    assert metrics.modelled_target_completeness_percent == 100.0
    assert metrics.sequence_coverage == 93.3
