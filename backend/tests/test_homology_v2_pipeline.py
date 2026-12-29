"""
Comprehensive Unit, API, and Real WSL2 ProMod3 Integration Tests for Phase 4:
Homology Modeller V2 (Template Preparation, Alignment Evaluation, Quality Assessment,
Modelling Pipeline, Non-Blocking Job Manager V2, Durable Storage, and FastAPI Endpoints).
"""

from __future__ import annotations

import os
import asyncio
from pathlib import Path
from typing import Tuple
import pytest
import httpx
from httpx import ASGITransport, AsyncClient

from app.main import app
from app.bio.structure.models import (
    ModellingLifecycleStatus,
    StructureQualityMetrics,
)
from app.bio.structure.adapters import RCSBAdapter
from app.bio.structure.homology_v2 import (
    ProMod3Engine,
    HomologyV2JobSubmitRequest,
    TemplatePreparationError,
    InvalidPDBIdentifierError,
    TemplateNotFoundError,
    TemplateChainNotFoundError,
    IncompatibleAlignmentError,
    validate_pdb_id,
    validate_chain_id,
    prepare_template_structure,
    evaluate_template_alignment,
    assess_generated_model,
    HomologyModellingPipelineV2,
    HomologyJobManagerV2,
    get_safe_job_storage_dir,
    global_homology_manager_v2,
)
import app.routers.structures as structures_router


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  Local PDB Fixtures (No Live Network Calls Required)                         ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def _build_synthetic_multi_chain_pdb() -> str:
    """
    Build a realistic 12-residue 2-chain PDB fixture (Chain A: 12 aa, Chain B: 10 aa)
    with complete backbone (N, CA, C, O, CB) atoms and realistic peptide bond geometry,
    plus HOH water HETATM records to verify solvent stripping.
    """
    seq_a = [
        ("MET", 1), ("GLN", 2), ("ILE", 3), ("PHE", 4), ("VAL", 5), ("LYS", 6),
        ("THR", 7), ("LEU", 8), ("THR", 9), ("GLY", 10), ("LYS", 11), ("THR", 12),
    ]
    seq_b = [
        ("ALA", 1), ("CYS", 2), ("ASP", 3), ("GLU", 4), ("PHE", 5),
        ("GLY", 6), ("HIS", 7), ("ILE", 8), ("LYS", 9), ("LEU", 10),
    ]
    lines = [
        "HEADER    SYNTHETIC TEST STRUCTURE                23-NOV-26   1TST",
        "TITLE     MULTI-CHAIN SYNTHETIC STRUCTURE FOR HOMOLOGY V2 UNIT TESTS",
    ]
    serial = 1

    def _add_chain(res_list, chain_id, y_offset):
        nonlocal serial
        for idx, (res_name, res_num) in enumerate(res_list):
            # Place consecutive residues with realistic C(i)-N(i+1) ~ 1.34 A and CA-CA ~ 3.80 A
            base_x = idx * 3.60
            base_y = y_offset + (0.55 if idx % 2 == 1 else 0.0)
            base_z = 0.45 if idx % 3 == 1 else (-0.35 if idx % 3 == 2 else 0.0)
            atoms = [
                ("N", base_x + 0.00, base_y + 0.00, base_z + 0.00, "N"),
                ("CA", base_x + 1.45, base_y + 0.25, base_z + 0.10, "C"),
                ("C", base_x + 2.40, base_y + 0.28, base_z + 0.05, "C"),
                ("O", base_x + 2.15, base_y - 0.90, base_z + 0.05, "O"),
            ]
            if res_name != "GLY":
                atoms.append(("CB", base_x + 1.80, base_y + 1.15, base_z + 1.20, "C"))
            for a_name, x, y, z, elem in atoms:
                lines.append(
                    f"ATOM  {serial:5d}  {a_name:<3s} {res_name:3s} {chain_id}{res_num:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           {elem}"
                )
                serial += 1
        lines.append(f"TER   {serial:5d}      {res_list[-1][0]:3s} {chain_id}{res_list[-1][1]:4d}")
        serial += 1

    _add_chain(seq_a, "A", 10.0)
    _add_chain(seq_b, "B", 30.0)
    # Add crystallographic water HETATMs on chain A that must be stripped
    lines.append(f"HETATM{serial:5d}  O   HOH A 101      50.000  50.000  50.000  1.00 30.00           O")
    lines.append(f"HETATM{serial+1:5d}  O   HOH A 102      55.000  55.000  55.000  1.00 30.00           O")
    lines.append("END")
    return "\n".join(lines) + "\n"


SYNTHETIC_MULTI_CHAIN_PDB = _build_synthetic_multi_chain_pdb()
CHAIN_A_SEQ = "MQIFVKTLTGKT"
CHAIN_B_SEQ = "ACDEFGHIKL"
HUMAN_UBQ_SEQ = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"
YEAST_UBQ_SEQ = "MQIFVKTLTGKTITLEVESSDTIDNVKSKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"


@pytest.fixture
def local_1ubq_pdb() -> str:
    """Load cached 1UBQ.pdb if present on disk, otherwise fall back to synthetic PDB."""
    cache_path = os.path.join(os.path.expanduser("~"), ".cache", "rf_tests", "1ubq.pdb")
    if os.path.exists(cache_path):
        with open(cache_path, "r", encoding="utf-8") as f:
            return f.read()
    return SYNTHETIC_MULTI_CHAIN_PDB


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  1. Unit Tests — PDB Validation, Template Preparation & Chain Selection     ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def test_validate_pdb_id_rules():
    assert validate_pdb_id("1ubq") == "1UBQ"
    assert validate_pdb_id(" 11SY ") == "11SY"
    assert validate_pdb_id(None, allow_custom=True) == "CUST"
    assert validate_pdb_id("USER", allow_custom=True) == "USER"

    with pytest.raises(InvalidPDBIdentifierError):
        validate_pdb_id("")
    with pytest.raises(InvalidPDBIdentifierError):
        validate_pdb_id("https://evil.example.com/1ubq.pdb")
    with pytest.raises(InvalidPDBIdentifierError):
        validate_pdb_id("../1ubq")
    with pytest.raises(InvalidPDBIdentifierError):
        validate_pdb_id("TOOLONG")


def test_validate_chain_id_rules():
    assert validate_chain_id(None) == "A"
    assert validate_chain_id(" H ") == "H"
    with pytest.raises(TemplatePreparationError):
        validate_chain_id("A/B")


@pytest.mark.asyncio
async def test_prepare_template_from_mocked_rcsb_and_label_chain_mapping():
    """
    Verify controlled RCSB download, HOH water stripping, and label_asym_id -> auth_asym_id
    resolution when the caller requests label chain 'B' which maps to author chain 'A'.
    """
    async def handler(request: httpx.Request) -> httpx.Response:
        path = request.url.path
        if path.endswith("/download/1TST.pdb"):
            return httpx.Response(200, text=SYNTHETIC_MULTI_CHAIN_PDB)
        if path.endswith("/core/entry/1TST"):
            return httpx.Response(200, json={
                "struct": {"title": "Mocked RCSB Structure 1TST"},
                "exptl": [{"method": "X-RAY DIFFRACTION"}],
                "rcsb_entry_info": {"resolution_combined": [1.75]},
            })
        if path.endswith("/core/polymer_entity_instance/1TST/L1"):
            return httpx.Response(200, json={
                "rcsb_polymer_entity_instance_container_identifiers": {
                    "entry_id": "1TST", "entity_id": "1", "asym_id": "L1", "auth_asym_id": "B",
                }
            })
        if path.endswith("/core/polymer_entity/1TST/1"):
            return httpx.Response(200, json={
                "rcsb_polymer_entity": {"pdbx_description": "Test Chain B Protein"},
                "rcsb_entity_source_organism": [{"scientific_name": "Homo sapiens"}],
            })
        return httpx.Response(404, json={"status": 404})

    async with httpx.AsyncClient(transport=httpx.MockTransport(handler)) as client:
        # 1. Direct author chain A extraction (verify HOH waters are stripped and do not add 'X')
        prep_a = await prepare_template_structure(
            template_pdb_id="1TST",
            template_chain_id="A",
            client=client,
        )
        assert prep_a.pdb_id == "1TST"
        assert prep_a.resolved_auth_chain_id == "A"
        assert prep_a.coordinate_sequence == CHAIN_A_SEQ
        assert prep_a.coordinate_residue_count == 12
        assert "X" not in prep_a.coordinate_sequence
        assert prep_a.resolution_angstrom == 1.75
        assert prep_a.available_chains == ["A", "B"]

        # 2. Label chain 'L1' resolved to author chain 'B'
        prep_b = await prepare_template_structure(
            template_pdb_id="1TST",
            template_chain_id="L1",
            client=client,
        )
        assert prep_b.resolved_auth_chain_id == "B"
        assert prep_b.resolved_label_chain_id == "L1"
        assert prep_b.entity_id == "1"
        assert prep_b.entity_description == "Test Chain B Protein"
        assert prep_b.coordinate_sequence == CHAIN_B_SEQ

        # 3. Non-existent chain 'Z' rejected with TemplateChainNotFoundError
        with pytest.raises(TemplateChainNotFoundError):
            await prepare_template_structure(
                template_pdb_id="1TST",
                template_chain_id="Z",
                client=client,
            )

        # 4. Unknown PDB entry '9ZZZ' rejected with TemplateNotFoundError
        with pytest.raises(TemplateNotFoundError):
            await prepare_template_structure(
                template_pdb_id="9ZZZ",
                template_chain_id="A",
                client=client,
            )


@pytest.mark.asyncio
async def test_prepare_template_detects_missing_residues_and_skips_incomplete_backbones():
    """
    Verify detection of internal numbering gaps and exclusion of CA-only stub residues.
    """
    lines = []
    for line in SYNTHETIC_MULTI_CHAIN_PDB.splitlines():
        if line.startswith("ATOM") and line[21] == "A":
            res_num = int(line[22:26].strip())
            # Remove residues 5 and 6 to create an internal gap 5-6
            if res_num in (5, 6):
                continue
            # Remove N, C, O from residue 12 so it is an incomplete CA-only residue
            if res_num == 12 and line[12:16].strip() in ("N", "C", "O"):
                continue
        lines.append(line)
    gapped_pdb = "\n".join(lines) + "\n"

    prep = await prepare_template_structure(
        template_pdb_id="1TST",
        template_chain_id="A",
        template_pdb_text=gapped_pdb,
    )
    # 12 original - 2 internal gap (5,6) - 1 incomplete backbone (12) = 9 residues
    assert prep.coordinate_residue_count == 9
    assert prep.missing_residue_numbers == [5, 6]
    assert prep.unobserved_internal_gaps == ["5-6"]
    assert prep.unobserved_residue_count == 2
    assert len(prep.incomplete_backbone_residues_skipped) == 1


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  2. Unit Tests — Alignment Evaluation & Unsuitable Alignment Rejection       ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

@pytest.mark.asyncio
async def test_evaluate_template_alignment_true_coverage_and_gaps():
    prep = await prepare_template_structure(
        template_pdb_id="1TST",
        template_chain_id="A",
        template_pdb_text=SYNTHETIC_MULTI_CHAIN_PDB,
    )
    # Target has 24 residues; template chain A has 12 residues -> true target coverage must be 50.0%
    target_24 = CHAIN_A_SEQ + "AAAAAAAAAAAA"
    eval_res = evaluate_template_alignment(target_24, prep)

    assert eval_res.target_length == 24
    assert eval_res.template_coordinate_length == 12
    assert eval_res.aligned_residue_pairs == 12
    assert eval_res.target_coverage_percent == 50.0
    assert eval_res.template_coverage_percent == 100.0
    assert eval_res.coordinate_correspondence_verified is True
    assert eval_res.is_suitable is True
    assert eval_res.gap_count == 12
    assert len(eval_res.gap_distribution) >= 1


@pytest.mark.asyncio
async def test_evaluate_template_alignment_rejects_unsuitable_alignment():
    prep = await prepare_template_structure(
        template_pdb_id="1TST",
        template_chain_id="A",
        template_pdb_text=SYNTHETIC_MULTI_CHAIN_PDB,
    )
    # Completely unrelated poly-tryptophan sequence with 0 identical residues to CHAIN_A_SEQ
    unrelated_target = "WWWWWWWWWWWW"
    eval_res = evaluate_template_alignment(unrelated_target, prep)
    assert eval_res.identical_residues == 0
    assert eval_res.is_suitable is False
    assert "0 identical" in eval_res.suitability_reason


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  3. Unit Tests — Structural Quality Assessment (Biopython & Geometry)        ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def test_quality_assessment_valid_and_defective_structures():
    # 1. Extract chain A from SYNTHETIC_MULTI_CHAIN_PDB and assess
    chain_a_pdb = ProMod3Engine()._extract_chain_pdb(SYNTHETIC_MULTI_CHAIN_PDB, "A")
    assessment, metrics = assess_generated_model(
        model_pdb_text=chain_a_pdb,
        target_sequence=CHAIN_A_SEQ,
        expected_chain_id="A",
        sequence_identity_percent=100.0,
    )
    assert assessment.is_valid is True
    assert assessment.pdb_parse_success is True
    assert assessment.syntax_validation_passed is True
    assert assessment.residue_count == 12
    assert assessment.backbone_complete_residues == 12
    assert assessment.all_coordinates_finite is True
    assert assessment.sequence_correspondence_valid is True
    assert assessment.peptide_bond_breaks_count == 0
    assert assessment.mean_plddt is None
    assert metrics.mean_plddt is None

    # 2. Defective structure: artificial collinear X-axis CA-only extrusion (legacy defect)
    collinear_pdb = "\n".join([
        "ATOM      1  CA  MET A   1       3.800   0.000   0.000  1.00 30.00           C",
        "ATOM      2  CA  GLN A   2       7.600   0.000   0.000  1.00 30.00           C",
        "ATOM      3  CA  ILE A   3      11.400   0.000   0.000  1.00 30.00           C",
        "ATOM      4  CA  PHE A   4      15.200   0.000   0.000  1.00 30.00           C",
        "END",
    ]) + "\n"
    bad_assess, _ = assess_generated_model(collinear_pdb, "MQIF", "A")
    assert bad_assess.is_valid is False
    assert len(bad_assess.missing_backbone_atoms) == 4
    assert any("collinear" in d.lower() for d in bad_assess.geometric_defects)


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  4. Unit Tests — Job Manager V2, Storage Output & Path Security              ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

class _MockFastProMod3Engine(ProMod3Engine):
    """Fast mock ProMod3Engine for unit/API testing without spawning WSL subprocesses."""

    def __init__(self, should_fail: bool = False, delay_seconds: float = 0.05):
        super().__init__()
        self.should_fail = should_fail
        self.delay_seconds = delay_seconds

    def is_available(self) -> bool:
        return True

    def build_model(self, target_sequence, template_candidate, template_pdb_text):
        import time as _time
        if self.delay_seconds > 0:
            _time.sleep(self.delay_seconds)
        if self.should_fail:
            raise RuntimeError("Simulated ProMod3 internal modelling error.")
        single = self._extract_chain_pdb(template_pdb_text, template_candidate.chain_id)
        qual = StructureQualityMetrics(
            mean_plddt=None,
            sequence_identity=template_candidate.sequence_identity_percent,
            sequence_coverage=template_candidate.sequence_coverage_percent,
            experimental_method="HOMOLOGY MODEL (ProMod3 Mock)",
            quality_rating="high",
        )
        return single, qual


def test_storage_path_traversal_protection(tmp_path: Path):
    with pytest.raises(ValueError):
        get_safe_job_storage_dir("../evil_escape", storage_root=tmp_path)
    with pytest.raises(ValueError):
        get_safe_job_storage_dir("job/with/slash", storage_root=tmp_path)


@pytest.mark.asyncio
async def test_job_manager_v2_lifecycle_and_durable_storage(tmp_path: Path):
    engine = _MockFastProMod3Engine(delay_seconds=0.05)
    manager = HomologyJobManagerV2(
        engine=engine,
        storage_dir=str(tmp_path),
        max_concurrent_jobs=2,
    )

    req = HomologyV2JobSubmitRequest(
        target_sequence=CHAIN_A_SEQ,
        template_pdb_id="1TST",
        template_chain_id="A",
        template_pdb_text=SYNTHETIC_MULTI_CHAIN_PDB,
        label="Unit Test Model",
    )

    initial = await manager.submit_job(req)
    assert initial.job_id
    assert initial.lifecycle_status == ModellingLifecycleStatus.MODELING
    assert initial.model_available is False
    assert initial.sequence_identity_percent == 100.0
    assert initial.sequence_coverage_percent == 100.0

    # Wait for background completion
    final_status = await manager.wait_for_job(initial.job_id, timeout=10.0)
    assert final_status is not None
    assert final_status.lifecycle_status == ModellingLifecycleStatus.COMPLETED
    assert final_status.model_available is True
    assert final_status.progress_percent == 100
    assert final_status.structure_reference == f"homology_v2/{initial.job_id}/model.pdb"
    # Verify absolute server path is never leaked in structure_reference
    assert str(tmp_path) not in (final_status.structure_reference or "")

    # Verify durable files on disk
    job_dir = tmp_path / initial.job_id
    assert (job_dir / "model.pdb").is_file()
    assert (job_dir / "template.pdb").is_file()
    assert (job_dir / "alignment.fasta").is_file()
    assert (job_dir / "report.json").is_file()

    # Verify disk recovery if in-memory cache is cleared
    manager._statuses.clear()
    manager._reports.clear()
    manager._models.clear()

    recovered_status = manager.get_job_status(initial.job_id)
    assert recovered_status is not None
    assert recovered_status.lifecycle_status == ModellingLifecycleStatus.COMPLETED
    recovered_pdb = manager.get_job_model_pdb(initial.job_id)
    assert recovered_pdb is not None and "ATOM" in recovered_pdb


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  5. FastAPI Endpoint Tests (All 11 Required Scenarios)                       ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

@pytest.mark.asyncio
async def test_api_v2_all_11_scenarios(tmp_path: Path, monkeypatch):
    """
    Tests all 11 required API scenarios:
    1. Valid modelling request
    2. Invalid protein sequence
    3. Unknown template identifier
    4. Non-existent chain
    5. Invalid template coordinate file
    6. Job status retrieval
    7. Job not found
    8. Structure download before completion
    9. Structure download after completion
    10. Modelling failure
    11. Report retrieval
    """
    async def mock_rcsb_handler(request: httpx.Request) -> httpx.Response:
        if request.url.path.endswith("/download/1TST.pdb"):
            return httpx.Response(200, text=SYNTHETIC_MULTI_CHAIN_PDB)
        if request.url.path.endswith("/core/entry/1TST"):
            return httpx.Response(200, json={
                "struct": {"title": "Mock 1TST"},
                "exptl": [{"method": "X-RAY DIFFRACTION"}],
                "rcsb_entry_info": {"resolution_combined": [1.5]},
            })
        return httpx.Response(404, json={"status": 404})

    mock_http_client = httpx.AsyncClient(transport=httpx.MockTransport(mock_rcsb_handler))
    test_manager = HomologyJobManagerV2(
        engine=_MockFastProMod3Engine(delay_seconds=0.15),
        storage_dir=str(tmp_path),
        http_client=mock_http_client,
    )
    monkeypatch.setattr(structures_router, "global_homology_manager_v2", test_manager)

    transport = ASGITransport(app=app)
    async with AsyncClient(transport=transport, base_url="http://testserver") as client:
        # Scenario 2: Invalid protein sequence -> 422
        r_inv_seq = await client.post(
            "/api/v1/structures/homology/v2/jobs",
            json={"target_sequence": "12345$$$", "template_pdb_id": "1TST", "template_chain_id": "A"},
        )
        assert r_inv_seq.status_code == 422

        # Scenario 3a: Malformed template PDB ID -> 422
        r_bad_pdb_id = await client.post(
            "/api/v1/structures/homology/v2/jobs",
            json={"target_sequence": CHAIN_A_SEQ, "template_pdb_id": "../bad_id", "template_chain_id": "A"},
        )
        assert r_bad_pdb_id.status_code == 422

        # Scenario 3b: Unknown 4-char template PDB ID in RCSB -> 404
        r_unk_pdb = await client.post(
            "/api/v1/structures/homology/v2/jobs",
            json={"target_sequence": CHAIN_A_SEQ, "template_pdb_id": "9ZZZ", "template_chain_id": "A"},
        )
        assert r_unk_pdb.status_code == 404

        # Scenario 4: Non-existent chain -> 404
        r_no_chain = await client.post(
            "/api/v1/structures/homology/v2/jobs",
            json={"target_sequence": CHAIN_A_SEQ, "template_pdb_id": "1TST", "template_chain_id": "Z"},
        )
        assert r_no_chain.status_code == 404

        # Scenario 5: Invalid template coordinate file -> 422
        r_bad_coords = await client.post(
            "/api/v1/structures/homology/v2/jobs",
            json={
                "target_sequence": CHAIN_A_SEQ,
                "template_pdb_id": "1TST",
                "template_chain_id": "A",
                "template_pdb_text": "ATOM  malformed line without coordinates\n",
            },
        )
        assert r_bad_coords.status_code == 422

        # Scenario 7: Job not found -> 404
        r_not_found = await client.get("/api/v1/structures/homology/v2/jobs/00000000-0000-0000-0000-000000000000")
        assert r_not_found.status_code == 404

        # Scenario 1: Valid modelling request -> 202 Accepted (returns promptly while running in background)
        r_submit = await client.post(
            "/api/v1/structures/homology/v2/jobs",
            json={"target_sequence": CHAIN_A_SEQ, "template_pdb_id": "1TST", "template_chain_id": "A"},
        )
        assert r_submit.status_code == 202
        submit_data = r_submit.json()
        job_id = submit_data["job_id"]
        assert submit_data["lifecycle_status"] == "modeling"
        assert submit_data["model_available"] is False

        # Scenario 8: Structure download before completion -> 409 Conflict
        r_early_dl = await client.get(f"/api/v1/structures/homology/v2/jobs/{job_id}/structure")
        assert r_early_dl.status_code == 409

        # Wait for background job completion
        await test_manager.wait_for_job(job_id, timeout=10.0)

        # Scenario 6: Job status retrieval after completion -> 200
        r_status = await client.get(f"/api/v1/structures/homology/v2/jobs/{job_id}")
        assert r_status.status_code == 200
        status_data = r_status.json()
        assert status_data["lifecycle_status"] == "completed"
        assert status_data["model_available"] is True
        assert status_data["sequence_identity_percent"] == 100.0
        assert status_data["sequence_coverage_percent"] == 100.0

        # Scenario 9: Structure download after completion -> 200
        r_dl = await client.get(f"/api/v1/structures/homology/v2/jobs/{job_id}/structure")
        assert r_dl.status_code == 200
        assert "chemical/x-pdb" in r_dl.headers.get("content-type", "")
        assert "ATOM" in r_dl.text

        # Scenario 11: Report retrieval -> 200
        r_rep = await client.get(f"/api/v1/structures/homology/v2/jobs/{job_id}/report")
        assert r_rep.status_code == 200
        rep_data = r_rep.json()
        assert rep_data["job_id"] == job_id
        assert rep_data["structural_validation"]["is_valid"] is True
        assert rep_data["quality_metrics"]["mean_plddt"] is None

        # Scenario 10: Modelling failure handling
        fail_manager = HomologyJobManagerV2(
            engine=_MockFastProMod3Engine(should_fail=True, delay_seconds=0.01),
            storage_dir=str(tmp_path),
            http_client=mock_http_client,
        )
        monkeypatch.setattr(structures_router, "global_homology_manager_v2", fail_manager)

        r_fail_sub = await client.post(
            "/api/v1/structures/homology/v2/jobs",
            json={"target_sequence": CHAIN_A_SEQ, "template_pdb_id": "1TST", "template_chain_id": "A"},
        )
        assert r_fail_sub.status_code == 202
        fail_job_id = r_fail_sub.json()["job_id"]
        await fail_manager.wait_for_job(fail_job_id, timeout=10.0)

        r_fail_status = await client.get(f"/api/v1/structures/homology/v2/jobs/{fail_job_id}")
        assert r_fail_status.status_code == 200
        assert r_fail_status.json()["lifecycle_status"] == "failed"
        assert "Simulated ProMod3 internal modelling error" in (r_fail_status.json()["error_message"] or "")

        r_fail_dl = await client.get(f"/api/v1/structures/homology/v2/jobs/{fail_job_id}/structure")
        assert r_fail_dl.status_code == 409

    await mock_http_client.aclose()


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  6. Real WSL2 ProMod3 End-to-End FastAPI Integration Test                    ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

@pytest.mark.asyncio
async def test_real_promod3_end_to_end_fastapi_workflow(local_1ubq_pdb: str):
    """
    Real WSL2 ProMod3 integration test through FastAPI endpoints using the verified
    WSL2 environment (`~/rf_tools/env`) and local 1UBQ template coordinates.
    Models Yeast Ubiquitin (P0CG63, 3 mutations: P19S, E24D, A28S) on Human 1UBQ chain A.
    """
    real_engine = ProMod3Engine()
    if not real_engine.is_available():
        pytest.skip("Real WSL2 ProMod3 environment is not available.")

    transport = ASGITransport(app=app)
    async with AsyncClient(transport=transport, base_url="http://testserver") as client:
        # 1. Submit non-blocking job through FastAPI
        resp = await client.post(
            "/api/v1/structures/homology/v2/jobs",
            json={
                "target_sequence": YEAST_UBQ_SEQ,
                "template_pdb_id": "1UBQ",
                "template_chain_id": "A",
                "template_pdb_text": local_1ubq_pdb,
                "label": "Yeast Ubiquitin on Human 1UBQ_A (Real ProMod3 V2)",
            },
        )
        assert resp.status_code == 202
        init_payload = resp.json()
        job_id = init_payload["job_id"]
        assert init_payload["lifecycle_status"] == "modeling"
        assert init_payload["model_available"] is False
        assert init_payload["sequence_identity_percent"] == 96.05
        assert init_payload["sequence_coverage_percent"] == 100.0

        # 2. Await completion of real ProMod3 execution
        final_status = await global_homology_manager_v2.wait_for_job(job_id, timeout=120.0)
        assert final_status is not None
        assert final_status.lifecycle_status == ModellingLifecycleStatus.COMPLETED
        assert final_status.model_available is True

        # 3. Poll status via GET /api/v1/structures/homology/v2/jobs/{job_id}
        status_resp = await client.get(f"/api/v1/structures/homology/v2/jobs/{job_id}")
        assert status_resp.status_code == 200
        status_json = status_resp.json()
        assert status_json["lifecycle_status"] == "completed"
        assert status_json["model_available"] is True
        assert status_json["generated_structure_id"].startswith("PM3-1UBQ-A-")

        # 4. Download generated PDB structure via GET /api/v1/structures/homology/v2/jobs/{job_id}/structure
        dl_resp = await client.get(f"/api/v1/structures/homology/v2/jobs/{job_id}/structure")
        assert dl_resp.status_code == 200
        model_pdb = dl_resp.text
        assert "ATOM" in model_pdb
        assert "SER A  19" in model_pdb
        assert "ASP A  24" in model_pdb
        assert "SER A  28" in model_pdb

        # 5. Retrieve modelling report via GET /api/v1/structures/homology/v2/jobs/{job_id}/report
        rep_resp = await client.get(f"/api/v1/structures/homology/v2/jobs/{job_id}/report")
        assert rep_resp.status_code == 200
        rep_json = rep_resp.json()
        sv = rep_json["structural_validation"]
        assert sv["is_valid"] is True
        assert sv["residue_count"] == 76
        assert sv["backbone_complete_residues"] == 76
        assert sv["sequence_correspondence_valid"] is True
        assert sv["peptide_bond_breaks_count"] == 0
        assert sv["mean_plddt"] is None
        assert rep_json["quality_metrics"]["mean_plddt"] is None

        # 6. Verify durable storage files in backend/storage/homology_v2/{job_id}/
        job_dir = get_safe_job_storage_dir(job_id)
        assert (job_dir / "model.pdb").is_file()
        assert (job_dir / "alignment.fasta").is_file()
        assert (job_dir / "template.pdb").is_file()
        assert (job_dir / "report.json").is_file()


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  7. Hardening Tests — Route Consolidation & .gitignore Verification          ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

@pytest.mark.asyncio
async def test_canonical_v2_routes_and_absence_of_duplicate_routes():
    """
    Verify that only the canonical `/api/v1/structures/homology/v2/*` routes are registered,
    unintended duplicate `/api/v1/homology/v2/*` routes are absent, and legacy structure
    endpoints remain preserved.
    """
    registered_paths = set(app.openapi()["paths"].keys())

    # 1. Canonical V2 public API surface must exist
    canonical_v2_paths = {
        "/api/v1/structures/homology/v2/jobs",
        "/api/v1/structures/homology/v2/jobs/{job_id}",
        "/api/v1/structures/homology/v2/jobs/{job_id}/structure",
        "/api/v1/structures/homology/v2/jobs/{job_id}/report",
    }
    for path in canonical_v2_paths:
        assert path in registered_paths, f"Missing canonical V2 route: {path}"

    # 2. Duplicate /api/v1/homology/v2/* routes must NOT be registered
    duplicate_v2_paths = {
        "/api/v1/homology/v2/jobs",
        "/api/v1/homology/v2/jobs/{job_id}",
        "/api/v1/homology/v2/jobs/{job_id}/structure",
        "/api/v1/homology/v2/jobs/{job_id}/report",
    }
    for dup_path in duplicate_v2_paths:
        assert dup_path not in registered_paths, f"Duplicate route should not be mounted: {dup_path}"

    # 3. Legacy structure endpoints must remain preserved
    legacy_paths = {
        "/api/v1/structures/search",
        "/api/v1/structures/validate",
        "/api/v1/structures/homology/template-evaluate",
        "/api/v1/structures/homology/jobs",
        "/api/v1/structures/homology/jobs/{job_id}",
    }
    for leg_path in legacy_paths:
        assert leg_path in registered_paths, f"Missing legacy structure route: {leg_path}"

    # 4. Verify runtime 404 on unmounted duplicate endpoint
    transport = ASGITransport(app=app)
    async with AsyncClient(transport=transport, base_url="http://testserver") as client:
        dup_resp = await client.get("/api/v1/homology/v2/jobs/00000000-0000-0000-0000-000000000000")
        assert dup_resp.status_code == 404


def test_gitignore_excludes_storage_but_not_source_package(tmp_path: Path):
    """
    Verify `backend/.gitignore` uses root-anchored `/storage/` rules, does not contain
    a bare `homology_v2/` rule, ignores generated storage artifacts, and does NOT ignore
    `app/bio/structure/homology_v2/promod3_engine.py`.
    """
    import subprocess as _subprocess

    backend_dir = Path(__file__).resolve().parents[1]
    gitignore_path = backend_dir / ".gitignore"
    assert gitignore_path.is_file()

    raw_lines = [
        line.strip()
        for line in gitignore_path.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]

    # Bare `homology_v2/` or `homology_v2` must not be present
    assert "homology_v2/" not in raw_lines
    assert "homology_v2" not in raw_lines
    # Root-anchored storage rules must be present
    assert "/storage/" in raw_lines

    # Verify with real `git check-ignore` in an isolated temporary git repository
    git_init = _subprocess.run(["git", "init"], cwd=str(tmp_path), capture_output=True, text=True)
    if git_init.returncode == 0:
        (tmp_path / ".gitignore").write_text(
            gitignore_path.read_text(encoding="utf-8"),
            encoding="utf-8",
        )
        # Generated storage artifact -> MUST be ignored (returncode 0)
        chk_storage = _subprocess.run(
            ["git", "check-ignore", "-v", "storage/homology_v2/job123/model.pdb"],
            cwd=str(tmp_path),
            capture_output=True,
            text=True,
        )
        assert chk_storage.returncode == 0, "Generated storage files should be ignored by .gitignore"

        # Application source file -> MUST NOT be ignored (returncode 1)
        chk_source = _subprocess.run(
            ["git", "check-ignore", "-v", "app/bio/structure/homology_v2/promod3_engine.py"],
            cwd=str(tmp_path),
            capture_output=True,
            text=True,
        )
        assert chk_source.returncode == 1, (
            f"Source file was erroneously ignored by .gitignore: {chk_source.stdout}"
        )


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  8. Phase 1 Hardening Tests — Alignment Engine, Matrices & Auto Template     ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def _build_synthetic_chain_pdb_from_sequence(sequence: str, chain_id: str = "A") -> str:
    """Build a valid complete-backbone PDB string for an arbitrary 1-letter amino acid sequence."""
    from app.bio.structure.homology import AA_1_TO_3

    lines = [
        "HEADER    SYNTHETIC DOMAIN STRUCTURE              23-NOV-26   1DOM",
        "TITLE     SYNTHETIC COORDINATE FIXTURE FOR ALIGNMENT AND TEMPLATE TESTS",
    ]
    serial = 1
    for idx, aa in enumerate(sequence):
        res_num = idx + 1
        res_name = AA_1_TO_3.get(aa, "ALA")
        base_x = idx * 3.60
        base_y = 0.55 if idx % 2 == 1 else 0.0
        base_z = 0.45 if idx % 3 == 1 else (-0.35 if idx % 3 == 2 else 0.0)
        atoms = [
            ("N", base_x + 0.00, base_y + 0.00, base_z + 0.00, "N"),
            ("CA", base_x + 1.45, base_y + 0.25, base_z + 0.10, "C"),
            ("C", base_x + 2.40, base_y + 0.28, base_z + 0.05, "C"),
            ("O", base_x + 2.15, base_y - 0.90, base_z + 0.05, "O"),
        ]
        if res_name != "GLY":
            atoms.append(("CB", base_x + 1.80, base_y + 1.15, base_z + 1.20, "C"))
        for a_name, x, y, z, elem in atoms:
            lines.append(
                f"ATOM  {serial:5d}  {a_name:<3s} {res_name:3s} {chain_id}{res_num:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           {elem}"
            )
            serial += 1
    lines.append(f"TER   {serial:5d}      {AA_1_TO_3.get(sequence[-1], 'ALA'):3s} {chain_id}{len(sequence):4d}")
    lines.append("END")
    return "\n".join(lines) + "\n"


@pytest.mark.asyncio
async def test_all_four_substitution_matrices_and_parameter_validation():
    """
    Verify BLOSUM45, BLOSUM62, BLOSUM80, and PAM250 are supported using Biopython's
    native matrices, and invalid matrix names, modes, or gap penalties are rejected.
    """
    prep = await prepare_template_structure(
        template_pdb_id="1TST",
        template_chain_id="A",
        template_pdb_text=SYNTHETIC_MULTI_CHAIN_PDB,
    )
    # Divergent target with conservative substitutions relative to CHAIN_A_SEQ ("MQIFVKTLTGKT")
    divergent_target = "LQIFIRSLSGKT"

    scores_by_matrix = {}
    for matrix_name in ("BLOSUM45", "BLOSUM62", "BLOSUM80", "PAM250"):
        ev = evaluate_template_alignment(
            target_sequence=divergent_target,
            template_prep=prep,
            substitution_matrix=matrix_name.lower(),  # verify case-insensitive normalization
            alignment_mode="global",
            gap_open_penalty=-11.0,
            gap_extend_penalty=-1.0,
        )
        assert ev.substitution_matrix == matrix_name
        assert ev.alignment_mode == "global"
        assert ev.free_terminal_gaps == "none"
        assert ev.gap_open_penalty == -11.0
        assert ev.gap_extend_penalty == -1.0
        assert ev.aligned_residue_pairs == 12
        assert ev.target_coverage_percent == 100.0
        assert ev.template_coverage_percent == 100.0
        assert ev.identical_residues == 7
        assert ev.global_identity_percent == round(7 / 12 * 100.0, 2)
        assert ev.aligned_identity_percent == round(7 / 12 * 100.0, 2)
        assert ev.similar_residues >= 11
        scores_by_matrix[matrix_name] = ev.alignment_score

    # Different Biopython matrices produce distinct raw alignment scores
    assert len(set(scores_by_matrix.values())) >= 3

    # Invalid substitution matrix
    with pytest.raises(ValueError, match="Unsupported substitution matrix"):
        evaluate_template_alignment(divergent_target, prep, substitution_matrix="BLOSUM99")

    # Invalid alignment mode
    with pytest.raises(ValueError, match="Unsupported alignment mode"):
        evaluate_template_alignment(divergent_target, prep, alignment_mode="smith_waterman")

    # Invalid gap penalties (positive or open > extend)
    with pytest.raises(ValueError, match="strictly negative"):
        evaluate_template_alignment(divergent_target, prep, gap_open_penalty=5.0)
    with pytest.raises(ValueError, match="less than or equal"):
        evaluate_template_alignment(divergent_target, prep, gap_open_penalty=-0.5, gap_extend_penalty=-5.0)

    # Conflicting global mode + free_terminal_gaps
    with pytest.raises(ValueError, match="cannot be enabled when alignment_mode='global'"):
        evaluate_template_alignment(divergent_target, prep, alignment_mode="global", free_terminal_gaps="target")

    # Invalid semi_global mode with free_terminal_gaps='none'
    with pytest.raises(ValueError, match="requires free_terminal_gaps"):
        evaluate_template_alignment(divergent_target, prep, alignment_mode="semi_global", free_terminal_gaps="none")


@pytest.mark.asyncio
async def test_partial_domain_76aa_in_200aa_target_semi_global_vs_global():
    """
    Verify that a 76-residue template domain (Ubiquitin) aligns as a single contiguous
    domain to its exact region (positions 61..136) inside a 200-residue target without
    artificial scattered terminal matches when semi-global alignment with unpenalised
    target overhangs is used, and test directional terminal-gap handling ('target' vs 'template').
    """
    ubq_76_pdb = _build_synthetic_chain_pdb_from_sequence(HUMAN_UBQ_SEQ, chain_id="A")
    prep_76 = await prepare_template_structure(
        template_pdb_id="1UBQ",
        template_chain_id="A",
        template_pdb_text=ubq_76_pdb,
    )
    assert prep_76.coordinate_residue_count == 76

    # 200-residue target: 60 N-terminal Ala + 76-aa Ubiquitin domain (61..136) + 64 C-terminal Gly
    target_200 = ("A" * 60) + HUMAN_UBQ_SEQ + ("G" * 64)
    assert len(target_200) == 200

    # 1. Global alignment tears the C-terminal 'GG' of Ubiquitin across the 64-Gly tail to avoid end-gap open penalty
    global_eval = evaluate_template_alignment(
        target_sequence=target_200,
        template_prep=prep_76,
        alignment_mode="global",
    )
    assert global_eval.target_end == 200  # Artificially scattered match to position 200!
    global_internal_gaps = [g for g in global_eval.gap_distribution if not g.is_terminal]
    assert len(global_internal_gaps) >= 1  # Artificial 64-aa internal gap created

    # 2. Semi-global alignment with free_terminal_gaps='target' (or default / 'auto') keeps the 76-aa domain intact!
    semi_eval = evaluate_template_alignment(
        target_sequence=target_200,
        template_prep=prep_76,
        alignment_mode="semi_global",
        free_terminal_gaps="target",
    )
    assert semi_eval.alignment_mode == "semi_global"
    assert semi_eval.free_terminal_gaps == "target"
    assert semi_eval.target_start == 61
    assert semi_eval.target_end == 136
    assert semi_eval.template_start == 1
    assert semi_eval.template_end == 76
    assert semi_eval.aligned_residue_pairs == 76
    assert semi_eval.identical_residues == 76
    assert semi_eval.aligned_identity_percent == 100.0
    assert semi_eval.global_identity_percent == 38.0  # 76 / 200
    assert semi_eval.target_coverage_percent == 38.0  # 76 / 200
    assert semi_eval.template_coverage_percent == 100.0  # 76 / 76
    assert semi_eval.alignment_length == 200
    assert semi_eval.gap_count == 124  # 60 N-term + 64 C-term
    assert semi_eval.gap_segments_count == 2
    assert all(g.is_terminal for g in semi_eval.gap_distribution)
    assert [g.length for g in semi_eval.gap_distribution] == [60, 64]

    # 3. Directional check: short 76-aa target aligned against a long 200-aa template using free_terminal_gaps='template'
    tpl_200_pdb = _build_synthetic_chain_pdb_from_sequence(target_200, chain_id="A")
    prep_200 = await prepare_template_structure(
        template_pdb_id="2BIG",
        template_chain_id="A",
        template_pdb_text=tpl_200_pdb,
    )
    rev_semi_eval = evaluate_template_alignment(
        target_sequence=HUMAN_UBQ_SEQ,
        template_prep=prep_200,
        alignment_mode="semi_global",
        free_terminal_gaps="template",
    )
    assert rev_semi_eval.free_terminal_gaps == "template"
    assert rev_semi_eval.target_start == 1
    assert rev_semi_eval.target_end == 76
    assert rev_semi_eval.template_start == 61
    assert rev_semi_eval.template_end == 136
    assert rev_semi_eval.target_coverage_percent == 100.0
    assert rev_semi_eval.template_coverage_percent == 38.0
    assert rev_semi_eval.aligned_identity_percent == 100.0
    assert all(g.is_terminal for g in rev_semi_eval.gap_distribution)

    # Verify 'auto' directional policy resolves to 'template' when template (200) > target (76)
    auto_rev_eval = evaluate_template_alignment(
        target_sequence=HUMAN_UBQ_SEQ,
        template_prep=prep_200,
        alignment_mode="semi_global",
        free_terminal_gaps="auto",
    )
    assert auto_rev_eval.free_terminal_gaps == "template"
    assert auto_rev_eval.template_start == 61
    assert auto_rev_eval.template_end == 136


@pytest.mark.asyncio
async def test_automatic_rcsb_template_selection_ranking_and_report(tmp_path: Path, monkeypatch):
    """
    Verify automatic template selection (`auto_select_template=True`):
    1. Searches RCSB by target sequence.
    2. Resolves author/label chains across multiple candidates.
    3. Evaluates each candidate with the requested alignment configuration.
    4. Ranks candidates transparently and selects the highest-scoring suitable candidate
       (preferring complete 100% coverage 1.5 Å template over partial/lower-identity template).
    5. Records all evaluated candidates, their scores, rankings, and selection reason in the report.
    6. Rejects job when all candidates fail minimum suitability checks.
    """
    # Candidate 1 (1LOW): partial 6-residue match (50% coverage, 3.6 Å resolution)
    pdb_1low = _build_synthetic_chain_pdb_from_sequence(CHAIN_A_SEQ[:6], chain_id="A")
    # Candidate 2 (1BST): full 12-residue match on author chain B (resolved from label chain L2, 1.4 Å resolution)
    pdb_1bst = _build_synthetic_chain_pdb_from_sequence(CHAIN_A_SEQ, chain_id="B")

    async def mock_auto_rcsb_handler(request: httpx.Request) -> httpx.Response:
        path = request.url.path
        if path.endswith("/rcsbsearch/v2/query"):
            # Return 1LOW first in search order and 1BST second to prove re-ranking selects 1BST
            return httpx.Response(200, json={
                "result_set": [
                    {
                        "identifier": "1LOW_1",
                        "services": [{"nodes": [{"match_context": [{"sequence_identity": 1.0, "bitscore": 50.0}]}]}],
                    },
                    {
                        "identifier": "1BST_1",
                        "services": [{"nodes": [{"match_context": [{"sequence_identity": 1.0, "bitscore": 95.0}]}]}],
                    },
                ]
            })
        if path.endswith("/core/entry/1LOW"):
            return httpx.Response(200, json={
                "struct": {"title": "Low Coverage Partial Template"},
                "exptl": [{"method": "X-RAY DIFFRACTION"}],
                "rcsb_entry_info": {"resolution_combined": [3.6]},
            })
        if path.endswith("/core/polymer_entity/1LOW/1"):
            return httpx.Response(200, json={
                "rcsb_polymer_entity": {"pdbx_description": "Partial Chain"},
                "rcsb_polymer_entity_container_identifiers": {"asym_ids": ["A"], "auth_asym_ids": ["A"]},
            })
        if path.endswith("/core/polymer_entity_instance/1LOW/A"):
            return httpx.Response(200, json={
                "rcsb_polymer_entity_instance_container_identifiers": {
                    "entry_id": "1LOW", "entity_id": "1", "asym_id": "A", "auth_asym_id": "A",
                }
            })
        if path.endswith("/download/1LOW.pdb"):
            return httpx.Response(200, text=pdb_1low)

        if path.endswith("/core/entry/1BST"):
            return httpx.Response(200, json={
                "struct": {"title": "High Resolution Complete Template"},
                "exptl": [{"method": "X-RAY DIFFRACTION"}],
                "rcsb_entry_info": {"resolution_combined": [1.4]},
            })
        if path.endswith("/core/polymer_entity/1BST/1"):
            return httpx.Response(200, json={
                "rcsb_polymer_entity": {"pdbx_description": "Full Match Chain B"},
                "rcsb_polymer_entity_container_identifiers": {"asym_ids": ["L2"], "auth_asym_ids": ["B"]},
            })
        if path.endswith("/core/polymer_entity_instance/1BST/L2"):
            return httpx.Response(200, json={
                "rcsb_polymer_entity_instance_container_identifiers": {
                    "entry_id": "1BST", "entity_id": "1", "asym_id": "L2", "auth_asym_id": "B",
                }
            })
        if path.endswith("/download/1BST.pdb"):
            return httpx.Response(200, text=pdb_1bst)

        return httpx.Response(404, json={"status": 404})

    mock_client = httpx.AsyncClient(transport=httpx.MockTransport(mock_auto_rcsb_handler))
    test_manager = HomologyJobManagerV2(
        engine=_MockFastProMod3Engine(delay_seconds=0.02),
        storage_dir=str(tmp_path),
        http_client=mock_client,
    )
    monkeypatch.setattr(structures_router, "global_homology_manager_v2", test_manager)

    transport = ASGITransport(app=app)
    async with AsyncClient(transport=transport, base_url="http://testserver") as api_client:
        # 1. Submit job with auto_select_template=True and no manual template_pdb_id
        r_auto = await api_client.post(
            "/api/v1/structures/homology/v2/jobs",
            json={
                "target_sequence": CHAIN_A_SEQ,
                "auto_select_template": True,
                "max_template_candidates": 5,
                "substitution_matrix": "BLOSUM80",
                "alignment_mode": "semi_global",
                "free_terminal_gaps": "target",
            },
        )
        assert r_auto.status_code == 202
        init_data = r_auto.json()
        job_id = init_data["job_id"]
        assert init_data["selection_mode"] == "auto_rcsb"
        assert init_data["selected_template"] == "1BST_B"
        assert init_data["template_pdb_id"] == "1BST"
        assert init_data["template_chain_id"] == "B"
        assert len(init_data["evaluated_candidates"]) == 2
        assert init_data["evaluated_candidates"][0]["template_id"] == "1BST_B"
        assert init_data["evaluated_candidates"][0]["rank"] == 1
        assert init_data["evaluated_candidates"][0]["selected"] is True
        assert init_data["evaluated_candidates"][1]["template_id"] == "1LOW_A"
        assert init_data["evaluated_candidates"][1]["rank"] == 2
        assert init_data["evaluated_candidates"][1]["selected"] is False

        await test_manager.wait_for_job(job_id, timeout=10.0)

        # 2. Verify full report records evaluated candidates, scores, and selection reason
        r_rep = await api_client.get(f"/api/v1/structures/homology/v2/jobs/{job_id}/report")
        assert r_rep.status_code == 200
        rep = r_rep.json()
        assert rep["selection_mode"] == "auto_rcsb"
        assert "Automatically selected 1BST_B" in rep["selection_reason"]
        assert len(rep["evaluated_candidates"]) == 2
        assert rep["alignment_evaluation"]["substitution_matrix"] == "BLOSUM80"
        assert rep["alignment_evaluation"]["alignment_mode"] == "semi_global"

        # 3. Verify rejection (HTTP 422) when all automatic candidates fail minimum suitability checks
        r_unsuitable = await api_client.post(
            "/api/v1/structures/homology/v2/jobs",
            json={
                "target_sequence": "WWWWWWWWWWWW",  # 0 identical residues to both 1LOW and 1BEST
                "auto_select_template": True,
            },
        )
        assert r_unsuitable.status_code == 422
        assert "none met minimum suitability criteria" in r_unsuitable.json()["detail"]

    await mock_client.aclose()


