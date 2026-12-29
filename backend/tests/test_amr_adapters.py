"""
Unit and Integration Tests for AMR Engine Adapters and Orchestrator Dispatch.
Verifies secure sandboxing, subprocess handling, raw observation capture,
hybrid local/remote execution, and fault-tolerant multi-resource orchestration.
"""

import os
import json
import pytest
from unittest.mock import AsyncMock, patch, MagicMock

from app.models_amr import (
    AMRInput,
    ResourceState,
    SourceEvidenceStatus,
    AnalysisManifest,
    RawSourceObservation,
    AMRProvenance,
    _utcnow,
)
from app.bio.amr.adapters.base import BaseAMREngineAdapter, CommandResult
from app.bio.amr.adapters.amrfinder import AMRFinderPlusAdapter
from app.bio.amr.adapters.card_rgi import CARDRGIAdapter
from app.bio.amr.adapters.resfinder import ResFinderAdapter
from app.bio.amr.adapters.megares import MEGAResAdapter
from app.bio.amr.orchestrator import AMROrchestrator


@pytest.fixture
def sample_amr_input():
    return AMRInput(
        sequence_id="test_seq_001",
        sequence_hash="a1b2c3d4e5f67890",
        input_type="nucleotide_fasta",
        contig="contig_1",
    )


@pytest.fixture
def sample_fasta_content():
    return ">test_seq_001\nATGCGATCGATCGATCGATCGATCGATCGA\n"


# ============================================================================
# 1. Base Adapter & Sandboxing Tests
# ============================================================================

@pytest.mark.asyncio
async def test_base_adapter_fasta_staging(tmp_path, sample_fasta_content):
    class DummyAdapter(BaseAMREngineAdapter):
        @property
        def resource_id(self) -> str:
            return "dummy"

        async def check_availability(self) -> ResourceState:
            return ResourceState.AVAILABLE

        async def get_version_info(self):
            return {"engine_version": "1.0"}

        async def analyze(self, input_data, parameters, sequence_content=None):
            return []

    adapter = DummyAdapter()
    sandbox = str(tmp_path)
    fasta_path = adapter.stage_fasta_file(sandbox, "seq_01", sample_fasta_content, "test.fasta")

    assert os.path.exists(fasta_path)
    with open(fasta_path, "r", encoding="utf-8") as f:
        content = f.read()
    assert "ATGCGATCG" in content


@pytest.mark.asyncio
async def test_base_adapter_execute_sandboxed_command_success(tmp_path):
    class DummyAdapter(BaseAMREngineAdapter):
        @property
        def resource_id(self) -> str:
            return "dummy"

        async def check_availability(self) -> ResourceState:
            return ResourceState.AVAILABLE

        async def get_version_info(self):
            return {}

        async def analyze(self, input_data, parameters, sequence_content=None):
            return []

    adapter = DummyAdapter()
    # Test executing a command with mock subprocess
    with patch("asyncio.create_subprocess_exec") as mock_exec:
        mock_proc = MagicMock()
        mock_proc.communicate = AsyncMock(return_value=(b"hello stdout", b""))
        mock_proc.returncode = 0
        mock_exec.return_value = mock_proc

        result = await adapter.execute_sandboxed_command(["echo", "hello"], cwd=str(tmp_path))
        assert result.exit_code == 0
        assert result.stdout == "hello stdout"
        assert not result.timed_out


# ============================================================================
# 2. AMRFinderPlus Adapter Tests
# ============================================================================

@pytest.mark.asyncio
async def test_amrfinder_availability_and_version(sample_amr_input):
    adapter = AMRFinderPlusAdapter()

    with patch("shutil.which", return_value="/usr/bin/amrfinder"), \
         patch("os.path.exists", return_value=True), \
         patch.object(adapter, "execute_sandboxed_command", return_value=CommandResult(
             command=["amrfinder", "--version"],
             command_str="amrfinder --version",
             exit_code=0,
             stdout="3.12.8\n",
             stderr="",
             duration_seconds=0.1,
         )):
        status = await adapter.check_availability()
        assert status == ResourceState.AVAILABLE
        version_info = await adapter.get_version_info()
        assert version_info["engine_version"] == "3.12.8"


@pytest.mark.asyncio
async def test_amrfinder_analyze_reported_tsv(sample_amr_input, sample_fasta_content):
    adapter = AMRFinderPlusAdapter()
    tsv_mock = (
        "Protein identifier\tContig id\tStart\tStop\tStrand\tGene symbol\tSequence name\tScope\tElement type\tElement subtype\tClass\tSubclass\tMethod\tTarget length\tReference sequence length\t% Coverage of reference sequence\t% Identity to reference sequence\tAlignment length\tAccession of closest sequence\tName of closest sequence\tHMM id\tHMM description\n"
        "NA\tcontig_1\t100\t960\t+\tblaTEM-1\tbeta-lactamase TEM-1\tcore\tAMR\tAMR\tBETA-LACTAM\tPENICILLIN\tEXACTX\t286\t286\t100.00\t100.00\t286\tNG_050145.1\tbeta-lactamase TEM-1\tNA\tNA\n"
    )

    async def mock_exec_run(cmd, cwd, timeout_seconds=None, **kwargs):
        # Create output file in sandbox
        out_file = os.path.join(cwd, "amrfinder_output.tsv")
        with open(out_file, "w", encoding="utf-8") as f:
            f.write(tsv_mock)
        return CommandResult(command=cmd, command_str=" ".join(cmd) if cmd else kwargs.get("wsl_bash_cmd", ""), exit_code=0, stdout="", stderr="", duration_seconds=0.2)

    with patch("shutil.which", return_value="/usr/bin/amrfinder"), \
         patch("os.path.exists", return_value=True), \
         patch.object(adapter, "get_version_info", return_value={"engine_version": "3.12.8", "database_version": "2024-01-31.1"}), \
         patch.object(adapter, "execute_sandboxed_command", side_effect=mock_exec_run):

        observations = await adapter.analyze(sample_amr_input, parameters={}, sequence_content=sample_fasta_content)
        assert len(observations) == 1
        obs = observations[0]
        assert obs.resource == "amrfinderplus"
        assert obs.status == SourceEvidenceStatus.REPORTED
        assert obs.raw_data["Gene symbol"] == "blaTEM-1"
        assert obs.raw_data["Class"] == "BETA-LACTAM"
        assert obs.provenance.engine_version == "3.12.8"


# ============================================================================
# 3. CARD / RGI Adapter Tests (Local & Remote API)
# ============================================================================

@pytest.mark.asyncio
async def test_card_rgi_analyze_local_cli(sample_amr_input, sample_fasta_content):
    adapter = CARDRGIAdapter()
    rgi_json_data = {
        "contig_1_1": {
            "aro_accession": "3000000",
            "aro_name": "TEM-1",
            "model_name": "blaTEM-1",
            "model_type": "protein homolog model",
            "best_identities": 100.0,
            "percentage_length": 100.0,
            "drug_class": {"penam": ["amoxicillin", "ampicillin"]},
            "resistance_mechanism": "antibiotic inactivation",
        }
    }

    async def mock_rgi_exec(cmd, cwd, timeout_seconds=None, **kwargs):
        out_file = os.path.join(cwd, "rgi_out.json")
        with open(out_file, "w", encoding="utf-8") as f:
            json.dump(rgi_json_data, f)
        return CommandResult(command=cmd, command_str=" ".join(cmd) if cmd else kwargs.get("wsl_bash_cmd", ""), exit_code=0, stdout="", stderr="", duration_seconds=0.3)

    with patch("shutil.which", return_value="/usr/bin/rgi"), \
         patch("os.path.exists", return_value=True), \
         patch.object(adapter, "get_version_info", return_value={"engine_version": "6.0.3", "database_version": "3.2.8"}), \
         patch.object(adapter, "execute_sandboxed_command", side_effect=mock_rgi_exec):

        observations = await adapter.analyze(sample_amr_input, parameters={}, sequence_content=sample_fasta_content)
        assert len(observations) == 1
        obs = observations[0]
        assert obs.resource == "card_rgi"
        assert obs.status == SourceEvidenceStatus.REPORTED
        assert obs.raw_data["aro_name"] == "TEM-1"
        assert obs.raw_data["best_identities"] == 100.0


@pytest.mark.asyncio
async def test_card_rgi_analyze_remote_api(sample_amr_input, sample_fasta_content):
    adapter = CARDRGIAdapter()

    api_response_data = {
        "results": [
            {
                "aro_accession": "3000000",
                "aro_name": "TEM-1",
                "model_name": "blaTEM-1",
                "identity": 100.0,
            }
        ]
    }

    mock_resp = MagicMock()
    mock_resp.status_code = 200
    mock_resp.text = json.dumps(api_response_data)
    mock_resp.json.return_value = api_response_data

    with patch("shutil.which", return_value=None), \
         patch("app.bio.amr.adapters.card_rgi.get_settings") as mock_settings, \
         patch("httpx.AsyncClient.post", return_value=mock_resp):

        mock_settings.return_value.RGI_BIN_PATH = "rgi"
        mock_settings.return_value.CARD_API_URL = "https://card.mcmaster.ca/api"

        observations = await adapter.analyze(sample_amr_input, parameters={}, sequence_content=sample_fasta_content)
        assert len(observations) == 1
        obs = observations[0]
        assert obs.resource == "card_rgi"
        assert obs.status == SourceEvidenceStatus.REPORTED
        assert obs.raw_data["aro_name"] == "TEM-1"
        assert obs.provenance.execution_mode == "remote_api"


# ============================================================================
# 4. ResFinder & PointFinder Adapter Tests
# ============================================================================

@pytest.mark.asyncio
async def test_resfinder_analyze_local_cli(sample_amr_input, sample_fasta_content):
    adapter = ResFinderAdapter()
    resfinder_json_data = {
        "seq_regions": {
            "region_1": {
                "name": "blaTEM-1B",
                "identity": 100.0,
                "coverage": 100.0,
                "phenotype": "Beta-lactam",
            }
        },
        "seq_variations": {
            "gyrA": [
                {
                    "ref_aa": "S",
                    "var_aa": "L",
                    "pos": 83,
                    "phenotype": "Ciprofloxacin",
                }
            ]
        }
    }

    async def mock_res_exec(cmd, cwd, timeout_seconds=None, **kwargs):
        out_dir = os.path.join(cwd, "resfinder_out")
        os.makedirs(out_dir, exist_ok=True)
        out_file = os.path.join(out_dir, "resfinder_results.json")
        with open(out_file, "w", encoding="utf-8") as f:
            json.dump(resfinder_json_data, f)
        return CommandResult(command=cmd, command_str=" ".join(cmd) if cmd else kwargs.get("wsl_bash_cmd", ""), exit_code=0, stdout="", stderr="", duration_seconds=0.2)

    with patch("shutil.which", return_value="/usr/bin/run_resfinder.py"), \
         patch("os.path.exists", return_value=True), \
         patch.object(adapter, "get_version_info", return_value={"engine_version": "4.3.2", "database_version": "2024-02"}), \
         patch.object(adapter, "execute_sandboxed_command", side_effect=mock_res_exec):

        observations = await adapter.analyze(sample_amr_input, parameters={"species": "escherichia_coli"}, sequence_content=sample_fasta_content)
        assert len(observations) == 2  # 1 acquired gene + 1 point mutation
        assert observations[0].raw_data["name"] == "blaTEM-1B"
        assert observations[1].raw_data["point_gene"] == "gyrA"
        assert observations[1].raw_data["var_aa"] == "L"


# ============================================================================
# 5. MEGARes Reference Database Adapter Tests
# ============================================================================

@pytest.mark.asyncio
async def test_megares_analyze_blastn(sample_amr_input, sample_fasta_content, tmp_path):
    adapter = MEGAResAdapter()
    db_path = str(tmp_path / "megares.fasta")
    with open(db_path, "w") as f:
        f.write(">dummy\nATGC\n")

    blast_tsv_mock = (
        "contig_1\tBetalactams|Class_A_betalactamases|TEM|TEM-1\t100.00\t861\t0\t0\t1\t861\t1\t861\t0.0\t1591\n"
    )

    async def mock_blastn_exec(cmd, cwd, timeout_seconds=None, **kwargs):
        out_file = os.path.join(cwd, "megares_hits.tsv")
        with open(out_file, "w", encoding="utf-8") as f:
            f.write(blast_tsv_mock)
        return CommandResult(command=cmd, command_str=" ".join(cmd) if cmd else kwargs.get("wsl_bash_cmd", ""), exit_code=0, stdout="", stderr="", duration_seconds=0.1)

    with patch("shutil.which", return_value="/usr/bin/blastn"), \
         patch("os.path.exists", return_value=True), \
         patch.object(adapter, "get_version_info", return_value={"engine_version": "blastn 2.14.0+", "database_version": "MEGARes_v3.0.0"}), \
         patch.object(adapter, "execute_sandboxed_command", side_effect=mock_blastn_exec):

        observations = await adapter.analyze(sample_amr_input, parameters={"megares_db_path": db_path}, sequence_content=sample_fasta_content)
        assert len(observations) == 1
        obs = observations[0]
        assert obs.resource == "megares"
        assert obs.status == SourceEvidenceStatus.REPORTED
        assert obs.raw_data["megares_class"] == "Betalactams"
        assert obs.raw_data["megares_gene"] == "TEM-1"
        assert obs.raw_data["pident"] == "100.00"


# ============================================================================
# 6. Multi-Resource Orchestrator Dispatch & Failure Isolation Tests
# ============================================================================

@pytest.mark.asyncio
async def test_orchestrator_concurrent_dispatch_and_isolation(sample_amr_input, sample_fasta_content):
    orchestrator = AMROrchestrator()

    # Mock all adapters to control execution and inject isolated failure
    mock_amrfinder = AMRFinderPlusAdapter()
    mock_card = CARDRGIAdapter()
    mock_resfinder = ResFinderAdapter()
    mock_megares = MEGAResAdapter()

    # 1. amrfinder succeeds
    mock_amrfinder.check_availability = AsyncMock(return_value=ResourceState.AVAILABLE)
    mock_amrfinder.get_version_info = AsyncMock(return_value={"engine_version": "3.12.8", "database_version": "2024-01-31.1"})
    mock_amrfinder.analyze = AsyncMock(return_value=[
        RawSourceObservation(
            observation_id="obs_amrfinder_mock",
            resource="amrfinderplus",
            raw_data={"Gene symbol": "blaTEM-1", "Class": "BETA-LACTAM"},
            raw_payload=None,
            provenance=AMRProvenance(
                source_resource="amrfinderplus",
                engine="amrfinderplus",
                timestamp=_utcnow(),
            ),
            status=SourceEvidenceStatus.REPORTED,
        )
    ])

    # 2. card fails with an exception (testing total failure isolation)
    mock_card.check_availability = AsyncMock(return_value=ResourceState.AVAILABLE)
    mock_card.get_version_info = AsyncMock(return_value={"engine_version": "6.0.3", "database_version": "3.2.8"})
    mock_card.analyze = AsyncMock(side_effect=RuntimeError("Subprocess segmentation fault"))

    # 3. resfinder is unavailable
    mock_resfinder.check_availability = AsyncMock(return_value=ResourceState.UNAVAILABLE)

    # 4. megares succeeds
    mock_megares.check_availability = AsyncMock(return_value=ResourceState.AVAILABLE)
    mock_megares.get_version_info = AsyncMock(return_value={"engine_version": "blastn 2.14.0+", "database_version": "MEGARes_v3.0.0"})
    mock_megares.analyze = AsyncMock(return_value=[
        RawSourceObservation(
            observation_id="obs_megares_mock",
            resource="megares",
            raw_data={"megares_gene": "TEM-1", "megares_class": "Betalactams"},
            raw_payload=None,
            provenance=AMRProvenance(
                source_resource="megares",
                engine="megares",
                timestamp=_utcnow(),
            ),
            status=SourceEvidenceStatus.REPORTED,
        )
    ])

    orchestrator._adapters = {
        "amrfinderplus": mock_amrfinder,
        "card_rgi": mock_card,
        "resfinder": mock_resfinder,
        "megares": mock_megares,
    }

    result = await orchestrator.analyze(
        input_data=sample_amr_input,
        sequence_content=sample_fasta_content,
        requested_resources=["amrfinderplus", "card_rgi", "resfinder", "megares"],
    )

    manifest = result["manifest"]
    assert "amrfinderplus" in manifest["completed_resources"]
    assert "megares" in manifest["completed_resources"]
    assert "card_rgi" in manifest["failed_resources"]
    assert "resfinder" in manifest["unavailable_resources"]
    assert manifest["final_status"] == ResourceState.PARTIAL
    assert len(result["raw_observations"]) >= 2  # amrfinder + megares + card error record
