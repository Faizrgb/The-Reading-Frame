import pytest
import os
import uuid
from httpx import Response, Request
from unittest.mock import AsyncMock, patch
from app.models_amr import (
    AMRInput,
    SourceEvidenceStatus,
    AnalysisManifest,
    ResourceState,
    RawSourceObservation,
    AMRProvenance,
)
from app.bio.amr.orchestrator import AMROrchestrator
from app.bio.amr.interpretation import AMRInterpretationEngine
from app.bio.amr.adapters.base import BaseAMREngineAdapter

class MockBaseAdapter(BaseAMREngineAdapter):
    def __init__(self, resource_name="amrfinder", config=None):
        self._resource_name = resource_name
        self.config = config or {}

    @property
    def resource_id(self) -> str:
        return self._resource_name

    async def check_availability(self) -> ResourceState:
        return ResourceState.AVAILABLE

    async def get_version_info(self):
        return {"engine_version": "1.0", "database_version": "1.0"}

class MockFailingAdapter(MockBaseAdapter):
    """Adapter that simulates UNAVAILABLE status"""
    async def analyze(self, input_data, parameters, sequence_content=None):
        return [RawSourceObservation(
            observation_id=f"obs_{uuid.uuid4().hex[:8]}",
            input_sequence_id=input_data.sequence_id,
            input_sequence_hash=input_data.sequence_hash,
            resource=self.resource_id,
            raw_data={"error": "Executable missing"},
            provenance=AMRProvenance(
                source_resource=self.resource_id,
                engine=self.resource_id,
                execution_mode="local_cli"
            ),
            status=SourceEvidenceStatus.UNAVAILABLE,
        )]

class MockInvalidAdapter(MockBaseAdapter):
    """Adapter that simulates FAILED status"""
    async def analyze(self, input_data, parameters, sequence_content=None):
        return [RawSourceObservation(
            observation_id=f"obs_{uuid.uuid4().hex[:8]}",
            input_sequence_id=input_data.sequence_id,
            input_sequence_hash=input_data.sequence_hash,
            resource=self.resource_id,
            raw_data={"error": "Invalid output payload"},
            provenance=AMRProvenance(
                source_resource=self.resource_id,
                engine=self.resource_id,
                execution_mode="local_cli"
            ),
            status=SourceEvidenceStatus.FAILED,
        )]

class MockNoHitAdapter(MockBaseAdapter):
    """Adapter that simulates genuine NOT_REPORTED status"""
    async def analyze(self, input_data, parameters, sequence_content=None):
        return [RawSourceObservation(
            observation_id=f"obs_{uuid.uuid4().hex[:8]}",
            input_sequence_id=input_data.sequence_id,
            input_sequence_hash=input_data.sequence_hash,
            resource=self.resource_id,
            raw_data={"message": "Successfully finished, 0 hits found"},
            provenance=AMRProvenance(
                source_resource=self.resource_id,
                engine=self.resource_id,
                execution_mode="local_cli"
            ),
            status=SourceEvidenceStatus.NOT_REPORTED,
        )]

class MockHitAdapter(MockBaseAdapter):
    """Adapter that simulates REPORTED status"""
    async def analyze(self, input_data, parameters, sequence_content=None):
        return [RawSourceObservation(
            observation_id=f"obs_{uuid.uuid4().hex[:8]}",
            input_sequence_id=input_data.sequence_id,
            input_sequence_hash=input_data.sequence_hash,
            resource=self.resource_id,
            raw_data={"gene": "blaTEM-1", "identity": 100.0, "coverage": 100.0, "antimicrobial_class": "beta-lactam"},
            provenance=AMRProvenance(
                source_resource=self.resource_id,
                engine=self.resource_id,
                execution_mode="local_cli"
            ),
            status=SourceEvidenceStatus.REPORTED,
        )]


@pytest.fixture
def base_input():
    return AMRInput(
        sequence_id="test_seq",
        sequence_hash="test_hash",
        input_type="nucleotide_fasta"
    )

@pytest.mark.asyncio
async def test_case_1_all_resources_unavailable(base_input):
    """
    CASE 1:
    All resources unavailable
    → no biological no-hit statement
    """
    orchestrator = AMROrchestrator()
    orchestrator._adapters = {
        "amrfinder": MockFailingAdapter(resource_name="amrfinder"),
        "card_rgi": MockFailingAdapter(resource_name="card_rgi"),
    }

    res = await orchestrator.analyze(base_input, requested_resources=["amrfinder", "card_rgi"])
    manifest = res["manifest"]
    interp = res["interpretation"]

    assert "amrfinder" in manifest["unavailable_resources"]
    assert "card_rgi" in manifest["unavailable_resources"]
    assert len(manifest["completed_resources"]) == 0
    assert manifest["final_status"] == "FAILED"

    assert "no biological conclusion available" in interp["simple_mode"]["headline_summary"].lower()
    assert interp["simple_mode"]["drug_classes_associated"] == []
    assert interp["simple_mode"]["total_determinants"] == 0

@pytest.mark.asyncio
async def test_case_2_genuine_no_hit(base_input):
    """
    CASE 2:
    One real resource completes with no hit
    → genuine no-hit result may be reported
    """
    orchestrator = AMROrchestrator()
    orchestrator._adapters = {
        "amrfinder": MockNoHitAdapter(resource_name="amrfinder"),
        "card_rgi": MockFailingAdapter(resource_name="card_rgi"),
    }

    res = await orchestrator.analyze(base_input, requested_resources=["amrfinder", "card_rgi"])
    manifest = res["manifest"]
    interp = res["interpretation"]

    assert "amrfinder" in manifest["completed_resources"]
    assert "card_rgi" in manifest["unavailable_resources"]
    assert len(res["reconciled_findings"]) == 0
    assert manifest["final_status"] == "PARTIAL"

    assert "no resistance-associated determinants detected" in interp["simple_mode"]["headline_summary"].lower()

@pytest.mark.asyncio
async def test_case_3_partial_analysis(base_input):
    """
    CASE 3:
    Some resources complete, others unavailable
    → PARTIAL status
    """
    orchestrator = AMROrchestrator()
    orchestrator._adapters = {
        "amrfinder": MockHitAdapter(resource_name="amrfinder"),
        "card_rgi": MockFailingAdapter(resource_name="card_rgi"),
        "resfinder": MockHitAdapter(resource_name="resfinder"),
        "megares": MockFailingAdapter(resource_name="megares"),
    }

    res = await orchestrator.analyze(base_input, requested_resources=["amrfinder", "card_rgi", "resfinder", "megares"])
    manifest = res["manifest"]

    assert len(manifest["completed_resources"]) == 2
    assert len(manifest["unavailable_resources"]) == 2
    assert "amrfinder" in manifest["completed_resources"]
    assert "resfinder" in manifest["completed_resources"]
    assert "card_rgi" in manifest["unavailable_resources"]
    assert "megares" in manifest["unavailable_resources"]
    assert manifest["final_status"] == "PARTIAL"

@pytest.mark.asyncio
async def test_case_4_adapter_task_runs_but_process_fails(base_input):
    """
    CASE 4:
    Resource adapter task runs but underlying process fails
    → NOT COMPLETED (e.g. UNAVAILABLE or FAILED)
    """
    orchestrator = AMROrchestrator()
    orchestrator._adapters = {
        "amrfinder": MockFailingAdapter(resource_name="amrfinder"),
    }

    res = await orchestrator.analyze(base_input, requested_resources=["amrfinder"])
    manifest = res["manifest"]

    assert "amrfinder" not in manifest["completed_resources"]
    assert "amrfinder" in manifest["unavailable_resources"]
    assert manifest["final_status"] == "FAILED"

@pytest.mark.asyncio
async def test_case_5_resource_produces_invalid_output(base_input):
    """
    CASE 5:
    Resource produces invalid output
    → not COMPLETED, should be FAILED
    """
    orchestrator = AMROrchestrator()
    orchestrator._adapters = {
        "megares": MockInvalidAdapter(resource_name="megares"),
    }

    res = await orchestrator.analyze(base_input, requested_resources=["megares"])
    manifest = res["manifest"]

    assert "megares" not in manifest["completed_resources"]
    assert "megares" in manifest["failed_resources"]
    assert manifest["final_status"] == "FAILED"
