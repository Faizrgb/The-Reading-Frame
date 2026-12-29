"""
Unit tests for AMR Registry and dynamic environmental discovery.
"""

import pytest
from app.bio.amr.registry import amr_registry, ResourceCapability, Registry
from app.models_amr import ResourceRole, ResourceState, AMRStatusResponse


def test_registry_registration():
    """Verify registry resource management and query filtering."""
    custom_reg = Registry()
    cap = ResourceCapability(
        resource_id="test_engine",
        display_name="Test Engine",
        role=ResourceRole.ANALYSIS_ENGINE,
        supported_input_types=["nucleotide_fasta", "protein_fasta"],
        description="A test AMR engine",
        official_doc_url="https://example.org",
    )
    custom_reg.register(cap)

    # Retrieval
    retrieved = custom_reg.get_capability("test_engine")
    assert retrieved is not None
    assert retrieved.display_name == "Test Engine"

    # Listing
    all_caps = custom_reg.list_all()
    assert len(all_caps) == 1

    # Applicable filter
    nt_caps = custom_reg.get_applicable_resources("nucleotide_fasta")
    assert len(nt_caps) == 1
    assert nt_caps[0].resource_id == "test_engine"

    gff_caps = custom_reg.get_applicable_resources("gff_fasta")
    assert len(gff_caps) == 0


def test_global_registry_populated():
    """Verify standard official AMR resources are pre-registered in global registry."""
    ids = [c.resource_id for c in amr_registry.list_all()]
    assert "amrfinderplus" in ids
    assert "card_rgi" in ids
    assert "resfinder" in ids
    assert "megares" in ids
    assert "rcsb_pdb" in ids
    assert "alphafold_db" in ids
    assert "swiss_model" in ids


@pytest.mark.asyncio
async def test_detect_system_capabilities():
    """Verify dynamic environmental discovery returns valid AMRStatusResponse."""
    status_resp = await amr_registry.detect_system_capabilities()
    assert isinstance(status_resp, AMRStatusResponse)
    assert len(status_resp.capabilities) >= 7
    assert "python_version" in status_resp.environment
    assert "database_configured" in status_resp.environment

    # Verify each capability has valid schema fields
    for cap in status_resp.capabilities:
        assert isinstance(cap.state, ResourceState)
        assert isinstance(cap.role, ResourceRole)
        assert len(cap.supported_input_types) > 0
