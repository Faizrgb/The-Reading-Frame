"""
Phase 7 Test Suite: Structural AMR Resolution & 3D Mapping.
Verifies 4-tier structural hierarchy resolution (RCSB PDB → AlphaFold DB →
SWISS-MODEL → Fallback), sequence-to-structure alignment, mutation coordinate
mapping, and graceful degradation when structures are unavailable.
"""

import pytest
import httpx
from unittest.mock import AsyncMock, patch
from app.models_amr import AMRStructural, StructureType, AMRMutation, MutationState
from app.bio.amr.structural_resolver import AMRStructuralResolver, amr_structural_resolver


@pytest.fixture
def resolver():
    return AMRStructuralResolver()


@pytest.fixture
def sample_mutations():
    """Sample AMR mutations for structural mapping."""
    return [
        AMRMutation(
            target="gyrA",
            protein_position=83,
            amino_acid_ref="S",
            amino_acid_alt="L",
            mutation_notation="S83L",
            mutation_type="SUBSTITUTION",
            screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
        ),
        AMRMutation(
            target="gyrA",
            protein_position=87,
            amino_acid_ref="D",
            amino_acid_alt="N",
            mutation_notation="D87N",
            mutation_type="SUBSTITUTION",
            screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
        ),
    ]


# ============================================================================
# 1. Tier 1: RCSB PDB Query Tests
# ============================================================================

@pytest.mark.asyncio
async def test_query_rcsb_pdb_success(resolver):
    """Test successful RCSB PDB experimental structure retrieval."""
    mock_pdb_response = {
        "exptl": [{"method": "X-RAY DIFFRACTION"}],
        "rcsb_entry_info": {
            "resolution_combined": [1.85]
        },
        "rcsb_accession_info": {
            "deposit_date": "2020-05-15"
        }
    }

    mock_client = AsyncMock(spec=httpx.AsyncClient)
    mock_response = AsyncMock()
    mock_response.status_code = 200
    mock_response.json = lambda: mock_pdb_response
    mock_client.get.return_value = mock_response

    result = await resolver.query_rcsb_pdb(pdb_id="1JLJ", client=mock_client)

    assert result is not None
    assert result["structure_id"] == "1JLJ"
    assert result["source"] == "rcsb_pdb"
    assert result["state"] == StructureType.EXPERIMENTAL_STRUCTURE
    assert result["experimental_method"] == "X-RAY DIFFRACTION"
    assert result["resolution"] == 1.85
    assert result["quality_metrics"]["deposition_date"] == "2020-05-15"


@pytest.mark.asyncio
async def test_query_rcsb_pdb_not_found(resolver):
    """Test RCSB PDB query with non-existent PDB ID."""
    mock_client = AsyncMock(spec=httpx.AsyncClient)
    mock_response = AsyncMock()
    mock_response.status_code = 404
    mock_client.get.return_value = mock_response

    result = await resolver.query_rcsb_pdb(pdb_id="XXXX", client=mock_client)

    assert result is None


# ============================================================================
# 2. Tier 2: AlphaFold DB Query Tests
# ============================================================================

@pytest.mark.asyncio
async def test_query_alphafold_db_success(resolver):
    """Test successful AlphaFold DB computed model retrieval."""
    mock_af_response = [
        {
            "entryId": "AF-P0AE67-F1",
            "globalMetricValue": 92.5,
            "pdbUrl": "https://alphafold.ebi.ac.uk/files/AF-P0AE67-F1-model_v4.pdb",
            "cifUrl": "https://alphafold.ebi.ac.uk/files/AF-P0AE67-F1-model_v4.cif",
        }
    ]

    mock_client = AsyncMock(spec=httpx.AsyncClient)
    mock_response = AsyncMock()
    mock_response.status_code = 200
    mock_response.json = lambda: mock_af_response
    mock_client.get.return_value = mock_response

    result = await resolver.query_alphafold_db(uniprot_accession="P0AE67", client=mock_client)

    assert result is not None
    assert result["structure_id"] == "AF-P0AE67-F1"
    assert result["source"] == "alphafold_db"
    assert result["state"] == StructureType.TRUSTED_COMPUTED_MODEL
    assert result["experimental_method"] == "COMPUTATIONAL ALPHAFOLD2"
    assert result["quality_metrics"]["mean_plddt"] == 92.5
    assert "pdb" in result["quality_metrics"]["pdb_url"]


@pytest.mark.asyncio
async def test_query_alphafold_db_not_found(resolver):
    """Test AlphaFold DB query with uniprot accession not in database."""
    mock_client = AsyncMock(spec=httpx.AsyncClient)
    mock_response = AsyncMock()
    mock_response.status_code = 404
    mock_client.get.return_value = mock_response

    result = await resolver.query_alphafold_db(uniprot_accession="INVALID", client=mock_client)

    assert result is None


# ============================================================================
# 3. Tier 3: SWISS-MODEL Query Tests
# ============================================================================

@pytest.mark.asyncio
async def test_query_swiss_model_success(resolver):
    """Test successful SWISS-MODEL homology model retrieval."""
    mock_sm_response = {
        "result": {
            "structures": [
                {
                    "coordinates": "https://swissmodel.expasy.org/repository/uniprot/P0AE67.pdb",
                    "qmean": 0.75,
                    "identity": 0.88,
                    "coverage": 0.95,
                    "template": "1jlj.1.A"
                }
            ]
        }
    }

    mock_client = AsyncMock(spec=httpx.AsyncClient)
    mock_response = AsyncMock()
    mock_response.status_code = 200
    mock_response.json = lambda: mock_sm_response
    mock_client.get.return_value = mock_response

    result = await resolver.query_swiss_model(uniprot_accession="P0AE67", client=mock_client)

    assert result is not None
    assert result["structure_id"] == "P0AE67.pdb"
    assert result["source"] == "swiss_model"
    assert result["state"] == StructureType.TRUSTED_HOMOLOGY_MODEL
    assert result["experimental_method"] == "HOMOLOGY MODELLING (SWISS-MODEL)"
    assert result["quality_metrics"]["qmean"] == 0.75
    assert result["identity"] == 0.88
    assert result["coverage"] == 0.95
    assert result["template"] == "1jlj.1.A"


@pytest.mark.asyncio
async def test_query_swiss_model_no_structures(resolver):
    """Test SWISS-MODEL query when no homology models are available."""
    mock_sm_response = {"result": {"structures": []}}

    mock_client = AsyncMock(spec=httpx.AsyncClient)
    mock_response = AsyncMock()
    mock_response.status_code = 200
    mock_response.json = lambda: mock_sm_response
    mock_client.get.return_value = mock_response

    result = await resolver.query_swiss_model(uniprot_accession="P0AE67", client=mock_client)

    assert result is None


# ============================================================================
# 4. Hierarchical Resolution Tests
# ============================================================================

@pytest.mark.asyncio
async def test_resolve_structure_tier1_pdb_priority(resolver, sample_mutations):
    """Test that Tier 1 (RCSB PDB) takes precedence when PDB ID is provided."""
    with patch.object(resolver, 'query_rcsb_pdb') as mock_pdb:
        mock_pdb.return_value = {
            "structure_id": "1JLJ",
            "source": "rcsb_pdb",
            "state": StructureType.EXPERIMENTAL_STRUCTURE,
            "experimental_method": "X-RAY DIFFRACTION",
            "resolution": 1.85,
            "quality_metrics": {}
        }

        result = await resolver.resolve_structure(
            pdb_id="1JLJ",
            uniprot_accession="P0AE67",
            mutations=sample_mutations
        )

        assert result.structure_id == "1JLJ"
        assert result.state == StructureType.EXPERIMENTAL_STRUCTURE
        assert result.source == "rcsb_pdb"
        assert len(result.mutation_mapping) == 2
        assert "S83L" in result.mutation_mapping


@pytest.mark.asyncio
async def test_resolve_structure_tier2_alphafold_fallback(resolver, sample_mutations):
    """Test Tier 2 (AlphaFold) fallback when PDB is unavailable."""
    with patch.object(resolver, 'query_rcsb_pdb') as mock_pdb, \
         patch.object(resolver, 'query_alphafold_db') as mock_af:

        mock_pdb.return_value = None
        mock_af.return_value = {
            "structure_id": "AF-P0AE67-F1",
            "source": "alphafold_db",
            "state": StructureType.TRUSTED_COMPUTED_MODEL,
            "experimental_method": "COMPUTATIONAL ALPHAFOLD2",
            "quality_metrics": {"mean_plddt": 92.5}
        }

        result = await resolver.resolve_structure(
            uniprot_accession="P0AE67",
            mutations=sample_mutations
        )

        assert result.structure_id == "AF-P0AE67-F1"
        assert result.state == StructureType.TRUSTED_COMPUTED_MODEL
        assert result.source == "alphafold_db"


@pytest.mark.asyncio
async def test_resolve_structure_tier3_swissmodel_fallback(resolver, sample_mutations):
    """Test Tier 3 (SWISS-MODEL) fallback when PDB and AlphaFold are unavailable."""
    with patch.object(resolver, 'query_rcsb_pdb') as mock_pdb, \
         patch.object(resolver, 'query_alphafold_db') as mock_af, \
         patch.object(resolver, 'query_swiss_model') as mock_sm:

        mock_pdb.return_value = None
        mock_af.return_value = None
        mock_sm.return_value = {
            "structure_id": "SM-P0AE67",
            "source": "swiss_model",
            "state": StructureType.TRUSTED_HOMOLOGY_MODEL,
            "experimental_method": "HOMOLOGY MODELLING (SWISS-MODEL)",
            "identity": 0.88,
            "coverage": 0.95,
            "quality_metrics": {"qmean": 0.75}
        }

        result = await resolver.resolve_structure(
            uniprot_accession="P0AE67",
            mutations=sample_mutations
        )

        assert result.structure_id == "SM-P0AE67"
        assert result.state == StructureType.TRUSTED_HOMOLOGY_MODEL
        assert result.source == "swiss_model"


@pytest.mark.asyncio
async def test_resolve_structure_tier4_no_structure_available(resolver, sample_mutations):
    """Test Tier 4 graceful fallback when no structures are available from any source."""
    with patch.object(resolver, 'query_rcsb_pdb') as mock_pdb, \
         patch.object(resolver, 'query_alphafold_db') as mock_af, \
         patch.object(resolver, 'query_swiss_model') as mock_sm:

        mock_pdb.return_value = None
        mock_af.return_value = None
        mock_sm.return_value = None

        result = await resolver.resolve_structure(
            uniprot_accession="P0AE67",
            mutations=sample_mutations
        )

        assert result.structure_id is None
        assert result.state == StructureType.NO_SUITABLE_STRUCTURE
        assert result.source == "none"
        assert "No suitable experimental, AlphaFold, or homology structure resolved" in result.mapping
        assert len(result.mutation_mapping) == 2
        assert all(m["structural_position"] is None for m in result.mutation_mapping.values())
        assert all(m["status"] == "NO_STRUCTURE_AVAILABLE" for m in result.mutation_mapping.values())


# ============================================================================
# 5. Mutation Coordinate Mapping Tests
# ============================================================================

def test_map_mutation_to_structure_basic(resolver):
    """Test basic mutation coordinate mapping from sequence to structural positions."""
    mutation = AMRMutation(
        target="gyrA",
        protein_position=83,
        amino_acid_ref="S",
        amino_acid_alt="L",
        mutation_notation="S83L",
        mutation_type="SUBSTITUTION",
        screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
    )

    structure_info = {
        "structure_id": "1JLJ",
        "source": "rcsb_pdb",
    }

    mapping = resolver.map_mutation_to_structure(
        mutation=mutation,
        structure_info=structure_info,
        structural_offset=0,
        chain="A"
    )

    assert mapping["mutation_notation"] == "S83L"
    assert mapping["target"] == "gyrA"
    assert mapping["sequence_position"] == 83
    assert mapping["structural_position"] == 83
    assert mapping["chain"] == "A"
    assert mapping["amino_acid_ref"] == "S"
    assert mapping["amino_acid_alt"] == "L"
    assert mapping["structure_id"] == "1JLJ"
    assert mapping["source"] == "rcsb_pdb"


def test_map_mutation_to_structure_with_offset(resolver):
    """Test mutation coordinate mapping with structural offset (e.g. signal peptide cleavage)."""
    mutation = AMRMutation(
        target="ampC",
        protein_position=100,
        amino_acid_ref="E",
        amino_acid_alt="K",
        mutation_notation="E100K",
        mutation_type="SUBSTITUTION",
        screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
    )

    structure_info = {
        "structure_id": "1KE4",
        "source": "rcsb_pdb",
    }

    # Signal peptide of 23 residues cleaved from structural coordinates
    mapping = resolver.map_mutation_to_structure(
        mutation=mutation,
        structure_info=structure_info,
        structural_offset=-23,
        chain="A"
    )

    assert mapping["sequence_position"] == 100
    assert mapping["structural_position"] == 77  # 100 - 23


def test_map_mutation_to_structure_no_position(resolver):
    """Test mutation mapping when protein position is unavailable."""
    mutation = AMRMutation(
        target="unknown",
        protein_position=None,
        mutation_notation="NOT_PROVIDED",
        mutation_type="SUBSTITUTION",
        screening_state=MutationState.AMBIGUOUS,
    )

    structure_info = {"structure_id": "TEST", "source": "test"}

    mapping = resolver.map_mutation_to_structure(
        mutation=mutation,
        structure_info=structure_info,
    )

    assert mapping["sequence_position"] is None
    assert mapping["structural_position"] is None


# ============================================================================
# 6. End-to-End Integration Tests
# ============================================================================

@pytest.mark.asyncio
async def test_e2e_structure_resolution_with_mutations(resolver):
    """End-to-end test: resolve structure and map multiple mutations."""
    mutations = [
        AMRMutation(
            target="gyrA",
            protein_position=83,
            amino_acid_ref="S",
            amino_acid_alt="L",
            mutation_notation="S83L",
            mutation_type="SUBSTITUTION",
            screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
        ),
        AMRMutation(
            target="gyrA",
            protein_position=87,
            amino_acid_ref="D",
            amino_acid_alt="N",
            mutation_notation="D87N",
            mutation_type="SUBSTITUTION",
            screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
        ),
    ]

    with patch.object(resolver, 'query_rcsb_pdb') as mock_pdb:
        mock_pdb.return_value = {
            "structure_id": "1JLJ",
            "source": "rcsb_pdb",
            "state": StructureType.EXPERIMENTAL_STRUCTURE,
            "experimental_method": "X-RAY DIFFRACTION",
            "resolution": 1.85,
            "quality_metrics": {}
        }

        result = await resolver.resolve_structure(
            pdb_id="1JLJ",
            mutations=mutations
        )

        assert result.structure_id == "1JLJ"
        assert result.state == StructureType.EXPERIMENTAL_STRUCTURE
        assert result.resolution == 1.85

        assert len(result.mutation_mapping) == 2
        assert "S83L" in result.mutation_mapping
        assert "D87N" in result.mutation_mapping

        s83l_map = result.mutation_mapping["S83L"]
        assert s83l_map["sequence_position"] == 83
        assert s83l_map["structural_position"] == 83
        assert s83l_map["amino_acid_ref"] == "S"
        assert s83l_map["amino_acid_alt"] == "L"
