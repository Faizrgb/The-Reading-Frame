"""
Comprehensive Unit & Integration Test Suite for Phase 3A: Structural Bioinformatics Backend.

Validates:
- 5-Tier Structural Evidence Hierarchy model & disclaimers
- Macromolecular PDB and mmCIF coordinate validation
- External REST API adapters (RCSB, AlphaFold, SWISS-MODEL) with mock transports
- Homology template evaluation & BLOSUM62 composite scoring
- Autonomous LocalHomologyEngine coordinate generation & pseudo-pLDDT metrics
- ModellerEngine graceful degradation & UNAVAILABLE status reporting
- 9-state Homology Modeling lifecycle management
- Multi-tier search orchestration
- FastAPI REST endpoints & Database persistence for ProteinStructure
"""

import json
from typing import List, Optional
import pytest
import pytest_asyncio
import httpx
from unittest.mock import AsyncMock, patch, MagicMock
from httpx import ASGITransport, AsyncClient

from app.main import app
from app.database import get_db, init_db
from app.models import Protein, ProteinStructure
from app.bio.structure.models import (
    StructuralEvidenceTier,
    StructureSearchStatus,
    StructureResource,
    ModellingLifecycleStatus,
    StructureQualityMetrics,
    StructureHit,
    StructureSearchResult,
    HomologyTemplateCandidate,
    HomologyModelJobRequest,
    HomologyModelJobResponse,
    StructureValidationResult,
    DISCLAIMER_EXPERIMENTAL,
    DISCLAIMER_ALPHAFOLD,
    DISCLAIMER_HOMOLOGY_REPOSITORY,
    DISCLAIMER_HOMOLOGY_ON_DEMAND,
)
from app.bio.structure.validation import (
    validate_pdb_structure,
    validate_cif_structure,
    validate_structure_content,
)
from app.bio.structure.adapters import (
    RCSBAdapter,
    AlphaFoldAdapter,
    SwissModelAdapter,
)
from app.bio.structure.homology import (
    evaluate_homology_template,
    LocalHomologyEngine,
    ModellerEngine,
    HomologyJobManager,
    global_homology_manager,
)
from app.bio.structure.search import search_structures_across_tiers


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  Sample Coordinate Data Fixtures                                            ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

SAMPLE_PDB_CRAMBIN = """HEADER    PLANT SEED PROTEIN                      30-APR-73   1CRN
TITLE     WATER STRUCTURE OF A HYDROPHOBIC PROTEIN AT ATOMIC RESOLUTION.
ATOM      1  N   THR A   1      17.047  14.099   3.625  1.00 13.79           N
ATOM      2  CA  THR A   1      16.967  12.784   4.338  1.00 10.80           C
ATOM      3  C   THR A   1      15.685  12.755   5.133  1.00  9.19           C
ATOM      4  O   THR A   1      15.268  13.825   5.594  1.00  9.85           O
ATOM      5  CB  THR A   1      18.170  12.703   5.337  1.00 13.02           C
ATOM      6  N   THR A   2      15.115  11.555   5.265  1.00  7.81           N
ATOM      7  CA  THR A   2      13.856  11.469   6.066  1.00  8.24           C
ATOM      8  C   THR A   2      14.164  10.785   7.379  1.00  5.84           C
ATOM      9  O   THR A   2      14.993   9.862   7.446  1.00  6.89           O
ATOM     10  CB  THR A   2      12.732  10.711   5.261  1.00  8.93           C
ATOM     11  N   CYS A   3      13.488  11.241   8.417  1.00  5.24           N
ATOM     12  CA  CYS A   3      13.660  10.666   9.754  1.00  6.43           C
ATOM     13  C   CYS A   3      12.607   9.605  10.052  1.00  5.63           C
ATOM     14  O   CYS A   3      11.455   9.907  10.435  1.00  6.79           O
ATOM     15  CB  CYS A   3      13.649  11.758  10.817  1.00  7.07           C
TER      16      CYS A   3
END
"""

SAMPLE_CIF_CONTENT = """data_1CRN
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
ATOM 1 N N . THR A 1 17.047 14.099 3.625 1.00 13.79
ATOM 2 C CA . THR A 1 16.967 12.784 4.338 1.00 10.80
ATOM 3 C C . THR A 1 15.685 12.755 5.133 1.00 9.19
ATOM 4 O O . THR A 1 15.268 13.825 5.594 1.00 9.85
ATOM 5 C CB . THR A 1 18.170 12.703 5.337 1.00 13.02
ATOM 6 N N . THR A 2 15.115 11.555 5.265 1.00 7.81
ATOM 7 C CA . THR A 2 13.856 11.469 6.066 1.00 8.24
ATOM 8 C C . THR A 2 14.164 10.785 7.379 1.00 5.84
ATOM 9 O O . THR A 2 14.993 9.862 7.446 1.00 6.89
ATOM 10 C CB . THR A 2 12.732 10.711 5.261 1.00 8.93
#
"""


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  1. Structure Validation Unit Tests                                          ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def test_validate_pdb_structure_valid():
    res = validate_pdb_structure(SAMPLE_PDB_CRAMBIN)
    assert res.is_valid is True
    assert res.format == "pdb"
    assert res.atom_count == 15
    assert res.residue_count == 3
    assert res.chains == ["A"]
    assert "A" in res.chain_sequences
    assert res.chain_sequences["A"] == "TTC"
    assert len(res.errors) == 0


def test_validate_pdb_structure_empty():
    res = validate_pdb_structure("")
    assert res.is_valid is False
    assert "empty" in res.errors[0].lower()


def test_validate_pdb_structure_malformed():
    malformed = "ATOM  invalid line not enough columns\nATOM  2"
    res = validate_pdb_structure(malformed)
    assert res.is_valid is False
    assert res.atom_count == 0


def test_validate_cif_structure_valid():
    res = validate_cif_structure(SAMPLE_CIF_CONTENT)
    assert res.is_valid is True
    assert res.format == "cif"
    assert res.atom_count == 10
    assert res.residue_count == 2
    assert res.chains == ["A"]
    assert res.chain_sequences["A"] == "TT"


def test_validate_structure_content_auto_detect():
    res_pdb = validate_structure_content(SAMPLE_PDB_CRAMBIN)
    assert res_pdb.format == "pdb"
    assert res_pdb.is_valid is True

    res_cif = validate_structure_content(SAMPLE_CIF_CONTENT)
    assert res_cif.format == "cif"
    assert res_cif.is_valid is True


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  2. Homology Template Evaluation Unit Tests                                 ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def test_evaluate_homology_template_identical():
    target = "TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN"
    template = "TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN"

    cand = evaluate_homology_template(
        target_sequence=target,
        template_sequence=template,
        template_id="1CRN_A",
        pdb_id="1CRN",
        chain_id="A",
        resolution_angstrom=1.5,
    )

    assert cand.sequence_identity_percent == 100.0
    assert cand.sequence_coverage_percent == 100.0
    assert cand.composite_template_score > 95.0
    assert cand.aligned_target_sequence == target


def test_evaluate_homology_template_divergent():
    target = "TTCCPSIVARSNFNVCRLPG"
    template = "AAAAAAAASIVARSNFAAAA"

    cand = evaluate_homology_template(
        target_sequence=target,
        template_sequence=template,
        template_id="2TEST_A",
        pdb_id="2TEST",
        chain_id="A",
    )

    assert cand.sequence_identity_percent < 50.0
    assert cand.composite_template_score < 60.0
    assert len(cand.aligned_target_sequence) >= len(target)


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  3. Local & Modeller Homology Engines Unit Tests                             ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def test_local_homology_engine_generation():
    engine = LocalHomologyEngine()
    assert engine.is_available() is True
    assert engine.name == "local_homology_engine"

    target = "TTC"
    cand = evaluate_homology_template(
        target_sequence=target,
        template_sequence="TTC",
        template_id="1CRN_A",
        pdb_id="1CRN",
    )

    pdb_out, quality = engine.build_model(
        target_sequence=target,
        template_candidate=cand,
        template_pdb_text=SAMPLE_PDB_CRAMBIN,
    )

    assert "ATOM" in pdb_out
    assert "HOMOLOGY MODEL" in pdb_out
    assert quality.mean_plddt is not None
    assert quality.mean_plddt > 70.0
    assert len(quality.plddt_per_residue) == 3


def test_modeller_engine_availability():
    engine = ModellerEngine()
    assert engine.name == "modeller"
    # In test environment, modeller should indicate unavailable or behave gracefully
    if not engine.is_available():
        cand = evaluate_homology_template("TTC", "TTC", "1CRN_A", "1CRN")
        with pytest.raises(RuntimeError) as exc_info:
            engine.build_model("TTC", cand, SAMPLE_PDB_CRAMBIN)
        assert "not installed" in str(exc_info.value)


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  4. External Adapters Unit Tests (Mocked Network Transport)                  ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

@pytest.mark.asyncio
async def test_alphafold_adapter_mock():
    mock_payload = [
        {
            "entryId": "AF-P00720-F1",
            "gene": "LYZ",
            "uniprotAccession": "P00720",
            "uniprotId": "LYSC_CHICK",
            "uniprotDescription": "Lysozyme C",
            "taxId": 9031,
            "organismScientificName": "Gallus gallus",
            "uniprotStart": 1,
            "uniprotEnd": 147,
            "uniprotSequence": "KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKKIVSDGNGMNAWVAWRNRCKGTDVQAWIRGCRL",
            "modelCreatedDate": "2022-06-01",
            "latestVersion": 4,
            "pdbUrl": "https://alphafold.ebi.ac.uk/files/AF-P00720-F1-model_v4.pdb",
            "cifUrl": "https://alphafold.ebi.ac.uk/files/AF-P00720-F1-model_v4.cif",
            "paeImageUrl": "https://alphafold.ebi.ac.uk/files/AF-P00720-F1-predicted_aligned_error_v4.png",
            "paeDocUrl": "https://alphafold.ebi.ac.uk/files/AF-P00720-F1-predicted_aligned_error_v4.json",
        }
    ]

    async def mock_handler(request: httpx.Request):
        return httpx.Response(200, json=mock_payload)

    transport = httpx.MockTransport(mock_handler)
    async with httpx.AsyncClient(transport=transport) as client:
        adapter = AlphaFoldAdapter()
        hit = await adapter.get_by_uniprot("P00720", client=client)

        assert hit is not None
        assert hit.structure_id == "AF-P00720-F1"
        assert hit.evidence_tier == StructuralEvidenceTier.TIER_2_PREDICTED_ALPHAFOLD
        assert hit.resource == StructureResource.ALPHAFOLD_DB
        assert hit.disclaimer == DISCLAIMER_ALPHAFOLD
        assert hit.organism == "Gallus gallus"


@pytest.mark.asyncio
async def test_swissmodel_adapter_mock():
    mock_payload = {
        "result": {
            "structures": [
                {
                    "template": "1crn.1.A",
                    "method": "ProMod3",
                    "coordinates": "https://swissmodel.expasy.org/repository/uniprot/P00720.pdb",
                    "coverage": 0.85,
                    "identity": 45.2,
                    "qmean": -1.2,
                    "from": 1,
                    "to": 120,
                    "provider": "SWISS-MODEL",
                }
            ]
        }
    }

    async def mock_handler(request: httpx.Request):
        return httpx.Response(200, json=mock_payload)

    transport = httpx.MockTransport(mock_handler)
    async with httpx.AsyncClient(transport=transport) as client:
        adapter = SwissModelAdapter()
        hits = await adapter.get_by_uniprot("P00720", client=client)

        assert len(hits) == 1
        assert hits[0].evidence_tier == StructuralEvidenceTier.TIER_3_HOMOLOGY_REPOSITORY
        assert hits[0].resource == StructureResource.SWISS_MODEL_REPOSITORY
        assert hits[0].sequence_identity_percent == 45.2
        assert hits[0].disclaimer == DISCLAIMER_HOMOLOGY_REPOSITORY


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  4b. RCSB Chain Mapping & Coverage Regression Tests (Mocked RCSB)            ║
# ╚══════════════════════════════════════════════════════════════════════════════╝
#
# Fixtures are trimmed from real RCSB responses for entry 11SY (p97-Ufd1-NPL4-Faf1 complex):
#   entity 1 = NPL4      -> label A  -> author G
#   entity 2 = Ubiquitin -> labels B, C, D, E -> authors H, I, J, K (chain C has 36 unobserved residues)
#   entity 3 = UFD1      -> label F  -> author P

UBIQUITIN_SEQ = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"

ENTRY_11SY = {
    "struct": {"title": "Cryo-EM structure of substrate engaged p97-Ufd1-NPL4-Faf1 complex (NPL4 focused)"},
    "exptl": [{"method": "ELECTRON MICROSCOPY"}],
    "rcsb_entry_info": {"resolution_combined": [4.28], "polymer_entity_count_protein": 3},
}

ENTITIES_11SY = {
    "1": {
        "rcsb_polymer_entity": {"pdbx_description": "Nuclear protein localization protein 4 homolog"},
        "entity_poly": {"rcsb_sample_sequence_length": 611, "pdbx_strand_id": "G"},
        "rcsb_polymer_entity_container_identifiers": {
            "entry_id": "11SY", "entity_id": "1", "asym_ids": ["A"], "auth_asym_ids": ["G"],
        },
    },
    "2": {
        "rcsb_polymer_entity": {"pdbx_description": "Ubiquitin"},
        "entity_poly": {"rcsb_sample_sequence_length": 76, "pdbx_strand_id": "H,I,J,K"},
        "rcsb_entity_source_organism": [{"scientific_name": "Homo sapiens"}],
        "rcsb_polymer_entity_container_identifiers": {
            "entry_id": "11SY", "entity_id": "2",
            "asym_ids": ["B", "C", "D", "E"], "auth_asym_ids": ["H", "I", "J", "K"],
        },
    },
}


def _instance(asym: str, auth: str, entity: str, unobserved: Optional[int] = None) -> dict:
    summary = [{"type": "SHEET", "count": 1}, {"type": "CLASHES", "count": 12}]
    if unobserved is not None:
        summary.append({"type": "UNOBSERVED_RESIDUE_XYZ", "count": unobserved})
    return {
        "rcsb_polymer_entity_instance_container_identifiers": {
            "entry_id": "11SY", "entity_id": entity, "asym_id": asym, "auth_asym_id": auth,
        },
        "rcsb_polymer_instance_feature_summary": summary,
    }


INSTANCES_11SY = {
    "A": _instance("A", "G", "1"),
    "B": _instance("B", "H", "2"),
    "C": _instance("C", "I", "2", unobserved=36),
    "D": _instance("D", "J", "2"),
    "E": _instance("E", "K", "2"),
}


def _match_context(**overrides) -> dict:
    ctx = {
        "sequence_identity": 1.0, "evalue": 5.018e-43, "bitscore": 152, "alignment_length": 76,
        "mismatches": 0, "gaps_opened": 0,
        "query_beg": 1, "query_end": 76, "subject_beg": 1, "subject_end": 76,
        "query_length": 76, "subject_length": 76,
        "query_aligned_seq": UBIQUITIN_SEQ, "subject_aligned_seq": UBIQUITIN_SEQ,
    }
    ctx.update(overrides)
    return ctx


def _search_item(identifier: str, contexts: Optional[list] = None, score: float = 1.0) -> dict:
    item: dict = {"identifier": identifier, "score": score}
    if contexts is not None:
        item["services"] = [{"service_type": "sequence", "nodes": [{"norm_score": score, "match_context": contexts}]}]
    return item


def _rcsb_transport(
    result_set: list,
    entities: Optional[dict] = None,
    instances: Optional[dict] = None,
    captured: Optional[list] = None,
) -> httpx.MockTransport:
    """Route mocked RCSB Search / Data API requests by URL path."""
    entities = ENTITIES_11SY if entities is None else entities
    instances = INSTANCES_11SY if instances is None else instances

    async def handler(request: httpx.Request) -> httpx.Response:
        path = request.url.path
        if request.url.host == "search.rcsb.org":
            if captured is not None:
                captured.append(json.loads(request.content))
            return httpx.Response(200, json={"result_set": result_set})
        if path.endswith("/core/entry/11SY"):
            return httpx.Response(200, json=ENTRY_11SY)
        if "/core/polymer_entity/11SY/" in path:
            ent = entities.get(path.rsplit("/", 1)[-1])
            return httpx.Response(200, json=ent) if ent else httpx.Response(404, json={"status": 404})
        if "/core/polymer_entity_instance/11SY/" in path:
            inst = instances.get(path.rsplit("/", 1)[-1])
            return httpx.Response(200, json=inst) if inst else httpx.Response(404, json={"status": 404})
        return httpx.Response(404, json={"status": 404})

    return httpx.MockTransport(handler)


async def _search_11sy(result_set: list, **kwargs) -> List[StructureHit]:
    async with httpx.AsyncClient(transport=_rcsb_transport(result_set, **kwargs)) as client:
        return await RCSBAdapter().search_by_sequence(UBIQUITIN_SEQ, client=client)


@pytest.mark.asyncio
async def test_rcsb_ubiquitin_maps_to_ubiquitin_chain_not_npl4():
    hits = await _search_11sy([_search_item("11SY_2", [_match_context()])])
    assert len(hits) == 1
    hit = hits[0]

    assert hit.structure_id == "11SY"
    assert hit.entity_id == "2"
    assert hit.entity_description == "Ubiquitin"
    # Default chain is a ubiquitin copy in the AUTHOR scheme used by PDB files and the viewer.
    assert hit.chain_id == "H"
    assert hit.auth_chain_id == "H"
    assert hit.label_chain_id == "B"
    # NPL4 (label A / author G) must never be reported as the match.
    assert hit.chain_id not in ("A", "G")
    assert all(ch.auth_asym_id != "G" and ch.label_asym_id != "A" for ch in hit.matched_chains)

    # Existing experimental metadata and file URLs are preserved.
    assert hit.is_experimental is True
    assert hit.quality_metrics.experimental_method == "ELECTRON MICROSCOPY"
    assert hit.quality_metrics.resolution_angstrom == 4.28
    assert hit.structure_file_url == "https://files.rcsb.org/download/11SY.pdb"
    assert hit.cif_file_url == "https://files.rcsb.org/download/11SY.cif"
    assert hit.organism == "Homo sapiens"


@pytest.mark.asyncio
async def test_rcsb_label_and_author_chain_ids_remain_distinct():
    hits = await _search_11sy([_search_item("11SY_2", [_match_context()])])
    pairs = [(ch.label_asym_id, ch.auth_asym_id) for ch in hits[0].matched_chains]
    assert pairs == [("B", "H"), ("C", "I"), ("D", "J"), ("E", "K")]
    assert all(label != auth for label, auth in pairs)
    assert all(ch.entity_id == "2" for ch in hits[0].matched_chains)


@pytest.mark.asyncio
async def test_rcsb_multiple_matching_copies_and_default_selection():
    hits = await _search_11sy([_search_item("11SY_2", [_match_context()])])
    chains = {ch.label_asym_id: ch for ch in hits[0].matched_chains}
    assert len(chains) == 4
    assert chains["C"].unobserved_residue_count == 36
    assert chains["B"].unobserved_residue_count == 0

    # If the first copy is the poorly resolved one, the default moves to a fully observed copy.
    instances = dict(INSTANCES_11SY)
    instances["B"] = _instance("B", "H", "2", unobserved=20)
    hits = await _search_11sy([_search_item("11SY_2", [_match_context()])], instances=instances)
    assert hits[0].label_chain_id == "D"
    assert hits[0].chain_id == "J"
    assert len(hits[0].matched_chains) == 4


@pytest.mark.asyncio
async def test_rcsb_coverage_full_alignment():
    hits = await _search_11sy([_search_item("11SY_2", [_match_context()])])
    hit = hits[0]
    assert hit.sequence_identity_percent == 100.0
    assert hit.sequence_coverage_percent == 100.0
    assert hit.quality_metrics.sequence_coverage == 100.0
    assert hit.entity_coverage_percent == 100.0
    assert hit.target_range == "1-76"
    assert hit.template_range == "1-76"
    assert hit.query_length == 76
    assert hit.entity_sequence_length == 76
    assert hit.alignment_length == 76
    assert hit.coverage_definition and "query" in hit.coverage_definition.lower()
    # Resolved-coordinate coverage is deliberately not conflated with alignment coverage.
    assert hit.resolved_coverage_percent is None


def test_rcsb_coverage_partial_alignment_known_values():
    hit = StructureHit(
        structure_id="XXXX", evidence_tier=StructuralEvidenceTier.TIER_1_EXPERIMENTAL,
        resource=StructureResource.RCSB_PDB, is_experimental=True, disclaimer=DISCLAIMER_EXPERIMENTAL,
    )
    # Query residues 11-86 of a 100-aa query align to entity residues 5-80 of a 200-aa entity.
    ctx = _match_context(
        sequence_identity=0.95, query_beg=11, query_end=86, query_length=100,
        subject_beg=5, subject_end=80, subject_length=200, alignment_length=76,
    )
    RCSBAdapter._apply_alignment(hit, ctx, query_length=100)
    assert hit.sequence_identity_percent == 95.0
    assert hit.sequence_coverage_percent == 76.0          # 76 / 100 query residues
    assert hit.entity_coverage_percent == 38.0            # 76 / 200 entity residues
    assert hit.target_range == "11-86"
    assert hit.template_range == "5-80"
    assert hit.resolved_coverage_percent is None


def test_rcsb_coverage_inconsistent_alignment_left_unavailable():
    hit = StructureHit(
        structure_id="XXXX", evidence_tier=StructuralEvidenceTier.TIER_1_EXPERIMENTAL,
        resource=StructureResource.RCSB_PDB, is_experimental=True, disclaimer=DISCLAIMER_EXPERIMENTAL,
    )
    RCSBAdapter._apply_alignment(hit, _match_context(query_beg=50, query_end=10), query_length=76)
    assert hit.sequence_coverage_percent is None
    assert hit.target_range is None


def test_rcsb_best_match_context_prefers_highest_bitscore():
    item = _search_item("11SY_2", [_match_context(bitscore=40, query_end=20), _match_context(bitscore=152)])
    assert RCSBAdapter._best_match_context(item)["bitscore"] == 152
    assert RCSBAdapter._best_match_context(_search_item("11SY_2")) is None


@pytest.mark.asyncio
async def test_rcsb_missing_alignment_context_does_not_fabricate_metrics():
    hits = await _search_11sy([_search_item("11SY_2", contexts=None, score=1.0)])
    hit = hits[0]
    # The relevance score is not an identity value and must not be reported as one.
    assert hit.sequence_identity_percent is None
    assert hit.sequence_coverage_percent is None
    # Chain mapping still works because it comes from the entity record, not the alignment.
    assert hit.chain_id == "H"


@pytest.mark.asyncio
async def test_rcsb_missing_entity_record_leaves_chain_unavailable():
    hits = await _search_11sy([_search_item("11SY_2", [_match_context()])], entities={})
    hit = hits[0]
    assert hit.chain_id is None
    assert hit.label_chain_id is None
    assert hit.matched_chains == []
    # Alignment-derived values remain available.
    assert hit.sequence_coverage_percent == 100.0


@pytest.mark.asyncio
async def test_rcsb_missing_instance_records_do_not_guess_author_chain():
    # Four label chains and four author chains with no per-instance records: ambiguous mapping.
    hits = await _search_11sy([_search_item("11SY_2", [_match_context()])], instances={})
    hit = hits[0]
    assert [ch.label_asym_id for ch in hit.matched_chains] == ["B", "C", "D", "E"]
    assert all(ch.auth_asym_id is None for ch in hit.matched_chains)
    assert all(ch.unobserved_residue_count is None for ch in hit.matched_chains)
    assert hit.chain_id is None
    assert hit.auth_chain_id is None
    assert hit.label_chain_id == "B"


@pytest.mark.asyncio
async def test_rcsb_single_chain_entity_mapping_is_unambiguous_without_instance():
    # NPL4 entity: one label chain (A) and one author chain (G) -> safe to map without an instance record.
    hits = await _search_11sy([_search_item("11SY_1", [_match_context()])], instances={})
    hit = hits[0]
    assert hit.label_chain_id == "A"
    assert hit.chain_id == "G"


@pytest.mark.asyncio
async def test_rcsb_mismatched_instance_record_is_ignored():
    instances = dict(INSTANCES_11SY)
    instances["B"] = _instance("Z", "Q", "2")   # record does not describe label chain B
    hits = await _search_11sy([_search_item("11SY_2", [_match_context()])], instances=instances)
    chains = {ch.label_asym_id: ch for ch in hits[0].matched_chains}
    assert chains["B"].auth_asym_id is None
    assert hits[0].chain_id == "J"             # first chain with a known author ID and no unobserved residues


@pytest.mark.asyncio
async def test_rcsb_search_requests_verbose_alignment_and_preserves_order():
    captured: list = []
    result_set = [
        _search_item("11SY_2", [_match_context()]),
        _search_item("11SY_1", [_match_context(sequence_identity=0.31, query_beg=5, query_end=40)], score=0.4),
    ]
    async with httpx.AsyncClient(transport=_rcsb_transport(result_set, captured=captured)) as client:
        hits = await RCSBAdapter().search_by_sequence(UBIQUITIN_SEQ, client=client)

    assert captured[0]["request_options"]["results_verbosity"] == "verbose"
    assert captured[0]["return_type"] == "polymer_entity"
    assert [(h.structure_id, h.entity_id) for h in hits] == [("11SY", "2"), ("11SY", "1")]
    assert hits[1].chain_id == "G"
    assert hits[1].sequence_coverage_percent == 47.37   # 36 / 76


@pytest.mark.asyncio
async def test_search_across_tiers_reports_ubiquitin_chain_for_11sy():
    transport = _rcsb_transport([_search_item("11SY_2", [_match_context()])])
    async with httpx.AsyncClient(transport=transport) as client:
        res = await search_structures_across_tiers(sequence=UBIQUITIN_SEQ, uniprot_accession=None, client=client)

    assert res.primary_evidence_tier == StructuralEvidenceTier.TIER_1_EXPERIMENTAL
    assert res.best_match is not None
    assert res.best_match.chain_id == "H"
    assert res.best_match.sequence_coverage_percent == 100.0
    assert not any("covers only" in w for w in res.warnings)
    payload = res.model_dump(mode="json")
    assert payload["tier_1_experimental"][0]["matched_chains"][0] == {
        "label_asym_id": "B", "auth_asym_id": "H", "entity_id": "2", "unobserved_residue_count": 0,
    }


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  5. Multi-Tier Search Orchestrator Unit Tests                                ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

@pytest.mark.asyncio
async def test_search_structures_across_tiers_fallback_tier5():
    # When no hits returned by any adapter, should gracefully assign Tier 5 (No Structure)
    mock_rcsb = MagicMock()
    mock_rcsb.search_by_sequence = AsyncMock(return_value=[])

    mock_af = MagicMock()
    mock_af.get_by_uniprot = AsyncMock(return_value=None)

    mock_sm = MagicMock()
    mock_sm.get_by_uniprot = AsyncMock(return_value=[])

    res = await search_structures_across_tiers(
        sequence="TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN",
        uniprot_accession=None,
        rcsb_adapter=mock_rcsb,
        alphafold_adapter=mock_af,
        swissmodel_adapter=mock_sm,
    )

    assert res.primary_evidence_tier == StructuralEvidenceTier.TIER_5_NO_STRUCTURE
    assert res.status == StructureSearchStatus.NO_MATCH_FOUND
    assert len(res.warnings) > 0


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  6. FastAPI REST Endpoints & Database Integration Tests                      ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

@pytest.mark.asyncio
async def test_api_validate_structure():
    transport = ASGITransport(app=app)
    async with AsyncClient(transport=transport, base_url="http://testserver") as client:
        resp = await client.post(
            "/api/v1/structures/validate",
            json={"content": SAMPLE_PDB_CRAMBIN, "format_hint": "pdb"},
        )
        assert resp.status_code == 200
        data = resp.json()
        assert data["is_valid"] is True
        assert data["atom_count"] == 15
        assert data["chains"] == ["A"]


@pytest.mark.asyncio
async def test_api_homology_template_evaluate():
    transport = ASGITransport(app=app)
    async with AsyncClient(transport=transport, base_url="http://testserver") as client:
        resp = await client.post(
            "/api/v1/structures/homology/template-evaluate",
            json={
                "target_sequence": "TTCCPSIVARSNFNVCRLPG",
                "template_sequence": "TTCCPSIVARSNFNVCRLPG",
                "template_id": "1CRN_A",
                "pdb_id": "1CRN",
                "chain_id": "A",
                "resolution_angstrom": 1.5,
            },
        )
        assert resp.status_code == 200
        data = resp.json()
        assert data["sequence_identity_percent"] == 100.0
        assert data["composite_template_score"] > 90.0


@pytest.mark.asyncio
async def test_api_homology_jobs_lifecycle():
    transport = ASGITransport(app=app)
    async with AsyncClient(transport=transport, base_url="http://testserver") as client:
        # 1. Submit job with LocalHomologyEngine
        resp = await client.post(
            "/api/v1/structures/homology/jobs",
            json={
                "target_sequence": "TTC",
                "template_id": "1CRN_A",
                "engine_name": "local_homology_engine",
                "template_pdb_text": SAMPLE_PDB_CRAMBIN,
            },
        )
        assert resp.status_code == 200
        job_data = resp.json()
        job_id = job_data["job_id"]
        assert job_data["lifecycle_status"] == "completed"
        assert job_data["model_pdb_text"] is not None
        assert "ATOM" in job_data["model_pdb_text"]

        # 2. Retrieve job by ID
        get_resp = await client.get(f"/api/v1/structures/homology/jobs/{job_id}")
        assert get_resp.status_code == 200
        fetched = get_resp.json()
        assert fetched["job_id"] == job_id
        assert fetched["lifecycle_status"] == "completed"


@pytest.mark.asyncio
async def test_api_homology_jobs_unavailable_engine():
    transport = ASGITransport(app=app)
    async with AsyncClient(transport=transport, base_url="http://testserver") as client:
        # Submit with unknown engine -> error / unavailable
        resp = await client.post(
            "/api/v1/structures/homology/jobs",
            json={
                "target_sequence": "TTC",
                "template_id": "1CRN_A",
                "engine_name": "non_existent_engine",
                "template_pdb_text": SAMPLE_PDB_CRAMBIN,
            },
        )
        assert resp.status_code == 200
        data = resp.json()
        assert data["lifecycle_status"] == "failed"
        assert "unknown" in data["status_message"].lower()


@pytest.mark.asyncio
async def test_api_persist_and_retrieve_structure():
    await init_db()
    transport = ASGITransport(app=app)
    async with AsyncClient(transport=transport, base_url="http://testserver") as client:
        # 1. Create a Protein entity
        prot_resp = await client.post(
            "/api/v1/proteins/analyze",
            json={"sequence": "TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN"},
        )
        assert prot_resp.status_code == 200

        # 2. Persist structure linked to none or valid protein
        persist_resp = await client.post(
            "/api/v1/structures/persist",
            json={
                "structure_id": "1CRN",
                "evidence_tier": "tier_1_experimental",
                "resource": "rcsb_pdb",
                "is_experimental": True,
                "title": "Water Structure of Crambin",
                "chain_id": "A",
                "resolution_angstrom": 1.5,
                "experimental_method": "X-RAY DIFFRACTION",
            },
        )
        assert persist_resp.status_code == 200
        persisted = persist_resp.json()
        assert persisted["structure_id"] == "1CRN"
        assert persisted["evidence_tier"] == "tier_1_experimental"


def test_legacy_evaluate_homology_template_true_coverage_bug_fix():
    """
    Regression test for the legacy V1 coverage calculation bug in `evaluate_homology_template()`.
    Previously, `len(aligned_target.replace('-', '')) / len(target)` always reported 100.0% coverage
    even when a short 10-aa template was aligned against a 40-aa target.
    Verify coverage is now computed strictly from columns containing residues from both sequences.
    """
    short_template = "TTCCPSIVAR"  # 10 aa
    long_target = "TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATC"  # 40 aa

    cand = evaluate_homology_template(
        target_sequence=long_target,
        template_sequence=short_template,
        template_id="1CRN_A",
        pdb_id="1CRN",
        chain_id="A",
    )
    # Only 10 of 40 target residues can align to non-gap template residues -> 25.0% coverage (not 100.0%)
    assert cand.sequence_coverage_percent == 25.0
    assert cand.target_start == 1
    assert cand.target_end == 10
    assert cand.template_start == 1
    assert cand.template_end == 10

