"""
Tests for Phase 2 Protein Workbench Integration:
1. Pairwise Protein Physicochemical & Alignment Comparison
2. Bounded Batch Protein Processing with Failure Isolation
3. ORF -> Protein Analytical Workflow with Full Lineage Persistence
4. API Endpoints Integration (compare, batch, from-orf)
"""

import pytest
import pytest_asyncio
from httpx import AsyncClient, ASGITransport
from sqlalchemy.ext.asyncio import create_async_engine, async_sessionmaker, AsyncSession

from app.main import app
from app.database import get_db
from app.models import Base, Sequence, Translation, ORFCandidate, Protein, ProteinAnalysis
from app.bio.protein_comparison import (
    compare_proteins,
    align_pairwise_proteins,
    ALIGNMENT_SCIENTIFIC_DISCLAIMER,
)
from app.bio.protein_batch import (
    process_protein_batch,
    parse_protein_multi_fasta,
    BatchProteinInput,
)
from app.config import get_settings


@pytest_asyncio.fixture
async def test_db_engine():
    engine = create_async_engine(
        "sqlite+aiosqlite:///:memory:",
        echo=False,
    )
    async with engine.begin() as conn:
        await conn.run_sync(Base.metadata.create_all)
    yield engine
    await engine.dispose()


@pytest_asyncio.fixture
async def session_maker(test_db_engine):
    return async_sessionmaker(
        bind=test_db_engine,
        class_=AsyncSession,
        expire_on_commit=False,
    )


@pytest_asyncio.fixture
async def db_session(session_maker):
    async with session_maker() as session:
        yield session


@pytest_asyncio.fixture
async def async_client(session_maker):
    async def override_get_db():
        async with session_maker() as session:
            try:
                yield session
                await session.commit()
            except Exception:
                await session.rollback()
                raise

    app.dependency_overrides[get_db] = override_get_db
    transport = ASGITransport(app=app)
    async with AsyncClient(transport=transport, base_url="http://test") as client:
        yield client
    app.dependency_overrides.clear()


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  1. Pairwise Comparison Unit Tests                                         ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def test_compare_identical_proteins():
    """Comparing identical protein sequences should yield zero deltas and 100% identity."""
    seq = "MKWVTFISLLLLFSSAYSRGVFRRDTHKSEIAHRFKDLGEEHFKGLVLIAFSQYLQQCPFDEHVKLVNELTEFAKTCVADESHAGCEKSLHTLFGDELCKVASLRETYGDMADCCEKQEPERNECFLSHKDDSPDLPKLKPDPNTLCDEFKADEKKFWGKYLYEIARRHPYFYAPELLYYANKYNGVFQECCQAEDKGACLLPKIETMREKVLTSSARQRLRCASIQKFGERALKAWSVARLSQKFPKAEFVEVTKLVTDLTKVHKECCHGDLLECADDRADLAKYICDNQDTISSKLKECCDKPLLEKSHCIAEVEKDAIPENLPPLTADFAEDKDVCKNYQEAKDAFLGSFLYEYSRRHPEYAVSVLLRLAKEYEATLEECCAKDDPHACYSTVFDKLKHLVDEPQNLIKQNCDQFEKLGEYGFQNALIVRYTRKVPQVSTPTLVEVSRSLGKVGTRCCTKPESERMPCTEDYLSLILNRLCVLHEKTPVSEKVTKCCTESLVNRRPCFSALTPDETYVPKAFDEKLFTFHADICTLPDTEKQIKKQTALVELLKHKPKATEEQLKTVMENFVAFVDKCCAADDKEACFAVEGPKLVVSTQTALA"
    res = compare_proteins(seq, seq, label_a="Albumin_1", label_b="Albumin_2")

    assert res.is_valid is True
    assert res.errors == []
    assert res.protein_a_length == res.protein_b_length
    assert res.composition_euclidean_distance == 0.0

    # Scalars delta must be 0
    assert res.scalar_comparisons["length"].delta == 0
    assert res.scalar_comparisons["molecular_weight"].delta == 0.0
    assert res.scalar_comparisons["theoretical_pi"].delta == 0.0
    assert res.scalar_comparisons["gravy"].delta == 0.0
    assert res.scalar_comparisons["charge_at_ph7"].delta == 0.0
    assert res.scalar_comparisons["length"].percent_difference == 0.0

    # Alignment must be 100%
    assert res.alignment is not None
    assert res.alignment.identity_percent == 100.0
    assert res.alignment.similarity_percent == 100.0
    assert res.alignment.gap_count == 0
    assert res.alignment.disclaimer == ALIGNMENT_SCIENTIFIC_DISCLAIMER


def test_compare_different_proteins_deltas():
    """Comparing two distinct sequences computes exact deltas and composition divergence."""
    seq_a = "MKWVTFISLLLLFSSAYSRGVFRRDTHKSEIAHRFKDLGEEHFKGLVLIAFSQYLQQCPF"  # 60 AA
    seq_b = "MKWVTFISLLLLFSSAYSRGVFRRDTHKSEIAHRFKDLGEEHFKGLVLIAFSQYLQQCPFAAAAAA"  # 66 AA with 6 Ala added

    res = compare_proteins(seq_a, seq_b, label_a="SeqA", label_b="SeqB")

    assert res.is_valid is True
    assert res.protein_a_length == 60
    assert res.protein_b_length == 66
    assert res.scalar_comparisons["length"].delta == 6
    assert res.scalar_comparisons["length"].abs_delta == 6
    assert res.scalar_comparisons["length"].value_a == 60
    assert res.scalar_comparisons["length"].value_b == 66

    # MW delta should be positive due to 6 added Alanines
    assert res.scalar_comparisons["molecular_weight"].delta > 0
    assert res.scalar_comparisons["molecular_weight"].relative_change_percent is not None

    # Alanine delta in composition
    assert res.amino_acid_deltas["A"].count_delta == 6
    assert res.amino_acid_deltas["A"].percent_b > res.amino_acid_deltas["A"].percent_a
    assert res.composition_euclidean_distance > 0.0

    # Check 12 grouped composition deltas
    assert "aliphatic" in res.grouped_composition_deltas
    assert res.grouped_composition_deltas["aliphatic"].count_delta == 6

    # Hydropathy scale comparisons
    assert len(res.hydropathy_scale_comparisons) == 4
    for h_comp in res.hydropathy_scale_comparisons:
        assert h_comp.scale_name in ["kyte_doolittle", "hopp_woods", "eisenberg", "wimley_white"]
        assert isinstance(h_comp.mean_delta, float)

    # Hydrophobic moment comparisons
    assert len(res.hydrophobic_moment_comparisons) == 2
    for m_comp in res.hydrophobic_moment_comparisons:
        assert m_comp.structural_context in ["alpha_helix", "beta_strand"]


def test_alignment_identity_vs_similarity():
    """Conservative substitutions (e.g. I to L or K to R) should increase similarity over identity."""
    # Pair with conservative substitutions: I->L (+2), K->R (+2), D->E (+2) in BLOSUM62
    seq_a = "M I K D W F"
    seq_b = "M L R E W F"
    aln = align_pairwise_proteins("MIKDWF", "MLREWF")

    assert aln.alignment_length == 6
    assert aln.identical_count == 3  # M, W, F
    assert aln.identity_percent == 50.0
    assert aln.similar_count == 6    # All 6 are identical or positive in BLOSUM62
    assert aln.similarity_percent == 100.0
    assert aln.gap_count == 0
    assert aln.disclaimer == ALIGNMENT_SCIENTIFIC_DISCLAIMER
    assert "+" in aln.alignment_match_line
    assert "|" in aln.alignment_match_line


def test_compare_invalid_sequences():
    """Invalid sequences should gracefully report errors without crashing."""
    res = compare_proteins("MKWVT123", "VALIDSEQMKLV")
    assert res.is_valid is False
    assert len(res.errors) > 0
    assert "Protein A error" in res.errors[0]
    assert res.scalar_comparisons == {}


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  2. Bounded Batch Processing Tests                                         ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def test_parse_protein_multi_fasta():
    """Multi-FASTA text should be parsed into structured items."""
    fasta_text = """
    >Protein_Alpha First test protein
    MKWVTFISLL
    LLFSSAYSRG
    >Protein_Beta Second test protein
    MKLVTAAAAA
    """
    inputs = parse_protein_multi_fasta(fasta_text)
    assert len(inputs) == 2
    assert inputs[0].label == "Protein_Alpha First test protein"
    assert inputs[0].sequence == "MKWVTFISLLLLFSSAYSRG"
    assert inputs[1].label == "Protein_Beta Second test protein"
    assert inputs[1].sequence == "MKLVTAAAAA"


def test_batch_processing_isolation():
    """A batch containing both valid and invalid sequences isolates errors safely."""
    items = [
        BatchProteinInput(sequence="MKWVTFISLLLL", label="Valid_1"),
        BatchProteinInput(sequence="INVALID12345$$$", label="Invalid_1"),
        BatchProteinInput(sequence="MKLVAFSSAYSRGVFR", label="Valid_2"),
    ]

    res = process_protein_batch(items, include_advanced=True)

    assert res.total_submitted == 3
    assert res.total_successful == 2
    assert res.total_failed == 1

    assert res.results[0].status == "success"
    assert res.results[0].properties is not None
    assert res.results[0].advanced_properties is not None
    assert res.results[0].error is None

    assert res.results[1].status == "error"
    assert res.results[1].properties is None
    assert res.results[1].error is not None

    assert res.results[2].status == "success"
    assert res.results[2].properties is not None


def test_batch_boundary_enforcement():
    """Batches exceeding global maximum sequence count are rejected with global errors."""
    settings = get_settings()
    excessive_items = [
        BatchProteinInput(sequence="MKWVTFISLL", label=f"Seq_{i}")
        for i in range(settings.PROTEIN_BATCH_MAX_SEQUENCES + 5)
    ]

    res = process_protein_batch(excessive_items)
    assert res.total_submitted == len(excessive_items)
    assert res.total_successful == 0
    assert len(res.global_errors) > 0
    assert "exceeding the maximum allowed" in res.global_errors[0]


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  3. API Integration & ORF Workflow Tests                                    ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

@pytest.mark.asyncio
async def test_api_protein_compare(async_client: AsyncClient):
    """POST /api/v1/proteins/compare should return complete pairwise analysis."""
    payload = {
        "sequence_a": "MKWVTFISLLLLFSSAYSRGVFRRDTHKSEIAHRFKDLGEEHFKGLVLIAFSQYLQQCPF",
        "sequence_b": "MKWVTFISLLLLFSSAYSRGVFRRDTHKSEIAHRFKDLGEEHFKGLVLIAFSQYLQQCPFAAAAAA",
        "label_a": "Test Alpha",
        "label_b": "Test Beta",
        "hydrophobicity_window": 9,
    }

    response = await async_client.post("/api/v1/proteins/compare", json=payload)
    assert response.status_code == 200
    data = response.json()

    assert data["is_valid"] is True
    assert data["protein_a_label"] == "Test Alpha"
    assert data["protein_b_label"] == "Test Beta"
    assert "length" in data["scalar_comparisons"]
    assert data["scalar_comparisons"]["length"]["delta"] == 6
    assert "theoretical_pi" in data["scalar_comparisons"]
    assert "A" in data["amino_acid_deltas"]
    assert data["composition_euclidean_distance"] > 0
    assert data["alignment"] is not None
    assert data["alignment"]["disclaimer"] == ALIGNMENT_SCIENTIFIC_DISCLAIMER


@pytest.mark.asyncio
async def test_api_protein_batch(async_client: AsyncClient):
    """POST /api/v1/proteins/batch should handle lists and multi-FASTA with isolated failures."""
    payload = {
        "sequences": [
            {"sequence": "MKWVTFISLLLLFSSAYSRG", "label": "ListSeq1"},
            {"sequence": "BADRESIDUE999", "label": "ListSeq2"},
        ],
        "fasta_text": ">FastaSeq1\nMKLVAFSSAYSRGVFR\n",
        "include_advanced": True,
    }

    response = await async_client.post("/api/v1/proteins/batch", json=payload)
    assert response.status_code == 200
    data = response.json()

    assert data["total_submitted"] == 3
    assert data["total_successful"] == 2
    assert data["total_failed"] == 1
    assert len(data["results"]) == 3
    assert data["results"][0]["status"] == "success"
    assert data["results"][1]["status"] == "error"
    assert data["results"][2]["status"] == "success"


@pytest.mark.asyncio
async def test_api_protein_from_orf_workflow(async_client: AsyncClient, db_session: AsyncSession):
    """
    POST /api/v1/proteins/from-orf/{orf_candidate_id} must retrieve candidate ORF,
    compute physicochemical properties without re-translation, persist Protein & ProteinAnalysis,
    and return complete lineage provenance.
    """
    # 1. Seed DNA Sequence
    seq_obj = Sequence(
        id="test-seq-phase2-orf",
        clean_sequence="ATGAAGTGGGTAACCTTCATTTCCCTGCTGCTCCTCTTCAGCTCAGCTTACAGCAGAGGTGTGTTCCGGCGTGATACCCACAAGAGCGAAATCGCTCACCGATTCAAAGACCTTGGCGAAGAACACTTCAAAGGCCTGGTGCTGATCGCTTTCTCTCAATACCTCCAGCAGTGCCCATTCGAGGAGCACGTTAAGCTCGTGAACGAGCTCACCGAGTTCGCCAAGACATGTGTGGCCGATGAGAGTGCTGGC",
        sequence_hash="dummy-sha256-phase2",
        length=249,
        sequence_type="dna",
        input_type="raw",
    )
    db_session.add(seq_obj)

    # 2. Seed Translation
    trans_obj = Translation(
        id="test-trans-phase2-orf",
        sequence_id=seq_obj.id,
        genetic_code_id=1,
        genetic_code_name="Standard",
        min_orf_length_aa=30,
        orf_count=1,
    )
    db_session.add(trans_obj)

    # 3. Seed Candidate ORF
    translated_protein = "MKWVTFISLLLLFSSAYSRGVFRRDTHKSEIAHRFKDLGEEHFKGLVLIAFSQYLQQCPFEEHVKLVNELTEFAKTCVADESAG"
    orf_obj = ORFCandidate(
        id="test-orfcand-phase2-uuid",
        translation_id=trans_obj.id,
        sequence_id=seq_obj.id,
        frame=1,
        strand="+",
        frame_offset=0,
        nt_start=0,
        nt_end=249,
        nt_length=249,
        aa_length=len(translated_protein),
        start_codon="ATG",
        stop_codon=None,
        has_stop=False,
        protein_sequence=translated_protein,
    )
    db_session.add(orf_obj)
    await db_session.commit()

    # 4. Invoke from-orf endpoint
    req_payload = {
        "include_advanced": True,
        "label": "Albumin_ORF_Candidate_1",
        "hydrophobicity_window": 9,
    }
    response = await async_client.post(f"/api/v1/proteins/from-orf/{orf_obj.id}", json=req_payload)
    assert response.status_code == 200
    data = response.json()

    assert data["is_valid"] is True
    assert data["length"] == len(translated_protein)
    assert data["molecular_weight"] > 9000
    assert data["theoretical_pi"] is not None
    assert data["charge_vs_ph"] is not None
    assert data["sequence_complexity"] is not None

    # Check Lineage Provenance
    prov = data["provenance"]
    assert prov["orf_candidate_id"] == orf_obj.id
    assert prov["source_sequence_id"] == seq_obj.id
    assert prov["translation_id"] == trans_obj.id
    assert prov["frame"] == 1
    assert prov["strand"] == "+"
    assert prov["nt_start"] == 0
    assert prov["nt_end"] == 249
    assert prov["genetic_code_id"] == 1

    # 5. Verify database records
    saved_protein = await db_session.get(Protein, data["protein_id"])
    assert saved_protein is not None
    assert saved_protein.clean_sequence == translated_protein
    assert saved_protein.source_type == "orf"
    assert saved_protein.orf_candidate_id == orf_obj.id
    assert saved_protein.source_sequence_id == seq_obj.id
    assert saved_protein.source_frame == 1
    assert saved_protein.source_strand == "+"
    assert saved_protein.source_genetic_code_id == 1

    saved_analysis = await db_session.get(ProteinAnalysis, data["analysis_id"])
    assert saved_analysis is not None
    assert saved_analysis.protein_id == saved_protein.id
    assert saved_analysis.orf_candidate_id == orf_obj.id
    assert saved_analysis.molecular_weight == data["molecular_weight"]


@pytest.mark.asyncio
async def test_api_protein_from_orf_not_found(async_client: AsyncClient):
    """Attempting to analyze a non-existent ORF candidate should return 404."""
    response = await async_client.post("/api/v1/proteins/from-orf/non-existent-candidate-id", json={})
    assert response.status_code == 404
    assert "not found" in response.json()["detail"].lower()
