"""
Unit and integration tests for SequenceAdvancedAnalysis and SequenceAlignment persistence models.
Verifies table structures, JSONB column serialization/deserialization, lineage relationships, and CRUD.
"""

import pytest
import uuid
from datetime import datetime, timezone
from sqlalchemy.ext.asyncio import create_async_engine, async_sessionmaker, AsyncSession
from sqlalchemy import select

from app.models import Base, Sequence, SequenceAnalysis, SequenceAdvancedAnalysis, SequenceAlignment


@pytest.fixture
async def test_db_session():
    """Create an isolated in-memory async database session for schema & CRUD testing."""
    engine = create_async_engine(
        "sqlite+aiosqlite:///:memory:",
        echo=False,
    )
    async with engine.begin() as conn:
        await conn.run_sync(Base.metadata.create_all)

    session_maker = async_sessionmaker(
        bind=engine,
        class_=AsyncSession,
        expire_on_commit=False,
    )

    async with session_maker() as session:
        yield session

    await engine.dispose()


@pytest.mark.asyncio
async def test_sequence_advanced_analysis_crud(test_db_session: AsyncSession):
    """Test creating, persisting, and querying a SequenceAdvancedAnalysis record."""
    # 1. Create a parent Sequence
    seq = Sequence(
        id=str(uuid.uuid4()),
        clean_sequence="ATGCGATCGATCGATCGATCGATCGATCGA",
        sequence_hash="test_hash_1234567890abcdef1234567890abcdef1234567890abcdef1234567890",
        length=31,
        sequence_type="dna",
        input_type="raw",
    )
    test_db_session.add(seq)
    await test_db_session.commit()

    # 2. Create SequenceAdvancedAnalysis linked to Sequence
    adv_id = str(uuid.uuid4())
    params = {
        "window_size": 20,
        "step_size": 5,
        "k_values": [1, 2, 3],
        "salt_na_mm": 50.0,
        "primer_conc_nm": 250.0,
    }
    results = {
        "sequence_length": 31,
        "gc_percent": 51.61,
        "at_percent": 48.39,
        "gc_skew": 0.0,
        "at_skew": 0.0667,
        "entropy": {
            "entropy_bits": 1.99,
            "normalized_entropy": 0.995,
        },
        "thermodynamics": {
            "tm_wallace_c": 94.0,
            "tm_santalucia_c": 62.4,
        },
        "molecular_weights": {
            "ssdna_da": 9560.2,
            "dsdna_da": 19120.4,
        },
    }

    adv_record = SequenceAdvancedAnalysis(
        id=adv_id,
        sequence_id=seq.id,
        sequence_hash=seq.sequence_hash,
        analysis_method="comprehensive_advanced",
        parameters=params,
        results_json=results,
        software_version="2.0.0",
        biopython_version="1.83",
    )
    test_db_session.add(adv_record)
    await test_db_session.commit()

    # 3. Query back and verify integrity
    stmt = select(SequenceAdvancedAnalysis).where(SequenceAdvancedAnalysis.id == adv_id)
    fetched = await test_db_session.scalar(stmt)

    assert fetched is not None
    assert fetched.sequence_id == seq.id
    assert fetched.sequence_hash == seq.sequence_hash
    assert fetched.parameters["window_size"] == 20
    assert fetched.results_json["entropy"]["entropy_bits"] == 1.99
    assert fetched.results_json["thermodynamics"]["tm_santalucia_c"] == 62.4


@pytest.mark.asyncio
async def test_sequence_alignment_crud(test_db_session: AsyncSession):
    """Test creating, persisting, and querying a SequenceAlignment record."""
    # 1. Create two Sequences
    seq_a = Sequence(
        id=str(uuid.uuid4()),
        clean_sequence="GATTACA",
        sequence_hash="hash_a_12345",
        length=7,
        sequence_type="dna",
        input_type="raw",
    )
    seq_b = Sequence(
        id=str(uuid.uuid4()),
        clean_sequence="GCATGCU",
        sequence_hash="hash_b_67890",
        length=7,
        sequence_type="dna",
        input_type="raw",
    )
    test_db_session.add_all([seq_a, seq_b])
    await test_db_session.commit()

    # 2. Create SequenceAlignment record
    align_id = str(uuid.uuid4())
    align_record = SequenceAlignment(
        id=align_id,
        sequence_a_id=seq_a.id,
        sequence_b_id=seq_b.id,
        sequence_a_hash=seq_a.sequence_hash,
        sequence_b_hash=seq_b.sequence_hash,
        alignment_type="global",
        algorithm="needleman_wunsch_affine",
        orientation="forward_vs_forward",
        scoring_parameters={
            "match_score": 2.0,
            "mismatch_penalty": -1.0,
            "gap_open_penalty": -5.0,
            "gap_extend_penalty": -1.0,
        },
        score=4.0,
        alignment_length=8,
        identity_percent=50.0,
        similarity_percent=50.0,
        gap_percent=25.0,
        matches=4,
        mismatches=2,
        gaps=2,
        gap_openings=1,
        gap_extensions=1,
        aligned_sequence_a="G-ATTACA",
        aligned_sequence_b="GCA-TGCU",
        position_map_json=[
            {"column": 1, "type": "MATCH", "symbol_a": "G", "symbol_b": "G"},
            {"column": 2, "type": "GAP_IN_A", "symbol_a": "-", "symbol_b": "C"},
        ],
        conserved_regions_json=[{"start_col": 1, "end_col": 1, "length": 1}],
        variable_regions_json=[{"start_col": 2, "end_col": 2, "length": 1}],
        differences_a_to_b_json=[{"type": "INSERTION", "pos": 2, "length": 1}],
        differences_b_to_a_json=[{"type": "DELETION", "pos": 2, "length": 1}],
        software_version="2.0.0",
    )
    test_db_session.add(align_record)
    await test_db_session.commit()

    # 3. Query back and verify integrity
    stmt = select(SequenceAlignment).where(SequenceAlignment.id == align_id)
    fetched = await test_db_session.scalar(stmt)

    assert fetched is not None
    assert fetched.sequence_a_id == seq_a.id
    assert fetched.sequence_b_id == seq_b.id
    assert fetched.algorithm == "needleman_wunsch_affine"
    assert fetched.score == 4.0
    assert fetched.matches == 4
    assert fetched.aligned_sequence_a == "G-ATTACA"
    assert len(fetched.position_map_json) == 2
    assert fetched.position_map_json[0]["type"] == "MATCH"
