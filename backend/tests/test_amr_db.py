"""
Unit tests for AMR database persistence and SQLAlchemy 2.0 ORM model.
Verifies table structure, JSONB columns, lineage relationships, and queries.
"""

import pytest
import uuid
from datetime import datetime, timezone
from sqlalchemy.ext.asyncio import create_async_engine, async_sessionmaker, AsyncSession
from sqlalchemy import select

from app.models import Base, Sequence, AMRAnalysis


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
async def test_amr_analysis_crud(test_db_session: AsyncSession):
    """Test creating, persisting, and querying an AMRAnalysis entity."""
    # 1. Create a parent Sequence
    seq = Sequence(
        id=str(uuid.uuid4()),
        clean_sequence="ATGAAAAAACTGTTTCTCGCCGCGCTGATGGCGTTTAGCGTGTCGGCG",
        sequence_hash="abcdef1234567890abcdef1234567890abcdef1234567890abcdef1234567890",
        length=48,
        sequence_type="dna",
        input_type="raw",
    )
    test_db_session.add(seq)
    await test_db_session.commit()

    # 2. Create AMRAnalysis linked to Sequence
    analysis_id = "amr_run_test_001"
    manifest_data = {
        "analysis_id": analysis_id,
        "selected_resources": ["amrfinderplus", "card_rgi"],
        "completed_resources": ["amrfinderplus"],
    }
    raw_obs_data = [
        {
            "observation_id": "obs_1",
            "resource": "amrfinderplus",
            "raw_data": {"gene": "blaTEM-1"},
            "status": "REPORTED",
        }
    ]
    norm_ev_data = [
        {
            "evidence_id": "ev_1",
            "detection": {"gene": "blaTEM-1", "identity": 100.0},
            "status": "REPORTED",
        }
    ]
    reconciled_data = [
        {
            "finding_id": "find_1",
            "primary_determinant": "blaTEM-1",
            "concordance": "HIGH_CONCORDANCE",
        }
    ]

    amr_record = AMRAnalysis(
        sequence_id=seq.id,
        sequence_hash=seq.sequence_hash,
        analysis_id=analysis_id,
        final_status="COMPLETED",
        manifest=manifest_data,
        raw_observations=raw_obs_data,
        normalized_evidence=norm_ev_data,
        reconciled_findings=reconciled_data,
        primary_determinants=["blaTEM-1"],
        concordance_summary={"blaTEM-1": "HIGH_CONCORDANCE"},
    )
    test_db_session.add(amr_record)
    await test_db_session.commit()

    # 3. Query and verify persisted fields
    stmt = select(AMRAnalysis).where(AMRAnalysis.analysis_id == analysis_id)
    result = await test_db_session.execute(stmt)
    fetched = result.scalar_one_or_none()

    assert fetched is not None
    assert fetched.analysis_id == analysis_id
    assert fetched.sequence_id == seq.id
    assert fetched.sequence_hash == seq.sequence_hash
    assert fetched.final_status == "COMPLETED"
    assert fetched.manifest["selected_resources"] == ["amrfinderplus", "card_rgi"]
    assert len(fetched.raw_observations) == 1
    assert fetched.raw_observations[0]["raw_data"]["gene"] == "blaTEM-1"
    assert len(fetched.normalized_evidence) == 1
    assert len(fetched.reconciled_findings) == 1
    assert fetched.reconciled_findings[0]["concordance"] == "HIGH_CONCORDANCE"
    assert fetched.sequence.id == seq.id
