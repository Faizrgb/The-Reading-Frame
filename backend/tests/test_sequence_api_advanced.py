"""
API Integration tests for Sequence Analysis & Pairwise Alignment Lab endpoints.
Tests:
- POST /api/v1/sequences/analyze (Baseline)
- POST /api/v1/sequences/analyze/advanced (Advanced sequence profiling)
- POST /api/v1/sequences/align (Global and local alignment)
- GET /api/v1/sequences/analysis/advanced/{analysis_id} (Retrieve advanced analysis)
- GET /api/v1/sequences/alignment/{alignment_id} (Retrieve alignment)
- GET /api/v1/sequences/{sequence_id} (Baseline retrieval)
"""

import pytest
import pytest_asyncio
from httpx import AsyncClient, ASGITransport
from sqlalchemy.ext.asyncio import create_async_engine, async_sessionmaker, AsyncSession

from app.main import app
from app.database import get_db
from app.models import Base


@pytest_asyncio.fixture
async def async_test_client():
    """Create test client with isolated SQLite database."""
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
    await engine.dispose()


@pytest.mark.asyncio
async def test_api_baseline_analyze(async_test_client: AsyncClient):
    """Verify baseline POST /api/v1/sequences/analyze endpoint behavior."""
    payload = {"sequence_text": "ATGCGATCGATC"}
    resp = await async_test_client.post("/api/v1/sequences/analyze", json=payload)
    assert resp.status_code == 200
    data = resp.json()

    assert data["is_valid"] is True
    assert data["length"] == 12
    assert data["composition"]["a"] == 3
    assert data["composition"]["t"] == 3
    assert data["composition"]["g"] == 3
    assert data["composition"]["c"] == 3
    assert data["clean_sequence"] == "ATGCGATCGATC"


@pytest.mark.asyncio
async def test_api_advanced_analyze(async_test_client: AsyncClient):
    """Verify POST /api/v1/sequences/analyze/advanced endpoint and retrieval."""
    payload = {
        "sequence_text": "ATGCGATCGATCGATCGATCGATCGATCGA",
        "window_size": 15,
        "step_size": 5,
        "k_values": [1, 2, 3],
        "motifs": ["GATC"],
        "restriction_enzymes": ["EcoRI", "BamHI"],
        "salt_na_mm": 50.0,
        "primer_conc_nm": 250.0,
    }
    resp = await async_test_client.post("/api/v1/sequences/analyze/advanced", json=payload)
    assert resp.status_code == 200
    data = resp.json()

    assert data["is_valid"] is True
    assert data["length"] == 30
    assert data["sliding_window_analysis"] is not None
    assert len(data["sliding_window_analysis"]["windows"]) > 0
    assert data["kmer_analysis"] is not None
    assert data["entropy_profile"]["normalized_entropy"] > 0.9
    assert data["thermodynamic_analysis"]["tm_santalucia_c"] is not None
    assert data["molecular_weight_analysis"]["ssdna_da"] > 0
    assert len(data["motif_scan_result"]["hits"]) > 0

    analysis_id = data["analysis_id"]

    # Test GET /api/v1/sequences/analysis/advanced/{analysis_id}
    get_resp = await async_test_client.get(f"/api/v1/sequences/analysis/advanced/{analysis_id}")
    assert get_resp.status_code == 200
    get_data = get_resp.json()
    assert get_data["analysis_id"] == analysis_id
    assert get_data["sequence_id"] == data["sequence_id"]


@pytest.mark.asyncio
async def test_api_pairwise_align_global(async_test_client: AsyncClient):
    """Verify POST /api/v1/sequences/align for global Needleman-Wunsch alignment."""
    payload = {
        "sequence_a_text": "GATTACA",
        "sequence_b_text": "GCATGCU",
        "alignment_type": "global",
        "match_score": 2.0,
        "mismatch_penalty": -1.0,
        "gap_open_penalty": -5.0,
        "gap_extend_penalty": -1.0,
    }
    resp = await async_test_client.post("/api/v1/sequences/align", json=payload)
    assert resp.status_code == 200
    data = resp.json()

    assert data["alignment_type"] == "global"
    assert "Needleman-Wunsch" in data["algorithm"]
    assert data["score"] == 2.0
    assert data["matches"] == 3
    assert len(data["position_map"]) == 7
    assert len(data["differences_a_to_b"]) > 0
    assert len(data["differences_b_to_a"]) > 0

    alignment_id = data["alignment_id"]

    # Test GET /api/v1/sequences/alignment/{alignment_id}
    get_resp = await async_test_client.get(f"/api/v1/sequences/alignment/{alignment_id}")
    assert get_resp.status_code == 200
    get_data = get_resp.json()
    assert get_data["alignment_id"] == alignment_id
    assert get_data["score"] == 2.0


@pytest.mark.asyncio
async def test_api_pairwise_align_local(async_test_client: AsyncClient):
    """Verify POST /api/v1/sequences/align for local Smith-Waterman alignment."""
    payload = {
        "sequence_a_text": "AAAAATGCTAGCTAGCTAGAAAA",
        "sequence_b_text": "CCCCATGCTAGCTAGCTAGCCCC",
        "alignment_type": "local",
    }
    resp = await async_test_client.post("/api/v1/sequences/align", json=payload)
    assert resp.status_code == 200
    data = resp.json()

    assert data["alignment_type"] == "local"
    assert "Smith-Waterman" in data["algorithm"]
    assert data["aligned_sequence_a"] == "ATGCTAGCTAGCTAG"
    assert data["aligned_sequence_b"] == "ATGCTAGCTAGCTAG"
    assert data["matches"] == 15
    assert data["identity_percent"] == 100.0


@pytest.mark.asyncio
async def test_api_pairwise_align_safety_limit(async_test_client: AsyncClient):
    """Verify cell exhaustion protection returning HTTP 413."""
    payload = {
        "sequence_a_text": "A" * 10000,
        "sequence_b_text": "T" * 10000,
        "alignment_type": "global",
    }
    resp = await async_test_client.post("/api/v1/sequences/align", json=payload)
    # 10k * 10k = 100M cells > 50M limit -> 413 Payload Too Large
    assert resp.status_code == 413
    assert "exceeds safety limit" in resp.json()["detail"]
