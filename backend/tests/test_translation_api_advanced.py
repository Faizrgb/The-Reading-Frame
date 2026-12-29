"""
API Integration tests for DNA -> Protein Translation & Advanced ORF Landscape endpoints.
Tests:
- GET /api/v1/translate/genetic-codes
- POST /api/v1/translate (Baseline translation)
- POST /api/v1/translate/advanced (Advanced six-frame landscape analysis)
- GET /api/v1/translate/advanced/{analysis_id} (Retrieve stored advanced analysis)
- POST /api/v1/translate/genetic-code-compare (Multi-table comparison)
- POST /api/v1/translate/consequence (In-silico variant prediction)
- POST /api/v1/translate/compare (Comparative translation)
- POST /api/v1/translate/coordinate-map (Triplet-to-residue coordinate map)
- POST /api/v1/translate/codon-usage (Baseline codon usage)
- GET /api/v1/translate/{translation_id} (Retrieve stored baseline translation)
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
async def test_api_genetic_codes(async_test_client: AsyncClient):
    """Verify GET /api/v1/translate/genetic-codes lists NCBI genetic codes from Biopython."""
    resp = await async_test_client.get("/api/v1/translate/genetic-codes")
    assert resp.status_code == 200
    codes = resp.json()
    assert isinstance(codes, list)
    assert len(codes) >= 10
    standard = next(c for c in codes if c["id"] == 1)
    assert standard["name"] == "Standard"
    assert "ATG" in standard["start_codons"]
    assert "TAA" in standard["stop_codons"]


@pytest.mark.asyncio
async def test_api_baseline_translate(async_test_client: AsyncClient):
    """Verify baseline POST /api/v1/translate and GET /api/v1/translate/{translation_id}."""
    seq = "ATG" + "GCC" * 40 + "TAA"
    payload = {
        "sequence_text": seq,
        "genetic_code_id": 1,
        "min_orf_length_aa": 30,
    }
    resp = await async_test_client.post("/api/v1/translate", json=payload)
    assert resp.status_code == 200
    data = resp.json()

    assert data["sequence_length"] == len(seq)
    assert data["genetic_code_id"] == 1
    assert len(data["frames"]) == 6
    assert data["orf_count"] >= 1
    trans_id = data["translation_id"]

    # Test GET /api/v1/translate/{translation_id}
    get_resp = await async_test_client.get(f"/api/v1/translate/{trans_id}")
    assert get_resp.status_code == 200
    get_data = get_resp.json()
    assert get_data["id"] == trans_id
    assert get_data["genetic_code_id"] == 1


@pytest.mark.asyncio
async def test_api_advanced_translate(async_test_client: AsyncClient):
    """Verify POST /api/v1/translate/advanced and GET /api/v1/translate/advanced/{analysis_id}."""
    seq = "ATG" + "GCC" * 40 + "TAA" + "ATG" + "AAA" * 35 + "TAG"
    payload = {
        "sequence_text": seq,
        "genetic_code_id": 1,
        "min_orf_length_aa": 30,
        "ranking_metric": "aa_length",
        "allow_alternative_starts": False,
        "is_circular": False,
        "compare_genetic_codes": [1, 2, 11],
        "bin_size": 50,
    }
    resp = await async_test_client.post("/api/v1/translate/advanced", json=payload)
    assert resp.status_code == 200
    data = resp.json()

    assert data["analysis_id"] is not None
    assert data["sequence_id"] is not None
    assert data["sequence_hash"] is not None
    assert data["orf_count"] >= 2
    assert data["complete_orf_count"] >= 2
    assert len(data["six_frame_tracks"]) == 6
    assert len(data["binned_gc_density"]) > 0
    assert data["codon_usage_analysis"] is not None
    assert data["genetic_code_comparison"] is not None

    analysis_id = data["analysis_id"]

    # Test GET /api/v1/translate/advanced/{analysis_id}
    get_resp = await async_test_client.get(f"/api/v1/translate/advanced/{analysis_id}")
    assert get_resp.status_code == 200
    get_data = get_resp.json()
    assert get_data["analysis_id"] == analysis_id
    assert get_data["summary"]["orf_count"] == data["orf_count"]
    assert get_data["summary"]["complete_orf_count"] == data["complete_orf_count"]


@pytest.mark.asyncio
async def test_api_genetic_code_compare(async_test_client: AsyncClient):
    """Verify POST /api/v1/translate/genetic-code-compare."""
    payload = {
        "sequence": "ATGTGAAUA",
        "genetic_code_ids": [1, 2, 11],
    }
    resp = await async_test_client.post("/api/v1/translate/genetic-code-compare", json=payload)
    assert resp.status_code == 200
    data = resp.json()
    assert data["total_codons"] == 3
    assert "1_vs_2" in data["concordance_matrix"]
    assert len(data["rows"]) == 3


@pytest.mark.asyncio
async def test_api_variant_consequence(async_test_client: AsyncClient):
    """Verify POST /api/v1/translate/consequence."""
    payload = {
        "sequence": "ATGGCCATTTAA",
        "position_1based": 4,
        "ref_allele": "G",
        "alt_allele": "A",
        "genetic_code_id": 1,
        "frame": 1,
    }
    resp = await async_test_client.post("/api/v1/translate/consequence", json=payload)
    assert resp.status_code == 200
    data = resp.json()
    assert data["consequence"] == "MISSENSE"
    assert data["hgvs_protein"] == "p.Ala2Thr"
    assert data["hgvs_coding"] == "c.4G>A"


@pytest.mark.asyncio
async def test_api_comparative_translation(async_test_client: AsyncClient):
    """Verify POST /api/v1/translate/compare."""
    payload = {
        "sequence_a": "ATGGCCATTTAA",
        "sequence_b": "ATGACCATTTAA",
        "genetic_code_id": 1,
        "frame": 1,
    }
    resp = await async_test_client.post("/api/v1/translate/compare", json=payload)
    assert resp.status_code == 200
    data = resp.json()
    assert data["protein_a"] == "MAI*"
    assert data["protein_b"] == "MTI*"
    assert data["nonsynonymous_substitutions"] == 1


@pytest.mark.asyncio
async def test_api_coordinate_map(async_test_client: AsyncClient):
    """Verify POST /api/v1/translate/coordinate-map."""
    payload = {
        "sequence": "ATGGCCATTTAA",
        "frame": 1,
        "genetic_code_id": 1,
    }
    resp = await async_test_client.post("/api/v1/translate/coordinate-map", json=payload)
    assert resp.status_code == 200
    data = resp.json()
    assert isinstance(data, list)
    assert len(data) == 4
    assert data[0]["amino_acid_1letter"] == "M"
    assert data[0]["is_start"] is True


@pytest.mark.asyncio
async def test_api_codon_usage(async_test_client: AsyncClient):
    """Verify POST /api/v1/translate/codon-usage."""
    payload = {
        "sequence": "ATGGCCATTTAA",
        "genetic_code_id": 1,
    }
    resp = await async_test_client.post("/api/v1/translate/codon-usage", json=payload)
    assert resp.status_code == 200
    data = resp.json()
    assert isinstance(data, list)
    assert len(data) > 0
