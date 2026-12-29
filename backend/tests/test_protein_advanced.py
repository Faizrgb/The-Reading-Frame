"""
Comprehensive Unit and API Integration Tests for Protein Workbench Phase 1:
- Charge-vs-pH Titration Profile (Bjellqvist pKa, Henderson-Hasselbalch, pI bisection)
- 12-Group Biochemical Partitioning
- Information-Theoretic Sequence Complexity (Shannon entropy, normalized entropy, diversity)
- Multi-Scale Hydropathy (Kyte-Doolittle, Hopp-Woods, Eisenberg, Wimley-White)
- Hydrophobicity Summary Statistics & Contiguous Hydrophobic Segment Detection
- Eisenberg Hydrophobic Moment (Alpha-helix 100°, Beta-strand 160°)
- Scientific Contextual Notes & Chou-Fasman Limitations
- API Endpoint POST /api/v1/proteins/analyze/advanced and Database Persistence
"""

import math
import pytest
import pytest_asyncio
from httpx import AsyncClient, ASGITransport
from sqlalchemy.ext.asyncio import create_async_engine, async_sessionmaker, AsyncSession

from app.main import app
from app.database import get_db
from app.models import Base
from app.bio.protein import (
    validate_protein_sequence,
    compute_protein_properties,
    compute_charge_vs_ph,
    compute_grouped_composition,
    compute_sequence_complexity,
    compute_multiscale_hydropathy_profile,
    compute_hydrophobicity_stats,
    compute_hydrophobic_moment,
    compute_advanced_protein_properties,
    HYDROPATHY_SCALES,
    RESIDUE_GROUPS,
    STANDARD_AMINO_ACIDS,
)


# Test Sequences
UBIQUITIN_20 = "MQIFVKTLTGKTITLEVEPS"
POLY_ALA = "AAAAAAAAAAAA"
POLY_GLU = "EEEEEEEEEEEE"
POLY_LYS = "KKKKKKKKKKKK"
ALL_20_AAS = "ACDEFGHIKLMNPQRSTVWY"
# Classic amphipathic alpha-helix model: polar/nonpolar repeating with ~3.6 period
AMPHIPATHIC_HELIX = "LEELLKKLLEELLKKLLEEL"


# ═══════════════════════════════════════════════════════════════════════════════
# Unit Tests: Charge vs pH & pI Bisection
# ═══════════════════════════════════════════════════════════════════════════════

class TestChargeVsPH:
    def test_titration_curve_monotonicity(self):
        """Net charge must strictly decrease (or be non-increasing) as pH increases."""
        profile = compute_charge_vs_ph(UBIQUITIN_20, ph_min=0.0, ph_max=14.0, ph_step=0.5)
        assert len(profile.points) == 29
        charges = [p.charge for p in profile.points]
        for i in range(len(charges) - 1):
            assert charges[i] >= charges[i + 1], f"Charge increased at step {i}: {charges[i]} < {charges[i+1]}"

    def test_charge_extremes(self):
        """At low pH (pH=0), all protonatable groups are protonated (net positive).
        At high pH (pH=14), all groups are deprotonated (net negative)."""
        profile = compute_charge_vs_ph(UBIQUITIN_20, ph_min=0.0, ph_max=14.0, ph_step=1.0)
        assert profile.points[0].charge > 0  # pH 0
        assert profile.points[-1].charge < 0  # pH 14

    def test_poly_basic_and_poly_acidic_pi(self):
        """Poly-Lys should have a high pI (> 9.0), Poly-Glu should have a low pI (< 4.0)."""
        lys_profile = compute_charge_vs_ph(POLY_LYS)
        glu_profile = compute_charge_vs_ph(POLY_GLU)
        assert lys_profile.isoelectric_point > 9.5
        assert glu_profile.isoelectric_point < 4.5

    def test_pi_bisection_accuracy(self):
        """At the computed pI, the net charge must be within 0.05 of zero."""
        profile = compute_charge_vs_ph(UBIQUITIN_20)
        pi = profile.isoelectric_point
        # Calculate charge at pI using a small bracket around pI
        test_profile = compute_charge_vs_ph(UBIQUITIN_20, ph_min=pi - 0.1, ph_max=pi + 0.1, ph_step=0.1)
        # Find the point closest to pI
        closest_point = min(test_profile.points, key=lambda pt: abs(pt.ph - pi))
        assert abs(closest_point.charge) < 0.05

    def test_charge_profile_note_present(self):
        profile = compute_charge_vs_ph(UBIQUITIN_20)
        assert "Bjellqvist" in profile.note
        assert "Henderson-Hasselbalch" in profile.note

    def test_charge_invalid_ph_range_raises(self):
        with pytest.raises(ValueError, match="strictly less than"):
            compute_charge_vs_ph(UBIQUITIN_20, ph_min=7.0, ph_max=7.0)
        with pytest.raises(ValueError, match="positive"):
            compute_charge_vs_ph(UBIQUITIN_20, ph_step=0.0)

    def test_charge_nonstandard_residue_raises(self):
        with pytest.raises(ValueError, match="Unrecognized or non-standard"):
            compute_charge_vs_ph("MQIFVKTLTXKTITLEVEPS")


# ═══════════════════════════════════════════════════════════════════════════════
# Unit Tests: 12-Group Biochemical Partitioning
# ═══════════════════════════════════════════════════════════════════════════════

class TestGroupedComposition:
    def test_all_12_groups_present(self):
        grouped = compute_grouped_composition(ALL_20_AAS)
        assert len(grouped.groups) == 12
        expected_groups = [
            "acidic", "basic", "charged", "polar_uncharged", "nonpolar",
            "aromatic", "aliphatic", "sulfur_containing", "glycine", "proline",
            "cysteine", "hydrophobic"
        ]
        for g in expected_groups:
            assert g in grouped.groups
            assert "count" in grouped.groups[g]
            assert "percent" in grouped.groups[g]
            assert "percentage" in grouped.groups[g]

    def test_all_20_aas_partitioning(self):
        """With one of each AA, specific group counts should match defined membership."""
        grouped = compute_grouped_composition(ALL_20_AAS)
        # Acidic: D, E (2)
        assert grouped.groups["acidic"]["count"] == 2
        # Basic: K, R, H (3)
        assert grouped.groups["basic"]["count"] == 3
        # Charged: D, E, K, R, H (5)
        assert grouped.groups["charged"]["count"] == 5
        # Aromatic: F, Y, W (3)
        assert grouped.groups["aromatic"]["count"] == 3
        # Aliphatic: A, V, L, I, P (5)
        assert grouped.groups["aliphatic"]["count"] == 5
        # Sulfur: C, M (2)
        assert grouped.groups["sulfur_containing"]["count"] == 2
        # Glycine: G (1)
        assert grouped.groups["glycine"]["count"] == 1
        # Proline: P (1)
        assert grouped.groups["proline"]["count"] == 1
        # Cysteine: C (1)
        assert grouped.groups["cysteine"]["count"] == 1

    def test_percentages_correct(self):
        grouped = compute_grouped_composition(POLY_ALA)
        assert grouped.groups["aliphatic"]["count"] == len(POLY_ALA)
        assert grouped.groups["aliphatic"]["percentage"] == 100.0
        assert grouped.groups["acidic"]["count"] == 0
        assert grouped.groups["acidic"]["percentage"] == 0.0

    def test_nonstandard_residue_raises(self):
        with pytest.raises(ValueError, match="Unrecognized or non-standard"):
            compute_grouped_composition("ACDEFGHIKLMNPQRSTVWZ")


# ═══════════════════════════════════════════════════════════════════════════════
# Unit Tests: Sequence Complexity
# ═══════════════════════════════════════════════════════════════════════════════

class TestSequenceComplexity:
    def test_homopolymer_zero_entropy(self):
        """A homopolymer (e.g. poly-Ala) has zero Shannon entropy and diversity = 1."""
        comp = compute_sequence_complexity(POLY_ALA)
        assert comp.shannon_entropy == 0.0
        assert comp.normalized_entropy == 0.0
        assert comp.residue_diversity == 1
        assert comp.dominant_residue == "A"
        assert comp.dominant_fraction == 1.0

    def test_uniform_distribution_max_entropy(self):
        """A sequence with equal representation of all 20 AAs has maximum entropy = log2(20) ≈ 4.3219 bits."""
        comp = compute_sequence_complexity(ALL_20_AAS)
        expected_max_entropy = math.log2(20)
        assert abs(comp.shannon_entropy - expected_max_entropy) < 1e-4
        assert abs(comp.normalized_entropy - 1.0) < 1e-4
        assert comp.residue_diversity == 20
        assert comp.max_possible_diversity == 20
        assert abs(comp.dominant_fraction - 0.05) < 1e-4
        assert "relative to the observed residue alphabet" in comp.note.lower()

    def test_empty_sequence_complexity(self):
        comp = compute_sequence_complexity("")
        assert comp.shannon_entropy == 0.0
        assert comp.residue_diversity == 0

    def test_nonstandard_residue_raises(self):
        with pytest.raises(ValueError, match="Unrecognized or non-standard"):
            compute_sequence_complexity("MQIFVKTLTXKTITLEVEPS")


# ═══════════════════════════════════════════════════════════════════════════════
# Unit Tests: Multi-Scale Hydropathy
# ═══════════════════════════════════════════════════════════════════════════════

class TestMultiScaleHydropathy:
    def test_all_four_scales_supported(self):
        for scale in ["kyte_doolittle", "hopp_woods", "eisenberg", "wimley_white"]:
            profile = compute_multiscale_hydropathy_profile(UBIQUITIN_20, scale_name=scale, window=5)
            assert profile.scale_name == scale
            assert profile.scale_property is not None
            assert profile.direction is not None
            assert profile.unit is not None
            assert profile.citation is not None
            assert len(profile.points) == len(UBIQUITIN_20) - 5 + 1
            for pt in profile.points:
                assert isinstance(pt.position, int)
                assert isinstance(pt.value, float)

    def test_invalid_scale_raises(self):
        with pytest.raises(ValueError, match="Unknown hydropathy scale"):
            compute_multiscale_hydropathy_profile(UBIQUITIN_20, scale_name="nonexistent_scale")

    def test_window_smaller_than_three_raises(self):
        with pytest.raises(ValueError, match="Window size.*must be at least 3"):
            compute_multiscale_hydropathy_profile(UBIQUITIN_20, scale_name="kyte_doolittle", window=2)

    def test_nonstandard_residue_raises(self):
        with pytest.raises(ValueError, match="Unrecognized or non-standard"):
            compute_multiscale_hydropathy_profile("MQIFVKTLTXKTITLEVEPS", scale_name="kyte_doolittle", window=5)

    def test_window_larger_than_sequence(self):
        """When window exceeds sequence length, an empty profile is returned."""
        profile = compute_multiscale_hydropathy_profile("MKL", scale_name="kyte_doolittle", window=9)
        assert len(profile.points) == 0

    def test_hydropathy_stats_and_segments_kyte_doolittle(self):
        """Hydrophobic segment detection should identify contiguous high-hydrophobicity stretches on Kyte-Doolittle."""
        seq = "KKK" + "ILVILVILV" + "KKK"  # Hydrophilic flanking, strong hydrophobic core
        stats = compute_hydrophobicity_stats(
            seq,
            scale_name="kyte_doolittle",
            segment_threshold=1.5,
            min_segment_length=4,
        )
        assert stats.mean is not None
        assert stats.minimum <= stats.mean <= stats.maximum
        assert stats.std_dev >= 0.0
        assert stats.direction == "higher_is_more_hydrophobic"
        assert len(stats.high_hydrophobicity_segments) >= 1
        seg = stats.high_hydrophobicity_segments[0]
        assert seg["start"] >= 4
        assert seg["end"] <= 12
        assert seg["length"] >= 4
        assert seg["mean_score"] > 1.5

    def test_hydropathy_stats_and_segments_wimley_white_polarity(self):
        """Wimley-White has lower/negative ΔG as more hydrophobic."""
        seq = "KKK" + "LLLLFFFF" + "KKK"
        stats = compute_hydrophobicity_stats(
            seq,
            scale_name="wimley_white",
            segment_threshold=-0.5,
            min_segment_length=4,
        )
        assert stats.direction == "lower_is_more_hydrophobic"
        assert len(stats.high_hydrophobicity_segments) >= 1
        seg = stats.high_hydrophobicity_segments[0]
        assert seg["start"] >= 4
        assert seg["end"] <= 11
        assert seg["mean_score"] <= -0.5

    def test_stats_invalid_min_segment_length_raises(self):
        with pytest.raises(ValueError, match="min_segment_length.*must be at least 1"):
            compute_hydrophobicity_stats(UBIQUITIN_20, min_segment_length=0)


# ═══════════════════════════════════════════════════════════════════════════════
# Unit Tests: Eisenberg Hydrophobic Moment
# ═══════════════════════════════════════════════════════════════════════════════

class TestHydrophobicMoment:
    def test_amphipathic_helix_high_moment(self):
        """An amphipathic alpha-helix should yield a significantly higher moment at 100° than a homopolymer."""
        helix_res = compute_hydrophobic_moment(
            AMPHIPATHIC_HELIX,
            window=11,
            angle_deg=100.0,
            scale_name="eisenberg",
        )
        poly_res = compute_hydrophobic_moment(
            POLY_ALA,
            window=11,
            angle_deg=100.0,
            scale_name="eisenberg",
        )
        assert helix_res.structural_context == "alpha_helix"
        assert helix_res.max_moment > poly_res.max_moment
        assert len(helix_res.profile) > 0

    def test_beta_strand_moment_angle(self):
        res = compute_hydrophobic_moment(
            AMPHIPATHIC_HELIX,
            window=9,
            angle_deg=160.0,
            scale_name="eisenberg",
        )
        assert res.structural_context == "beta_strand"
        assert res.angular_periodicity_deg == 160.0

    def test_window_too_large_returns_fallback(self):
        res = compute_hydrophobic_moment("MKL", window=11)
        assert len(res.profile) == 0
        assert res.mean_moment == 0.0

    def test_nonstandard_residue_raises(self):
        with pytest.raises(ValueError, match="Unrecognized or non-standard"):
            compute_hydrophobic_moment("MQIFVKTLTXKTITLEVEPS", window=11)


# ═══════════════════════════════════════════════════════════════════════════════
# Unit Tests: Advanced Protein Properties Orchestrator
# ═══════════════════════════════════════════════════════════════════════════════

class TestAdvancedProteinProperties:
    def test_full_orchestration(self):
        adv = compute_advanced_protein_properties(UBIQUITIN_20)
        assert adv.charge_vs_ph is not None
        assert adv.grouped_composition is not None
        assert adv.sequence_complexity is not None
        assert len(adv.multi_scale_profiles) == 4
        assert len(adv.hydrophobicity_stats) == 4
        assert len(adv.hydrophobic_moments) == 2  # alpha-helix (100°) and beta-strand (160°)


# ═══════════════════════════════════════════════════════════════════════════════
# API Integration Tests: POST /api/v1/proteins/analyze/advanced
# ═══════════════════════════════════════════════════════════════════════════════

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
async def test_api_protein_analyze_baseline_backward_compat(async_test_client: AsyncClient):
    """Verify standard POST /api/v1/proteins/analyze remains fully functional."""
    payload = {
        "sequence": UBIQUITIN_20,
        "hydrophobicity_window": 7,
    }
    resp = await async_test_client.post("/api/v1/proteins/analyze", json=payload)
    assert resp.status_code == 200
    data = resp.json()
    assert data["is_valid"] is True
    assert data["length"] == 20
    assert data["molecular_weight"] > 1000
    assert data["theoretical_pi"] is not None
    assert "Chou-Fasman" in data["secondary_structure"]["note"]


@pytest.mark.asyncio
async def test_api_protein_analyze_advanced_endpoint(async_test_client: AsyncClient):
    """Verify POST /api/v1/proteins/analyze/advanced returns all Phase 1 capabilities."""
    payload = {
        "sequence": UBIQUITIN_20,
        "hydrophobicity_window": 5,
        "ph_min": 2.0,
        "ph_max": 12.0,
        "ph_step": 1.0,
        "segment_threshold": 0.0,
        "min_segment_length": 3,
        "moment_window": 9,
    }
    resp = await async_test_client.post("/api/v1/proteins/analyze/advanced", json=payload)
    assert resp.status_code == 200
    data = resp.json()

    assert data["is_valid"] is True
    assert data["analysis_id"] is not None
    assert data["protein_id"] is not None
    assert data["length"] == 20

    # Charge vs pH
    assert data["charge_vs_ph"] is not None
    assert len(data["charge_vs_ph"]["points"]) == 11
    assert data["charge_vs_ph"]["isoelectric_point"] > 0
    assert "Bjellqvist" in data["charge_vs_ph"]["note"]

    # Grouped Composition
    assert data["grouped_composition"] is not None
    assert len(data["grouped_composition"]["groups"]) == 12

    # Sequence Complexity
    assert data["sequence_complexity"] is not None
    assert data["sequence_complexity"]["shannon_entropy"] > 0
    assert data["sequence_complexity"]["residue_diversity"] > 0

    # Multi-scale profiles
    assert data["multi_scale_profiles"] is not None
    assert len(data["multi_scale_profiles"]) == 4

    # Hydrophobicity stats
    assert data["hydrophobicity_stats"] is not None
    assert len(data["hydrophobicity_stats"]) == 4

    # Hydrophobic moments
    assert data["hydrophobic_moments"] is not None
    assert len(data["hydrophobic_moments"]) == 2
    assert data["hydrophobic_moments"][0]["structural_context"] == "alpha_helix"
    assert data["hydrophobic_moments"][1]["structural_context"] == "beta_strand"

    # Test retrieval from database
    protein_id = data["protein_id"]
    analysis_id = data["analysis_id"]
    get_resp = await async_test_client.get(f"/api/v1/proteins/{protein_id}/analysis/{analysis_id}")
    assert get_resp.status_code == 200
    get_data = get_resp.json()
    assert get_data["protein_id"] == protein_id
    assert get_data["analysis_id"] == analysis_id
    assert get_data["full_result"]["advanced"]["sequence_complexity"]["shannon_entropy"] > 0


@pytest.mark.asyncio
async def test_api_protein_analyze_advanced_invalid_sequence(async_test_client: AsyncClient):
    """Verify invalid protein sequence handling."""
    payload = {
        "sequence": "MKLRI!@#$",
    }
    resp = await async_test_client.post("/api/v1/proteins/analyze/advanced", json=payload)
    assert resp.status_code == 200
    data = resp.json()
    assert data["is_valid"] is False
    assert len(data["errors"]) > 0
