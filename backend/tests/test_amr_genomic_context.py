"""
Phase 6 Test Suite: Genomic Context & Synteny Neighborhood Engine.
Verifies contig coordinate resolution, flanking feature extraction,
co-localization clustering, configurable software defaults, and enforcement
of the strict "No-False-Mobility-Inference" scientific integrity rule.
"""

import pytest
from app.models_amr import AMRGenomicContext
from app.bio.amr.genomic_context import AMRGenomicContextResolver, amr_genomic_context_resolver


@pytest.fixture
def resolver():
    return AMRGenomicContextResolver()


# ============================================================================
# 1. Coordinate & Strand Resolution Tests
# ============================================================================

def test_resolve_basic_coordinates(resolver):
    """Test extracting standard coordinates and feature metadata."""
    raw = {
        "Contig id": "NZ_CP012345.1",
        "Start": "10500",
        "Stop": "11360",
        "Strand": "+",
        "Protein identifier": "WP_000123456.1",
    }
    ctx = resolver.resolve_context(raw)
    assert ctx.contig == "NZ_CP012345.1"
    assert ctx.start == 10500
    assert ctx.end == 11360
    assert ctx.strand == "+"
    assert ctx.orientation == "FORWARD"
    assert ctx.feature_id == "WP_000123456.1"
    assert "Physical spatial proximity only" in ctx.integrity_notice


def test_resolve_inverted_coordinates(resolver):
    """Test normalization when start > end (e.g. reverse strand reporting)."""
    raw = {
        "contig": "contig_01",
        "start": "25000",
        "end": "24140",
        "strand": "-",
    }
    ctx = resolver.resolve_context(raw)
    assert ctx.start == 24140
    assert ctx.end == 25000
    assert ctx.strand == "-"
    assert ctx.orientation == "REVERSE"


def test_resolve_strand_variations(resolver):
    """Test various strand and orientation encodings."""
    assert resolver.resolve_context({"strand": "1"}).orientation == "FORWARD"
    assert resolver.resolve_context({"strand": "-1"}).orientation == "REVERSE"
    assert resolver.resolve_context({"strand": "PLUS"}).orientation == "FORWARD"
    assert resolver.resolve_context({"strand": "MINUS"}).orientation == "REVERSE"
    assert resolver.resolve_context({"strand": None}).orientation == "NOT_ASSESSED"


# ============================================================================
# 2. Flanking Feature Extraction Tests
# ============================================================================

def test_extract_flanking_features_default_window(resolver):
    """Test flanking feature identification within default 5000 bp window."""
    target_ctx = AMRGenomicContext(
        contig="contig_1",
        start=10000,
        end=11000,
        strand="+",
        feature_id="blaTEM-1",
    )

    all_features = [
        # Upstream features
        {"contig": "contig_1", "id": "gene_up1", "start": 8500, "end": 9500},   # dist = 500 bp (10000 - 9500)
        {"contig": "contig_1", "id": "gene_up2", "start": 6000, "end": 7500},   # dist = 2500 bp (10000 - 7500)
        {"contig": "contig_1", "id": "gene_up_too_far", "start": 1000, "end": 2000},  # dist = 8000 bp (outside 5kb window)
        # Downstream features
        {"contig": "contig_1", "id": "gene_down1", "start": 11500, "end": 12500},  # dist = 500 bp (11500 - 11000)
        {"contig": "contig_1", "id": "gene_down2", "start": 14000, "end": 15000},  # dist = 3000 bp (14000 - 11000)
        # Feature on different contig
        {"contig": "contig_2", "id": "gene_diff_contig", "start": 10500, "end": 11500},
    ]

    updated_ctx = resolver.extract_flanking_features(target_ctx, all_features)

    assert "gene_up1" in updated_ctx.neighboring_features
    assert "gene_up2" in updated_ctx.neighboring_features
    assert "gene_up_too_far" not in updated_ctx.neighboring_features
    assert "gene_down1" in updated_ctx.neighboring_features
    assert "gene_down2" in updated_ctx.neighboring_features
    assert "gene_diff_contig" not in updated_ctx.neighboring_features

    assert updated_ctx.distances["gene_up1"] == 500
    assert updated_ctx.distances["gene_up2"] == 2500
    assert updated_ctx.distances["gene_down1"] == 500
    assert updated_ctx.distances["gene_down2"] == 3000


def test_extract_flanking_features_custom_limits(resolver):
    """Test custom window_bp and max_features parameters."""
    target_ctx = AMRGenomicContext(contig="chr1", start=50000, end=51000, feature_id="target_gene")

    all_features = [
        {"contig": "chr1", "id": "feat_1", "start": 49000, "end": 49500},  # dist 500
        {"contig": "chr1", "id": "feat_2", "start": 48000, "end": 48500},  # dist 1500
        {"contig": "chr1", "id": "feat_3", "start": 47000, "end": 47500},  # dist 2500
    ]

    # Limit max upstream features to 1
    updated_ctx = resolver.extract_flanking_features(
        target_ctx,
        all_features,
        window_bp=10000,
        max_features=1,
    )
    assert len(updated_ctx.neighboring_features) == 1
    assert updated_ctx.neighboring_features[0] == "feat_1"


# ============================================================================
# 3. Co-Localization Clustering Tests
# ============================================================================

def test_co_localization_clustering_same_contig(resolver):
    """Test clustering of multiple AMR genes within 10,000 bp threshold on the same contig."""
    ctx_tem = AMRGenomicContext(contig="plasmid_1", start=5000, end=5860, feature_id="blaTEM-1")
    ctx_sul = AMRGenomicContext(contig="plasmid_1", start=7000, end=7800, feature_id="sul2")     # dist = 1140 bp (<10kb)
    ctx_aph = AMRGenomicContext(contig="plasmid_1", start=10000, end=10800, feature_id="aph(3')-Ia") # dist = 2200 bp (<10kb)
    ctx_distant = AMRGenomicContext(contig="plasmid_1", start=50000, end=51000, feature_id="tet(A)") # dist = 39200 bp (>10kb)

    contexts = [ctx_tem, ctx_sul, ctx_aph, ctx_distant]
    clusters = resolver.cluster_co_localized_determinants(contexts, threshold_bp=10000)

    assert len(clusters) == 2
    # First cluster: tem, sul, aph
    assert len(clusters[0]) == 3
    # Second cluster: tet (distant)
    assert len(clusters[1]) == 1

    # Verify nearby_amr_determinants annotation
    assert "sul2" in ctx_tem.nearby_amr_determinants
    assert "aph(3')-Ia" in ctx_tem.nearby_amr_determinants
    assert "tet(A)" not in ctx_tem.nearby_amr_determinants

    assert "blaTEM-1" in ctx_aph.nearby_amr_determinants
    assert ctx_distant.nearby_amr_determinants == []


def test_co_localization_clustering_distinct_contigs(resolver):
    """Test that determinants on different contigs are never clustered together."""
    ctx1 = AMRGenomicContext(contig="contig_A", start=1000, end=2000, feature_id="gene_A")
    ctx2 = AMRGenomicContext(contig="contig_B", start=1500, end=2500, feature_id="gene_B")

    clusters = resolver.cluster_co_localized_determinants([ctx1, ctx2])
    assert len(clusters) == 2
    assert ctx1.nearby_amr_determinants == []
    assert ctx2.nearby_amr_determinants == []


# ============================================================================
# 4. "No-False-Mobility-Inference" Scientific Integrity Rule Tests
# ============================================================================

def test_no_unverified_mobility_inference(resolver):
    """
    Test scientific integrity rule: Mobility/plasmid flags remain False
    unless explicit MGE / plasmid markers are annotated by the source.
    """
    raw_unannotated = {
        "contig": "contig_100",
        "start": 5000,
        "end": 6000,
        "gene": "blaCTX-M-15",
    }
    ctx = resolver.resolve_context(raw_unannotated)
    assert ctx.supported_plasmid_context is False
    assert ctx.supported_mobile_element_context is False
    assert "Physical spatial proximity only; horizontal transfer is not inferred" in ctx.integrity_notice


def test_verified_mge_markers_detected(resolver):
    """Test that verified MGE annotations (e.g. transposon, IS element) set supported_mobile_element_context."""
    raw_mge = {
        "contig": "contig_100",
        "start": 5000,
        "end": 6000,
        "Element type": "IS_ELEMENT",
        "Element subtype": "IS26",
    }
    ctx = resolver.resolve_context(raw_mge)
    assert ctx.supported_mobile_element_context is True
    assert ctx.supported_plasmid_context is False


def test_verified_plasmid_replicon_detected(resolver):
    """Test that verified plasmid replicon markers set supported_plasmid_context."""
    raw_plasmid = {
        "contig": "contig_plasmid",
        "start": 1000,
        "end": 2000,
        "Element type": "PLASMID",
        "notes": "IncFII replicon detected",
    }
    ctx = resolver.resolve_context(raw_plasmid)
    assert ctx.supported_plasmid_context is True
    assert ctx.supported_mobile_element_context is False
