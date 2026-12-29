"""
Unit tests for Pairwise Alignment Lab Engine (app/bio/alignment.py).
Tests:
- Needleman-Wunsch global alignment with affine gap penalty structure
- Smith-Waterman local alignment with affine gap penalty structure
- Column-by-column position mapping (MATCH, MISMATCH, GAP_IN_A, GAP_IN_B)
- Conserved block and variable region segmentation
- Bidirectional mutation reporting (A -> B and B -> A)
- Reverse-complement query testing & orientation determination
- Limit & combinatorial safety enforcement (HTTP 413 / max_cells guards)
"""

import pytest
from app.bio.alignment import (
    needleman_wunsch_affine,
    smith_waterman_affine,
    align_pairwise_sequences,
)


def test_needleman_wunsch_exact_match():
    """Test global alignment on two identical sequences."""
    seq = "GATTACA"
    res = align_pairwise_sequences(
        seq_a=seq,
        seq_b=seq,
        alignment_type="global",
        match_score=2.0,
        mismatch_penalty=-1.0,
        gap_open_penalty=-5.0,
        gap_extend_penalty=-1.0,
    )

    assert res.aligned_sequence_a == "GATTACA"
    assert res.aligned_sequence_b == "GATTACA"
    assert res.score == 14.0  # 7 matches * 2.0 = 14.0
    assert res.matches == 7
    assert res.mismatches == 0
    assert res.gaps == 0
    assert res.gap_openings == 0
    assert res.identity_percent == 100.0


def test_needleman_wunsch_with_gaps_and_mismatches():
    """Test global alignment with a mismatch and an internal gap."""
    seq_a = "GATTACA"
    seq_b = "GACTCA"
    res = align_pairwise_sequences(
        seq_a=seq_a,
        seq_b=seq_b,
        alignment_type="global",
        match_score=2.0,
        mismatch_penalty=-1.0,
        gap_open_penalty=-5.0,
        gap_extend_penalty=-1.0,
    )

    assert len(res.aligned_sequence_a) == len(res.aligned_sequence_b)
    assert res.matches >= 4
    assert res.gaps >= 1
    assert len(res.position_map) == len(res.aligned_sequence_a)


def test_smith_waterman_local_alignment():
    """Test local alignment finding a conserved core surrounded by divergent flanks."""
    seq_a = "AAAAAAATGCTAGCTAGCTAGAAAAAA"
    seq_b = "CCCCCCATGCTAGCTAGCTAGCCCCCC"

    # Core conserved motif: ATGCTAGCTAGCTAG (15 bp)
    res = align_pairwise_sequences(
        seq_a=seq_a,
        seq_b=seq_b,
        alignment_type="local",
        match_score=2.0,
        mismatch_penalty=-2.0,
        gap_open_penalty=-5.0,
        gap_extend_penalty=-1.0,
    )

    assert res.matches == 15
    assert res.mismatches == 0
    assert res.gaps == 0
    assert res.aligned_sequence_a == "ATGCTAGCTAGCTAG"
    assert res.aligned_sequence_b == "ATGCTAGCTAGCTAG"
    assert res.score == 30.0  # 15 * 2.0 = 30.0
    assert res.start_a_1based == 7
    assert res.end_a_1based == 21
    assert res.start_b_1based == 7
    assert res.end_b_1based == 21


def test_position_map_generation():
    """Test machine-readable column coordinate and type mapping."""
    seq_a = "GATTACA"
    seq_b = "GAATCA"
    res = align_pairwise_sequences(
        seq_a=seq_a,
        seq_b=seq_b,
        alignment_type="global",
    )

    pos_map = res.position_map
    assert len(pos_map) == res.alignment_length
    # Check first column is MATCH
    assert pos_map[0].alignment_position_1based == 1
    assert pos_map[0].column_type == "MATCH"
    assert pos_map[0].seq_a_pos_1based == 1
    assert pos_map[0].seq_b_pos_1based == 1


def test_conserved_and_variable_region_extraction():
    """Test extraction of contiguous conserved blocks and variable blocks."""
    seq_a = "AAAAACCCCGGGGG"
    seq_b = "AAAAATTTTGGGGG"
    res = align_pairwise_sequences(
        seq_a=seq_a,
        seq_b=seq_b,
        alignment_type="global",
    )

    # 2 conserved blocks of length 5 (AAAAA and GGGGG)
    assert len(res.conserved_regions) == 2
    assert res.conserved_regions[0].length == 5
    assert res.conserved_regions[0].consensus_sequence == "AAAAA"
    assert res.conserved_regions[1].length == 5
    assert res.conserved_regions[1].consensus_sequence == "GGGGG"

    # 1 variable block of length 4 (CCCC vs TTTT)
    assert len(res.variable_regions) == 1
    assert res.variable_regions[0].length == 4
    assert res.variable_regions[0].segment_a == "CCCC"
    assert res.variable_regions[0].segment_b == "TTTT"


def test_bidirectional_differences():
    """Test structured mutation reporting in both A -> B and B -> A reference frames."""
    seq_a = "GATTACA"
    seq_b = "GAATCA"
    res = align_pairwise_sequences(
        seq_a=seq_a,
        seq_b=seq_b,
        alignment_type="global",
    )

    assert len(res.differences_a_to_b) > 0
    assert len(res.differences_b_to_a) > 0

    types_a_to_b = [d.difference_type for d in res.differences_a_to_b]
    types_b_to_a = [d.difference_type for d in res.differences_b_to_a]
    assert len(types_a_to_b) == len(types_b_to_a)


def test_align_pairwise_sequences_reverse_complement():
    """Test alignment comparing forward and reverse complement."""
    seq_a = "GATTACA"
    # Reverse complement of GATTACA is TGTAATC
    seq_b_rc = "TGTAATC"

    res = align_pairwise_sequences(
        seq_a=seq_a,
        seq_b=seq_b_rc,
        alignment_type="global",
        align_reverse_complement_b=True,
    )

    assert res.orientation == "forward_vs_reverse_complement"
    assert res.identity_percent == 100.0
    assert res.matches == 7
    assert res.reverse_complement_comparison is not None
    assert res.reverse_complement_comparison.best_orientation == "reverse_complement"


def test_cell_limit_guard():
    """Test limit guard preventing excessive computational memory allocation."""
    with pytest.raises(ValueError, match="exceeds safety limit"):
        needleman_wunsch_affine(
            seq_a="A" * 1000,
            seq_b="T" * 1000,
            max_cells=500_000,  # 1M cells > 500k max
        )
