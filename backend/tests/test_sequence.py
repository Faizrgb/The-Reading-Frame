"""
Tests for bio/sequence.py — validation, normalization, statistics.

Uses known sequences with pre-calculated expected values for correctness verification.
"""

import pytest
from app.bio.sequence import (
    validate_sequence,
    compute_statistics,
    parse_fasta,
    detect_input_type,
    IUPAC_CODES,
)


# ---- FASTA parsing ----

def test_parse_fasta_single():
    fasta = ">seq1 Test sequence\nATGCATGCATGC\n"
    records = parse_fasta(fasta)
    assert len(records) == 1
    assert records[0].sequence_id == "seq1"
    assert records[0].description == "Test sequence"
    assert records[0].clean_sequence == "ATGCATGCATGC"


def test_parse_fasta_multi():
    fasta = ">seq1\nATGC\n>seq2\nGGGG\n"
    records = parse_fasta(fasta)
    assert len(records) == 2
    assert records[1].clean_sequence == "GGGG"


def test_parse_fasta_multiline():
    fasta = ">gene\nATGC\nATGC\nATGC\n"
    records = parse_fasta(fasta)
    assert records[0].clean_sequence == "ATGCATGCATGC"


def test_detect_input_type():
    assert detect_input_type(">header\nATGC") == "fasta"
    assert detect_input_type("ATGCATGC") == "raw"
    assert detect_input_type("  ATGC  ") == "raw"


# ---- Validation ----

def test_validate_empty():
    result = validate_sequence("")
    assert not result.is_valid
    assert len(result.errors) > 0


def test_validate_valid_dna():
    result = validate_sequence("ATGCATGCATGC")
    assert result.is_valid
    assert result.clean_sequence == "ATGCATGCATGC"
    assert result.clean_length == 12


def test_validate_lowercase_normalized():
    result = validate_sequence("atgcatgc")
    assert result.is_valid
    assert result.clean_sequence == "ATGCATGC"
    assert any("uppercase" in n.lower() for n in result.normalization_notes)


def test_validate_invalid_characters():
    result = validate_sequence("ATGC!XYZ")
    # Should report errors about invalid chars
    assert len(result.invalid_characters) > 0
    assert "!" in result.invalid_characters or "X" in result.invalid_characters


def test_validate_rna_converted():
    result = validate_sequence("AUGCAUGCAUGC")
    # U should be converted to T
    assert result.clean_sequence == "ATGCATGCATGC"
    assert any("uracil" in n.lower() or "u" in n.lower() for n in result.normalization_notes)


def test_validate_ambiguous_bases():
    result = validate_sequence("ATGCNNATGC")
    # N is valid IUPAC, should produce warnings not errors
    assert "N" in result.ambiguous_bases
    assert len(result.warnings) > 0
    assert result.is_valid  # valid despite ambiguous bases


def test_validate_fasta_input():
    fasta = ">test\nATGCATGCATGC\n"
    result = validate_sequence(fasta)
    assert result.is_valid
    assert result.clean_sequence == "ATGCATGCATGC"


def test_validate_short_sequence_warning():
    result = validate_sequence("AT")
    assert any("codon" in w.lower() or "3" in w for w in result.warnings)


# ---- Statistics ----

class TestComputeStatistics:
    """Known-value tests for nucleotide statistics."""

    def test_basic_composition(self):
        # AATTGGCC -> A=2, T=2, G=2, C=2, GC=50%
        stats = compute_statistics("AATTGGCC")
        assert stats.a_count == 2
        assert stats.t_count == 2
        assert stats.g_count == 2
        assert stats.c_count == 2
        assert stats.gc_percent == 50.0
        assert stats.at_percent == 50.0

    def test_all_gc(self):
        stats = compute_statistics("GGGGCCCC")
        assert stats.gc_percent == 100.0
        assert stats.at_percent == 0.0

    def test_all_at(self):
        stats = compute_statistics("AAAATTTT")
        assert stats.gc_percent == 0.0
        assert stats.at_percent == 100.0

    def test_sequence_hash_consistency(self):
        stats1 = compute_statistics("ATGCATGC")
        stats2 = compute_statistics("ATGCATGC")
        assert stats1.sequence_hash == stats2.sequence_hash

    def test_sequence_hash_differs(self):
        stats1 = compute_statistics("ATGC")
        stats2 = compute_statistics("GGGG")
        assert stats1.sequence_hash != stats2.sequence_hash

    def test_percentages_sum_to_100(self):
        stats = compute_statistics("ATGCATGCATGC")
        total = stats.a_percent + stats.t_percent + stats.g_percent + stats.c_percent
        assert abs(total - 100.0) < 0.01

    def test_ambiguous_not_counted_in_standard(self):
        # ATGCN: N is ambiguous, should not be in ATGC percentages
        stats = compute_statistics("ATGCN")
        assert stats.ambiguous_count == 1
        assert stats.ambiguous_breakdown.get("N") == 1
        # Standard base percentages based on 4 standard bases
        total_standard = stats.a_percent + stats.t_percent + stats.g_percent + stats.c_percent
        assert abs(total_standard - 100.0) < 0.01

    def test_high_gc_warning(self):
        # Need >75% GC without any single base exceeding 70%
        # GCGCGCGCGCAT: G=5, C=5, A=1, T=1 -> GC = 83%
        stats = compute_statistics("GCGCGCGCGCAT")
        assert stats.composition_warning is not None
        assert "gc" in stats.composition_warning.lower()

    def test_length(self):
        stats = compute_statistics("ATGCATGC")
        assert stats.length == 8
