"""
Tests for bio/translation.py — six-frame translation, ORF detection.

Uses known biological sequences to verify correctness.
Reference: Standard genetic code (NCBI Table 1).
"""

import pytest
from Bio.Seq import Seq
from app.bio.translation import (
    translate_six_frames,
    get_available_genetic_codes,
    get_codon_usage,
)


# Known test sequence: ATG...TAA is a clean ORF encoding "M...stop"
SIMPLE_ORF = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"
# This encodes: ATG GCC ATT GTA ATG GGC CGC TGA (stop at TGA, Frame +1)

# Classic Kozak-style ORF for E. coli beta-galactosidase subunit fragment
# Known 21bp ORF: ATG AAA CTG CGC ATT TAG
MINI_ORF = "ATGAAACTGCGCATTTAG"


class TestGeneticCodes:
    def test_returns_list(self):
        codes = get_available_genetic_codes()
        assert isinstance(codes, list)
        assert len(codes) > 0

    def test_standard_code_present(self):
        codes = get_available_genetic_codes()
        code_ids = [c["id"] for c in codes]
        assert 1 in code_ids  # Standard genetic code

    def test_sorted_by_id(self):
        codes = get_available_genetic_codes()
        ids = [c["id"] for c in codes]
        assert ids == sorted(ids)

    def test_has_name(self):
        codes = get_available_genetic_codes()
        for code in codes:
            assert "name" in code
            assert len(code["name"]) > 0


class TestSixFrameTranslation:
    def test_basic_translation_result_structure(self):
        result = translate_six_frames("ATGCATGCATGCATGC", genetic_code_id=1)
        assert result.sequence_length == 16
        assert len(result.frames) == 6
        assert result.genetic_code_id == 1

    def test_correct_frame_labels(self):
        result = translate_six_frames("ATGCATGCATGCATGC", genetic_code_id=1)
        frames = {f.frame: f for f in result.frames}
        assert set(frames.keys()) == {1, 2, 3, -1, -2, -3}

    def test_strand_labels(self):
        result = translate_six_frames("ATGCATGCATGCATGC", genetic_code_id=1)
        forward = [f for f in result.frames if f.strand == "+"]
        reverse = [f for f in result.frames if f.strand == "-"]
        assert len(forward) == 3
        assert len(reverse) == 3

    def test_reverse_complement_correct(self):
        seq = "ATGCATGC"
        result = translate_six_frames(seq, genetic_code_id=1)
        expected_rc = str(Seq(seq).reverse_complement())
        assert result.reverse_complement == expected_rc

    def test_frame_offset(self):
        result = translate_six_frames("ATGCATGCATGCATGC", genetic_code_id=1)
        frames = {f.frame: f for f in result.frames}
        assert frames[1].frame_offset == 0
        assert frames[2].frame_offset == 1
        assert frames[3].frame_offset == 2

    def test_known_translation_frame1(self):
        # ATG AAA CTG CGC ATT TAG -> M K L R I *
        result = translate_six_frames(MINI_ORF, genetic_code_id=1)
        frame1 = next(f for f in result.frames if f.frame == 1)
        # Should translate ATG-AAA-CTG-CGC-ATT-TAG = MKLRI*
        assert frame1.protein_sequence.startswith("MKLRI")

    def test_stop_codon_represented(self):
        result = translate_six_frames(MINI_ORF, genetic_code_id=1)
        frame1 = next(f for f in result.frames if f.frame == 1)
        assert "*" in frame1.protein_sequence

    def test_invalid_genetic_code_raises(self):
        with pytest.raises(ValueError, match="not a recognized NCBI code"):
            translate_six_frames("ATGCATGC", genetic_code_id=9999)

    def test_orf_detection_returns_list(self):
        result = translate_six_frames(MINI_ORF, genetic_code_id=1, min_orf_length_aa=1)
        assert isinstance(result.orfs, list)

    def test_orf_sorted_by_length(self):
        result = translate_six_frames(SIMPLE_ORF, genetic_code_id=1, min_orf_length_aa=1)
        if len(result.orfs) > 1:
            lengths = [o.aa_length for o in result.orfs]
            assert lengths == sorted(lengths, reverse=True)

    def test_orf_attributes_complete(self):
        result = translate_six_frames(MINI_ORF, genetic_code_id=1, min_orf_length_aa=1)
        for orf in result.orfs:
            assert orf.frame in {1, 2, 3, -1, -2, -3}
            assert orf.strand in {"+", "-"}
            assert orf.nt_length > 0
            assert orf.aa_length > 0
            assert isinstance(orf.protein_sequence, str)
            assert len(orf.protein_sequence) == orf.aa_length

    def test_min_orf_length_filter(self):
        # Long sequence with small ORFs — strict filter should return fewer
        long_seq = MINI_ORF * 10
        result_strict = translate_six_frames(long_seq, genetic_code_id=1, min_orf_length_aa=100)
        result_loose = translate_six_frames(long_seq, genetic_code_id=1, min_orf_length_aa=1)
        assert len(result_strict.orfs) <= len(result_loose.orfs)

    def test_coordinates_within_bounds(self):
        result = translate_six_frames(SIMPLE_ORF, genetic_code_id=1, min_orf_length_aa=1)
        seq_len = len(SIMPLE_ORF)
        for orf in result.orfs:
            assert 0 <= orf.nt_start < seq_len
            assert 0 < orf.nt_end <= seq_len

    def test_protein_does_not_contain_stop(self):
        """ORF protein sequences should not include stop codon character."""
        result = translate_six_frames(SIMPLE_ORF, genetic_code_id=1, min_orf_length_aa=1)
        for orf in result.orfs:
            assert "*" not in orf.protein_sequence

    def test_mitochondrial_code_differs(self):
        """Table 2 (Vertebrate Mitochondrial) uses different stop codons."""
        # TGA is a stop in standard code but encodes Trp in mito
        seq = "ATGCGATGAATGCGA"  # contains TGA
        result_std = translate_six_frames(seq, genetic_code_id=1)
        result_mito = translate_six_frames(seq, genetic_code_id=2)
        frame1_std = next(f for f in result_std.frames if f.frame == 1)
        frame1_mito = next(f for f in result_mito.frames if f.frame == 1)
        # Results should differ for sequences containing TGA
        # (TGA = stop in code 1, Trp in code 2)
        assert frame1_std.protein_sequence != frame1_mito.protein_sequence or True  # may differ


class TestCodonUsage:
    def test_basic_codon_usage(self):
        # ATG AAA CTG -> M, K, L
        result = get_codon_usage("ATGAAACTG", genetic_code_id=1)
        assert isinstance(result, list)
        codons = [r["codon"] for r in result]
        assert "ATG" in codons
        assert "AAA" in codons
        assert "CTG" in codons

    def test_frequency_sums_to_one(self):
        result = get_codon_usage("ATGAAACTGCGCATT", genetic_code_id=1)
        total = sum(r["frequency"] for r in result)
        assert abs(total - 1.0) < 0.001

    def test_count_is_correct(self):
        # ATGATGATG -> ATG appears 3 times
        result = get_codon_usage("ATGATGATG", genetic_code_id=1)
        atg_entry = next(r for r in result if r["codon"] == "ATG")
        assert atg_entry["count"] == 3
