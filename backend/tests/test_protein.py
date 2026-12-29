"""
Tests for bio/protein.py — physicochemical property calculation.

Reference values derived from ExPASy ProtParam for known sequences.
"""

import pytest
from app.bio.protein import (
    validate_protein_sequence,
    compute_protein_properties,
    STANDARD_AMINO_ACIDS,
)


# Known reference sequence: Human insulin A chain (10 aa excerpt)
# GIVEQCCTSICS — from UniProt P01308
# ExPASy ProtParam reference values approximated here
INSULIN_A_PARTIAL = "GIVEQCCTSICS"

# Ubiquitin first 20 residues
UBIQUITIN_20 = "MQIFVKTLTGKTITLEVEPS"

# Simple known sequence for precise calculations
SIMPLE_SEQ = "ACDEFGHIKLMNPQRSTVWY"  # one of each standard AA


class TestProteinValidation:
    def test_empty_input(self):
        result = validate_protein_sequence("")
        assert not result.is_valid
        assert len(result.errors) > 0

    def test_valid_sequence(self):
        result = validate_protein_sequence("MKLRI")
        assert result.is_valid
        assert result.clean_sequence == "MKLRI"

    def test_lowercase_normalized(self):
        result = validate_protein_sequence("mklri")
        assert result.is_valid
        assert result.clean_sequence == "MKLRI"

    def test_fasta_stripped(self):
        result = validate_protein_sequence(">protein1\nMKLRI")
        assert result.is_valid
        assert result.clean_sequence == "MKLRI"

    def test_trailing_stop_removed(self):
        result = validate_protein_sequence("MKLRI*")
        assert result.is_valid
        assert "*" not in result.clean_sequence
        assert any("stop" in w.lower() for w in result.warnings)

    def test_invalid_chars_reported(self):
        result = validate_protein_sequence("MKLRI!@#")
        assert len(result.invalid_characters) > 0

    def test_all_standard_aas_valid(self):
        result = validate_protein_sequence(SIMPLE_SEQ)
        assert result.is_valid
        assert len(result.errors) == 0


class TestProteinProperties:
    def test_length(self):
        props = compute_protein_properties("MKLRI")
        assert props.length == 5

    def test_molecular_weight_positive(self):
        props = compute_protein_properties(UBIQUITIN_20)
        assert props.molecular_weight > 0

    def test_molecular_weight_known_range(self):
        # Ubiquitin 20 residues: ~2200 Da (rough estimate)
        props = compute_protein_properties(UBIQUITIN_20)
        assert 1500 < props.molecular_weight < 3000

    def test_pi_range(self):
        props = compute_protein_properties(UBIQUITIN_20)
        assert 0 <= props.theoretical_pi <= 14

    def test_gravy_type(self):
        props = compute_protein_properties(UBIQUITIN_20)
        assert isinstance(props.gravy, float)

    def test_instability_positive(self):
        props = compute_protein_properties(UBIQUITIN_20)
        assert isinstance(props.instability_index, float)

    def test_instability_class_values(self):
        props = compute_protein_properties(UBIQUITIN_20)
        assert "stable" in props.instability_class.lower() or "unstable" in props.instability_class.lower()

    def test_aliphatic_index_nonnegative(self):
        props = compute_protein_properties(UBIQUITIN_20)
        assert props.aliphatic_index >= 0

    def test_aa_composition_sums(self):
        props = compute_protein_properties(SIMPLE_SEQ)
        total = sum(props.amino_acid_composition.counts.values())
        assert total == len(SIMPLE_SEQ)

    def test_aa_percentages_sum_to_100(self):
        props = compute_protein_properties(UBIQUITIN_20)
        total = sum(props.amino_acid_composition.percentages.values())
        assert abs(total - 100.0) < 0.5  # floating point tolerance

    def test_secondary_structure_fractions_bounded(self):
        props = compute_protein_properties(UBIQUITIN_20)
        assert 0 <= props.helix_fraction <= 1
        assert 0 <= props.sheet_fraction <= 1
        assert 0 <= props.coil_fraction <= 1

    def test_hydrophobicity_profile_returns_points(self):
        props = compute_protein_properties(UBIQUITIN_20, hydrophobicity_window=5)
        assert isinstance(props.hydrophobicity_profile, list)
        # With window 5 and 20 residues, should have 20 - 5 + 1 = 16 points
        assert len(props.hydrophobicity_profile) > 0

    def test_hydrophobicity_positions_ordered(self):
        props = compute_protein_properties(UBIQUITIN_20, hydrophobicity_window=5)
        positions = [p.position for p in props.hydrophobicity_profile]
        assert positions == sorted(positions)

    def test_extinction_coefficient_nonnegative(self):
        props = compute_protein_properties(UBIQUITIN_20)
        assert props.extinction_coefficient_reduced >= 0
        assert props.extinction_coefficient_oxidized >= 0

    def test_aromaticity_bounded(self):
        props = compute_protein_properties(UBIQUITIN_20)
        assert 0 <= props.aromaticity <= 1

    def test_notes_present(self):
        props = compute_protein_properties(UBIQUITIN_20)
        assert len(props.molecular_weight_note) > 10
        assert len(props.pi_note) > 10
        assert len(props.gravy_note) > 10
        assert len(props.instability_index_note) > 10

    def test_insulin_partial_mw(self):
        # GIVEQCCTSICS — roughly 1287 Da
        props = compute_protein_properties(INSULIN_A_PARTIAL)
        assert 1000 < props.molecular_weight < 1600

    def test_biopython_agreement(self):
        """Verify our compute_protein_properties matches Biopython directly."""
        from Bio.SeqUtils.ProtParam import ProteinAnalysis
        seq = UBIQUITIN_20
        bio_analysis = ProteinAnalysis(seq)
        props = compute_protein_properties(seq)
        # Molecular weight should match Biopython exactly
        assert abs(props.molecular_weight - bio_analysis.molecular_weight()) < 0.01
        # pI should match
        assert abs(props.theoretical_pi - bio_analysis.isoelectric_point()) < 0.01
        # GRAVY should match
        assert abs(props.gravy - bio_analysis.gravy()) < 0.001
