"""
Phase 5 Test Suite: Level-4 Mutation Resolution Engine & Biopython Verification.
Verifies standardized mutation notation parsing, Biopython 1.88 codon translation,
6-state mutation taxonomy classification, and strict genotypic-phenotypic separation
without hardcoded biological lookup tables.
"""

import pytest
import inspect
from app.models_amr import AMRMutation, MutationState
from app.bio.amr.mutation_resolver import AMRMutationResolver, amr_mutation_resolver


@pytest.fixture
def resolver():
    return AMRMutationResolver()


# ============================================================================
# 1. Notation Parsing Tests
# ============================================================================

def test_parse_standard_1letter_substitution(resolver):
    """Test parsing standard 1-letter substitution notation (e.g. S83L)."""
    parsed = resolver.parse_notation("S83L", target="GyrA")
    assert parsed["target"] == "GyrA"
    assert parsed["protein_position"] == 83
    assert parsed["amino_acid_ref"] == "S"
    assert parsed["amino_acid_alt"] == "L"
    assert parsed["mutation_notation"] == "S83L"
    assert parsed["mutation_type"] == "SUBSTITUTION"
    assert parsed["screening_state"] == MutationState.KNOWN_AMR_ASSOCIATED


def test_parse_gene_prefixed_substitution(resolver):
    """Test parsing gene-prefixed notations like 'GyrA:S83L' and 'rpoB_S450L'."""
    parsed_colon = resolver.parse_notation("GyrA:S83L")
    assert parsed_colon["target"] == "GyrA"
    assert parsed_colon["protein_position"] == 83
    assert parsed_colon["amino_acid_ref"] == "S"
    assert parsed_colon["amino_acid_alt"] == "L"

    parsed_underscore = resolver.parse_notation("rpoB_S450L")
    assert parsed_underscore["target"] == "rpoB"
    assert parsed_underscore["protein_position"] == 450
    assert parsed_underscore["amino_acid_ref"] == "S"
    assert parsed_underscore["amino_acid_alt"] == "L"


def test_parse_hgvs_3letter_substitution(resolver):
    """Test parsing HGVS 3-letter protein notation (e.g. 'p.Ser83Leu', 'Ser83Leu')."""
    parsed = resolver.parse_notation("p.Ser83Leu", target="ParC")
    assert parsed["target"] == "ParC"
    assert parsed["protein_position"] == 83
    assert parsed["amino_acid_ref"] == "S"
    assert parsed["amino_acid_alt"] == "L"
    assert parsed["mutation_notation"] == "S83L"


def test_parse_nonsense_stop_mutation(resolver):
    """Test parsing nonsense mutations resulting in stop codons (e.g. 'Q123*', 'p.Gln123Ter')."""
    parsed_star = resolver.parse_notation("Q123*")
    assert parsed_star["protein_position"] == 123
    assert parsed_star["amino_acid_ref"] == "Q"
    assert parsed_star["amino_acid_alt"] == "*"
    assert parsed_star["mutation_type"] == "NONSENSE"

    parsed_ter = resolver.parse_notation("p.Gln123Ter")
    assert parsed_ter["protein_position"] == 123
    assert parsed_ter["amino_acid_ref"] == "Q"
    assert parsed_ter["amino_acid_alt"] == "*"
    assert parsed_ter["mutation_type"] == "NONSENSE"


def test_parse_dna_nucleotide_substitution(resolver):
    """Test parsing DNA-level substitution notation (e.g. 'c.248C>T')."""
    parsed = resolver.parse_notation("c.248C>T", target="gyrA")
    assert parsed["target"] == "gyrA"
    assert parsed["genomic_position"] == 248
    assert parsed["nucleotide_ref"] == "C"
    assert parsed["nucleotide_alt"] == "T"
    assert parsed["mutation_type"] == "NUCLEOTIDE_SUBSTITUTION"


def test_parse_deletion_and_insertion(resolver):
    """Test parsing deletion and insertion notations."""
    del_parsed = resolver.parse_notation("E45del", target="ampC")
    assert del_parsed["protein_position"] == 45
    assert del_parsed["amino_acid_ref"] == "E"
    assert del_parsed["amino_acid_alt"] == "-"
    assert del_parsed["mutation_type"] == "DELETION"

    ins_parsed = resolver.parse_notation("12_13insArg", target="pbp2")
    assert ins_parsed["protein_position"] == 12
    assert ins_parsed["amino_acid_ref"] == "-"
    assert ins_parsed["amino_acid_alt"] == "ARG"
    assert ins_parsed["mutation_type"] == "INSERTION"


# ============================================================================
# 2. Biopython Codon Translation Verification Tests
# ============================================================================

def test_biopython_codon_translation_nonsynonymous(resolver):
    """
    Test Biopython translation of non-synonymous codon change:
    TCG (Ser) -> TTG (Leu) in bacterial genetic code table 11.
    """
    check = resolver.verify_codon_translation("TCG", "TTG", genetic_code_table=11)
    assert check["translation_verified"] is True
    assert check["amino_acid_ref"] == "S"
    assert check["amino_acid_alt"] == "L"
    assert check["is_synonymous"] is False
    assert check["is_ambiguous"] is False


def test_biopython_codon_translation_synonymous(resolver):
    """
    Test Biopython translation of synonymous codon change:
    TCG (Ser) -> TCA (Ser) in bacterial genetic code table 11.
    """
    check = resolver.verify_codon_translation("TCG", "TCA", genetic_code_table=11)
    assert check["translation_verified"] is True
    assert check["amino_acid_ref"] == "S"
    assert check["amino_acid_alt"] == "S"
    assert check["is_synonymous"] is True


def test_biopython_codon_translation_ambiguous(resolver):
    """Test codon translation with degenerate/ambiguous IUPAC base calls."""
    check = resolver.verify_codon_translation("TCN", "TTG")
    assert check["is_ambiguous"] is True


# ============================================================================
# 3. 6-State Mutation Taxonomy Tests
# ============================================================================

def test_resolve_known_amr_associated(resolver):
    """Test resolution of documented AMR mutation."""
    raw = {
        "target": "gyrA",
        "pos": 83,
        "ref_aa": "S",
        "var_aa": "L",
        "phenotype": "Ciprofloxacin",
    }
    mutation = resolver.resolve_mutation(raw)
    assert mutation.target == "gyrA"
    assert mutation.protein_position == 83
    assert mutation.amino_acid_ref == "S"
    assert mutation.amino_acid_alt == "L"
    assert mutation.mutation_notation == "S83L"
    assert mutation.screening_state == MutationState.KNOWN_AMR_ASSOCIATED
    assert mutation.amr_association == "Ciprofloxacin"


def test_resolve_detected_unassociated_synonymous(resolver):
    """Test that synonymous mutations resolve to DETECTED_UNASSOCIATED."""
    raw = {
        "target": "gyrA",
        "protein_position": 83,
        "amino_acid_ref": "S",
        "amino_acid_alt": "S",
        "codon_ref": "TCG",
        "codon_alt": "TCA",
    }
    mutation = resolver.resolve_mutation(raw)
    assert mutation.screening_state == MutationState.DETECTED_UNASSOCIATED


def test_resolve_screened_not_detected(resolver):
    """Test explicit SCREENED_NOT_DETECTED state from verified negative evaluation."""
    raw = {
        "target": "parC",
        "mutation_notation": "S80S",
        "screening_state": MutationState.SCREENED_NOT_DETECTED,
    }
    mutation = resolver.resolve_mutation(raw)
    assert mutation.screening_state == MutationState.SCREENED_NOT_DETECTED


def test_resolve_ambiguous_mutation(resolver):
    """Test ambiguous base calls resulting in AMBIGUOUS state."""
    raw = {
        "target": "rpoB",
        "mutation_notation": "S450N",
        "codon_ref": "TCG",
        "codon_alt": "TNN",
    }
    mutation = resolver.resolve_mutation(raw)
    assert mutation.screening_state == MutationState.AMBIGUOUS


def test_genotypic_disclaimer_preservation(resolver):
    """Verify mandatory non-diagnostic disclaimer is present on all mutations."""
    mutation = resolver.resolve_mutation({"target": "gyrA", "mutation_notation": "S83L"})
    assert "Purely genotypic observation" in mutation.disclaimer


# ============================================================================
# 4. Zero Biological Hardcoding Verification
# ============================================================================

def test_no_hardcoded_mutation_tables():
    """
    Meta-test verifying zero hardcoded lists of mutations (e.g. 'KNOWN_MUTATIONS = [...]')
    exist in the mutation resolver module.
    """
    from app.bio.amr import mutation_resolver
    source_code = inspect.getsource(mutation_resolver)

    prohibited_patterns = [
        "KNOWN_AMR_MUTATIONS = [",
        "GYRA_MUTATIONS = {",
        "MUTATION_DATABASE = {",
        "RESISTANCE_MUTATIONS = [",
    ]

    for pattern in prohibited_patterns:
        assert pattern not in source_code, f"Hardcoded mutation dictionary detected: {pattern}"

    print("✓ Zero hardcoded mutation tables verified.")
