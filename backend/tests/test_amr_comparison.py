"""
Phase 8 Test Suite: Multi-Sample Comparative AMR Analysis Engine.
Verifies cross-sample resistome alignment, presence/absence matrices,
mutation comparison matrices, pairwise Jaccard similarity metrics,
core vs. accessory resistome partitioning, and TSV matrix exports.
"""

import pytest
from datetime import datetime, timezone
from app.models_amr import (
    ReconciledFinding,
    ConcordanceState,
    AMRResistance,
    AMRMutation,
    MutationState,
    AMRComparisonResponse,
)
from app.bio.amr.comparison import AMRMultiSampleComparator, amr_comparator


@pytest.fixture
def comparator():
    return AMRMultiSampleComparator()


@pytest.fixture
def mock_multi_sample_findings():
    """
    Creates mock reconciled findings for 3 distinct isolate samples:
      - Sample A: blaTEM-1 (Core), blaCTX-M-15 (Accessory), gyrA:S83L
      - Sample B: blaTEM-1 (Core), blaCTX-M-15 (Accessory), tet(A) (Accessory), gyrA:S83L, parC:S80I
      - Sample C: blaTEM-1 (Core), tet(A) (Accessory), mcr-1 (Unique to C), gyrA:D87N
    """
    # blaTEM-1 finding
    tem1_res = AMRResistance(
        mechanism="antibiotic inactivation",
        antimicrobial_class=["beta-lactams", "penicillins"],
    )
    tem1_finding = ReconciledFinding(
        finding_id="f_tem1",
        primary_determinant="blaTEM-1",
        concordance=ConcordanceState.HIGH_CONCORDANCE,
        reconciled_resistance=tem1_res,
        reconciled_mutations=[],
    )

    # blaCTX-M-15 finding
    ctxm15_res = AMRResistance(
        mechanism="antibiotic inactivation",
        antimicrobial_class=["beta-lactams", "cephalosporins"],
    )
    ctxm15_finding = ReconciledFinding(
        finding_id="f_ctxm15",
        primary_determinant="blaCTX-M-15",
        concordance=ConcordanceState.HIGH_CONCORDANCE,
        reconciled_resistance=ctxm15_res,
        reconciled_mutations=[],
    )

    # tet(A) finding
    teta_res = AMRResistance(
        mechanism="efflux pump",
        antimicrobial_class=["tetracyclines"],
    )
    teta_finding = ReconciledFinding(
        finding_id="f_teta",
        primary_determinant="tet(A)",
        concordance=ConcordanceState.HIGH_CONCORDANCE,
        reconciled_resistance=teta_res,
        reconciled_mutations=[],
    )

    # mcr-1 finding
    mcr1_res = AMRResistance(
        mechanism="target modification",
        antimicrobial_class=["polymyxins", "colistin"],
    )
    mcr1_finding = ReconciledFinding(
        finding_id="f_mcr1",
        primary_determinant="mcr-1",
        concordance=ConcordanceState.HIGH_CONCORDANCE,
        reconciled_resistance=mcr1_res,
        reconciled_mutations=[],
    )

    # gyrA S83L mutation finding
    gyra_s83l = AMRMutation(
        target="gyrA",
        protein_position=83,
        amino_acid_ref="S",
        amino_acid_alt="L",
        mutation_notation="S83L",
        mutation_type="SUBSTITUTION",
        amr_association="Ciprofloxacin resistance",
        screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
    )
    gyra_finding_ab = ReconciledFinding(
        finding_id="f_gyra_ab",
        primary_determinant="gyrA_mut",
        concordance=ConcordanceState.HIGH_CONCORDANCE,
        reconciled_resistance=AMRResistance(
            mechanism="target alteration",
            antimicrobial_class=["fluoroquinolones"],
        ),
        reconciled_mutations=[gyra_s83l],
    )

    # gyrA D87N mutation finding
    gyra_d87n = AMRMutation(
        target="gyrA",
        protein_position=87,
        amino_acid_ref="D",
        amino_acid_alt="N",
        mutation_notation="D87N",
        mutation_type="SUBSTITUTION",
        amr_association="Ciprofloxacin resistance",
        screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
    )
    gyra_finding_c = ReconciledFinding(
        finding_id="f_gyra_c",
        primary_determinant="gyrA_mut",
        concordance=ConcordanceState.HIGH_CONCORDANCE,
        reconciled_resistance=AMRResistance(
            mechanism="target alteration",
            antimicrobial_class=["fluoroquinolones"],
        ),
        reconciled_mutations=[gyra_d87n],
    )

    # parC S80I mutation finding
    parc_s80i = AMRMutation(
        target="parC",
        protein_position=80,
        amino_acid_ref="S",
        amino_acid_alt="I",
        mutation_notation="S80I",
        mutation_type="SUBSTITUTION",
        amr_association="Fluoroquinolone resistance",
        screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
    )
    parc_finding_b = ReconciledFinding(
        finding_id="f_parc_b",
        primary_determinant="parC_mut",
        concordance=ConcordanceState.HIGH_CONCORDANCE,
        reconciled_resistance=AMRResistance(
            mechanism="target alteration",
            antimicrobial_class=["fluoroquinolones"],
        ),
        reconciled_mutations=[parc_s80i],
    )

    return {
        "Sample_A": [tem1_finding, ctxm15_finding, gyra_finding_ab],
        "Sample_B": [tem1_finding, ctxm15_finding, teta_finding, gyra_finding_ab, parc_finding_b],
        "Sample_C": [tem1_finding, teta_finding, mcr1_finding, gyra_finding_c],
    }


# ============================================================================
# 1. Presence / Absence Matrix & Resistome Partitioning Tests
# ============================================================================

def test_compare_samples_presence_absence_matrix(comparator, mock_multi_sample_findings):
    """Test multi-sample presence/absence matrix generation and frequencies."""
    result = comparator.compare_samples(mock_multi_sample_findings)

    assert result["sample_ids"] == ["Sample_A", "Sample_B", "Sample_C"]
    pa_matrix = result["presence_absence_matrix"]

    # blaTEM-1 should be present in all 3 samples (Frequency = 1.0)
    assert "blaTEM-1" in pa_matrix
    assert pa_matrix["blaTEM-1"]["total_present"] == 3
    assert pa_matrix["blaTEM-1"]["frequency"] == 1.0
    assert pa_matrix["blaTEM-1"]["samples"]["Sample_A"]["present"] is True
    assert pa_matrix["blaTEM-1"]["samples"]["Sample_B"]["present"] is True
    assert pa_matrix["blaTEM-1"]["samples"]["Sample_C"]["present"] is True

    # blaCTX-M-15 should be in Sample_A and Sample_B (Frequency = 0.6667)
    assert "blaCTX-M-15" in pa_matrix
    assert pa_matrix["blaCTX-M-15"]["total_present"] == 2
    assert pa_matrix["blaCTX-M-15"]["samples"]["Sample_A"]["present"] is True
    assert pa_matrix["blaCTX-M-15"]["samples"]["Sample_B"]["present"] is True
    assert pa_matrix["blaCTX-M-15"]["samples"]["Sample_C"]["present"] is False

    # mcr-1 should be unique to Sample_C (Frequency = 0.3333)
    assert "mcr-1" in pa_matrix
    assert pa_matrix["mcr-1"]["total_present"] == 1
    assert pa_matrix["mcr-1"]["samples"]["Sample_A"]["present"] is False
    assert pa_matrix["mcr-1"]["samples"]["Sample_B"]["present"] is False
    assert pa_matrix["mcr-1"]["samples"]["Sample_C"]["present"] is True


def test_core_vs_accessory_partitioning(comparator, mock_multi_sample_findings):
    """Test partitioning into core, accessory, and isolate-unique determinants."""
    result = comparator.compare_samples(mock_multi_sample_findings)

    core = result["core_determinants"]
    accessory = result["accessory_determinants"]
    unique = result["unique_determinants"]

    # Core determinants (present in 100% of samples)
    assert "blaTEM-1" in core
    assert "gyrA_mut" in core
    assert "blaCTX-M-15" not in core

    # Accessory determinants (present in < 100% of samples)
    assert "blaCTX-M-15" in accessory
    assert "tet(A)" in accessory
    assert "mcr-1" in accessory
    assert "parC_mut" in accessory

    # Unique determinants (present in exactly 1 sample)
    assert "mcr-1" in unique["Sample_C"]
    assert "parC_mut" in unique["Sample_B"]
    assert len(unique["Sample_A"]) == 0


# ============================================================================
# 2. Mutation Comparison Matrix Tests
# ============================================================================

def test_compare_samples_mutation_matrix(comparator, mock_multi_sample_findings):
    """Test sample x mutation comparison matrix with coordinates and 6-state screening."""
    result = comparator.compare_samples(mock_multi_sample_findings)
    mut_matrix = result["mutation_matrix"]

    # gyrA:S83L should be present in Sample_A and Sample_B, absent in Sample_C
    gyra_s83l_key = "gyrA:S83L"
    assert gyra_s83l_key in mut_matrix
    s83l_data = mut_matrix[gyra_s83l_key]
    assert s83l_data["target"] == "gyrA"
    assert s83l_data["protein_position"] == 83
    assert s83l_data["amino_acid_ref"] == "S"
    assert s83l_data["amino_acid_alt"] == "L"
    assert s83l_data["total_present"] == 2
    assert s83l_data["samples"]["Sample_A"]["present"] is True
    assert s83l_data["samples"]["Sample_A"]["screening_state"] == MutationState.KNOWN_AMR_ASSOCIATED.value
    assert s83l_data["samples"]["Sample_B"]["present"] is True
    assert s83l_data["samples"]["Sample_C"]["present"] is False

    # gyrA:D87N should be present ONLY in Sample_C
    gyra_d87n_key = "gyrA:D87N"
    assert gyra_d87n_key in mut_matrix
    assert mut_matrix[gyra_d87n_key]["total_present"] == 1
    assert mut_matrix[gyra_d87n_key]["samples"]["Sample_C"]["present"] is True
    assert mut_matrix[gyra_d87n_key]["samples"]["Sample_A"]["present"] is False

    # parC:S80I should be present ONLY in Sample_B
    parc_s80i_key = "parC:S80I"
    assert parc_s80i_key in mut_matrix
    assert mut_matrix[parc_s80i_key]["total_present"] == 1
    assert mut_matrix[parc_s80i_key]["samples"]["Sample_B"]["present"] is True


# ============================================================================
# 3. Jaccard Similarity Scoring Tests
# ============================================================================

def test_jaccard_similarity_calculation(comparator):
    """Test Jaccard index computation across various set intersections."""
    # Identical sets -> J = 1.0
    set_a = {"blaTEM-1", "tet(A)", "mcr-1"}
    set_b = {"blaTEM-1", "tet(A)", "mcr-1"}
    assert comparator.calculate_jaccard_similarity(set_a, set_b) == 1.0

    # Disjoint sets -> J = 0.0
    set_c = {"vanA", "erm(B)"}
    assert comparator.calculate_jaccard_similarity(set_a, set_c) == 0.0

    # Partial overlap: A = {1, 2, 3}, B = {1, 2, 4} -> Intersect=2, Union=4 -> J = 0.5
    set_d = {"blaTEM-1", "tet(A)", "qnrS1"}
    assert comparator.calculate_jaccard_similarity(set_a, set_d) == 0.5

    # Both empty -> J = 1.0
    assert comparator.calculate_jaccard_similarity(set(), set()) == 1.0


def test_pairwise_similarity_matrix(comparator, mock_multi_sample_findings):
    """Test generation of pairwise similarity matrix across samples."""
    result = comparator.compare_samples(mock_multi_sample_findings)
    sim = result["pairwise_similarity"]

    # Diagonal must always be 1.0
    assert sim["Sample_A"]["Sample_A"] == 1.0
    assert sim["Sample_B"]["Sample_B"] == 1.0
    assert sim["Sample_C"]["Sample_C"] == 1.0

    # Matrix must be symmetric: sim[A][B] == sim[B][A]
    assert sim["Sample_A"]["Sample_B"] == sim["Sample_B"]["Sample_A"]
    assert sim["Sample_A"]["Sample_C"] == sim["Sample_C"]["Sample_A"]
    assert sim["Sample_B"]["Sample_C"] == sim["Sample_C"]["Sample_B"]

    # Sample A has 3 determinants: {blaTEM-1, blaCTX-M-15, gyrA_mut}
    # Sample B has 5 determinants: {blaTEM-1, blaCTX-M-15, tet(A), gyrA_mut, parC_mut}
    # Intersection: 3, Union: 5 -> J = 3/5 = 0.6
    assert sim["Sample_A"]["Sample_B"] == 0.6


# ============================================================================
# 4. Drug Class Burden Profiling Tests
# ============================================================================

def test_drug_class_burden_profiling(comparator, mock_multi_sample_findings):
    """Test counting of antimicrobial resistance determinants per drug class per sample."""
    result = comparator.compare_samples(mock_multi_sample_findings)
    burden = result["drug_class_burden"]

    # Sample A has beta-lactams, penicillins, cephalosporins, fluoroquinolones
    assert burden["Sample_A"]["beta-lactams"] == 2  # from blaTEM-1 and blaCTX-M-15
    assert burden["Sample_A"]["fluoroquinolones"] == 1

    # Sample B also has tetracyclines
    assert burden["Sample_B"]["tetracyclines"] == 1
    assert burden["Sample_B"]["fluoroquinolones"] == 2  # gyrA and parC

    # Sample C has polymyxins / colistin
    assert burden["Sample_C"]["polymyxins"] == 1
    assert burden["Sample_C"]["colistin"] == 1


# ============================================================================
# 5. TSV Matrix Export & Empty Edge Cases
# ============================================================================

def test_generate_tsv_presence_absence_matrix(comparator, mock_multi_sample_findings):
    """Test standard TSV export format generation."""
    comparison_res = comparator.compare_samples(mock_multi_sample_findings)
    tsv_output = comparator.generate_tsv_presence_absence_matrix(comparison_res)

    lines = tsv_output.strip().split("\n")
    header = lines[0].split("\t")

    assert header[:3] == ["Determinant", "Drug_Classes", "Mechanisms"]
    assert header[3:6] == ["Sample_A", "Sample_B", "Sample_C"]
    assert header[6:] == ["Total_Present", "Frequency"]

    # Verify line content
    tsv_content = tsv_output.split("\n")
    tem1_line = next(line for line in tsv_content if line.startswith("blaTEM-1"))
    cols = tem1_line.split("\t")
    assert cols[3:6] == ["1", "1", "1"]  # Present in all 3
    assert cols[6] == "3"
    assert cols[7] == "1.0"


def test_compare_samples_empty_input(comparator):
    """Test graceful handling of empty sample dictionaries."""
    result = comparator.compare_samples({})

    assert result["sample_ids"] == []
    assert result["presence_absence_matrix"] == {}
    assert result["mutation_matrix"] == {}
    assert result["pairwise_similarity"] == {}
    assert result["core_determinants"] == []
    assert result["accessory_determinants"] == []
    assert result["unique_determinants"] == {}
    assert result["drug_class_burden"] == {}
    assert len(result["disclaimers"]) > 0


def test_pydantic_schema_validation(mock_multi_sample_findings):
    """Verify that AMRMultiSampleComparator output validates against AMRComparisonResponse schema."""
    result = amr_comparator.compare_samples(mock_multi_sample_findings)
    validated = AMRComparisonResponse(**result)

    assert validated.comparison_id == result["comparison_id"]
    assert len(validated.sample_ids) == 3
    assert "blaTEM-1" in validated.core_determinants
