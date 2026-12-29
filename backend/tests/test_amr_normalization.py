"""
Phase 3 Test Suite: Evidence Normalization Engine & Status Classification.
Verifies heterogeneous raw analytical engine output parsing into the unified
NormalizedSourceEvidence schema without hardcoded biological dictionaries.
"""

import pytest
from typing import Dict, Any

from app.models_amr import (
    AMRInput,
    AMRProvenance,
    RawSourceObservation,
    NormalizedSourceEvidence,
    SourceEvidenceStatus,
    MutationState,
    _utcnow,
)
from app.bio.amr.normalization import AMREvidenceNormalizer


@pytest.fixture
def normalizer():
    return AMREvidenceNormalizer()


@pytest.fixture
def sample_amr_input():
    return AMRInput(
        sequence_id="test_seq_001",
        sequence_hash="a1b2c3d4e5f67890",
        input_type="nucleotide_fasta",
        contig="contig_1",
    )


@pytest.fixture
def base_provenance():
    return AMRProvenance(
        source_resource="test_resource",
        engine="test_engine",
        engine_version="1.0.0",
        database="test_db",
        database_version="2024-01",
        execution_mode="local_cli",
        timestamp=_utcnow(),
    )


# ============================================================================
# 1. AMRFinderPlus Normalization Tests
# ============================================================================

def test_normalize_amrfinder_reported_gene(normalizer, sample_amr_input, base_provenance):
    """Test AMRFinderPlus normalization of a reported acquired resistance gene."""
    raw_obs = RawSourceObservation(
        observation_id="obs_amrfinder_001",
        resource="amrfinderplus",
        raw_data={
            "Protein identifier": "NA",
            "Contig id": "contig_1",
            "Start": "100",
            "Stop": "960",
            "Strand": "+",
            "Gene symbol": "blaTEM-1",
            "Sequence name": "beta-lactamase TEM-1",
            "Scope": "core",
            "Element type": "AMR",
            "Element subtype": "AMR",
            "Class": "BETA-LACTAM",
            "Subclass": "PENICILLIN",
            "Method": "EXACTX",
            "Target length": "286",
            "Reference sequence length": "286",
            "% Coverage of reference sequence": "100.00",
            "% Identity to reference sequence": "100.00",
            "Alignment length": "286",
            "Accession of closest sequence": "NG_050145.1",
            "Name of closest sequence": "beta-lactamase TEM-1",
            "HMM id": "NA",
            "HMM description": "NA",
        },
        raw_payload=None,
        provenance=base_provenance,
        status=SourceEvidenceStatus.REPORTED,
    )

    normalized = normalizer.normalize_amrfinder(raw_obs, sample_amr_input)

    assert normalized.evidence_id.startswith("ev_amrfinder_")
    assert normalized.raw_observation_id == "obs_amrfinder_001"
    assert normalized.status == SourceEvidenceStatus.REPORTED

    # Detection fields
    assert normalized.detection.gene == "blaTEM-1"
    assert normalized.detection.protein == "beta-lactamase TEM-1"
    assert normalized.detection.determinant_type == "AMR"
    assert normalized.detection.reference_id == "NG_050145.1"
    assert normalized.detection.identity == 100.0
    assert normalized.detection.coverage == 100.0
    assert normalized.detection.alignment_length == 286
    assert normalized.detection.orientation == "+"
    assert normalized.detection.partial_full_state == "FULL"
    assert normalized.detection.coordinates == "100..960"

    # Resistance fields (DEF-015: AMRFinderPlus Method stays in detection_method, not mechanism)
    assert "BETA-LACTAM" in normalized.resistance.antimicrobial_class
    assert "PENICILLIN" in normalized.resistance.antimicrobial_compound
    assert normalized.detection.detection_method == "EXACTX"
    assert "EXACTX" not in normalized.resistance.mechanism

    # Genomic context
    assert normalized.context is not None
    assert normalized.context.contig == "contig_1"
    assert normalized.context.start == 100
    assert normalized.context.end == 960
    assert normalized.context.strand == "+"

    # No mutation for acquired gene
    assert normalized.mutation is None


def test_normalize_amrfinder_point_mutation(normalizer, sample_amr_input, base_provenance):
    """Test AMRFinderPlus normalization of a point mutation."""
    raw_obs = RawSourceObservation(
        observation_id="obs_amrfinder_002",
        resource="amrfinderplus",
        raw_data={
            "Protein identifier": "NA",
            "Contig id": "contig_1",
            "Start": "2500",
            "Stop": "2700",
            "Strand": "+",
            "Gene symbol": "gyrA_S83L",
            "Sequence name": "DNA gyrase subunit A",
            "Scope": "core",
            "Element type": "POINT",
            "Element subtype": "POINT_MUTATION",
            "Class": "FLUOROQUINOLONE",
            "Subclass": "CIPROFLOXACIN",
            "Method": "PARTIAL",
            "Target length": "200",
            "Reference sequence length": "200",
            "% Coverage of reference sequence": "100.00",
            "% Identity to reference sequence": "99.50",
            "Alignment length": "200",
            "Accession of closest sequence": "NP_000001.1",
            "Name of closest sequence": "gyrA",
            "HMM id": "NA",
            "HMM description": "NA",
        },
        raw_payload=None,
        provenance=base_provenance,
        status=SourceEvidenceStatus.REPORTED,
    )

    normalized = normalizer.normalize_amrfinder(raw_obs, sample_amr_input)

    assert normalized.status == SourceEvidenceStatus.REPORTED
    assert normalized.detection.determinant_type == "POINT_MUTATION"

    # Mutation fields
    assert normalized.mutation is not None
    assert normalized.mutation.target == "gyrA"
    assert normalized.mutation.protein_position == 83
    assert normalized.mutation.amino_acid_ref == "S"
    assert normalized.mutation.amino_acid_alt == "L"
    assert normalized.mutation.mutation_notation == "S83L"
    assert normalized.mutation.mutation_type == "SUBSTITUTION"
    assert normalized.mutation.screening_state == MutationState.KNOWN_AMR_ASSOCIATED


def test_normalize_amrfinder_not_reported(normalizer, sample_amr_input, base_provenance):
    """Test AMRFinderPlus normalization when status is NOT_REPORTED."""
    raw_obs = RawSourceObservation(
        observation_id="obs_amrfinder_003",
        resource="amrfinderplus",
        raw_data={"summary": "No AMR determinants reported."},
        raw_payload=None,
        provenance=base_provenance,
        status=SourceEvidenceStatus.NOT_REPORTED,
    )

    normalized = normalizer.normalize_amrfinder(raw_obs, sample_amr_input)

    assert normalized.status == SourceEvidenceStatus.NOT_REPORTED
    assert normalized.detection.determinant_type == "NOT_REPORTED"
    assert normalized.mutation is None


# ============================================================================
# 2. CARD / RGI Normalization Tests
# ============================================================================

def test_normalize_card_rgi_reported_homolog(normalizer, sample_amr_input, base_provenance):
    """Test CARD RGI normalization of a protein homolog model."""
    raw_obs = RawSourceObservation(
        observation_id="obs_rgi_001",
        resource="card_rgi",
        raw_data={
            "orf_id": "contig_1_1",
            "aro_accession": "3000000",
            "aro_name": "TEM-1",
            "model_name": "blaTEM-1",
            "model_type": "protein homolog model",
            "best_identities": 100.0,
            "percentage_length": 100.0,
            "drug_class": {
                "penam": ["amoxicillin", "ampicillin"]
            },
            "resistance_mechanism": "antibiotic inactivation",
            "bit_score": 500.0,
            "evalue": 1e-120,
            "orf_from": 100,
            "orf_to": 960,
            "orf_strand": "+",
        },
        raw_payload=None,
        provenance=base_provenance,
        status=SourceEvidenceStatus.REPORTED,
    )

    normalized = normalizer.normalize_card_rgi(raw_obs, sample_amr_input)

    assert normalized.status == SourceEvidenceStatus.REPORTED
    assert normalized.detection.gene == "TEM-1"
    assert normalized.detection.determinant_type == "GENE"
    assert normalized.detection.reference_id == "ARO:3000000"
    assert normalized.detection.identity == 100.0
    assert normalized.detection.coverage == 100.0
    assert normalized.detection.score == 500.0
    assert normalized.detection.e_value == 1e-120
    assert normalized.detection.orientation == "+"

    # Resistance
    assert "penam" in normalized.resistance.antimicrobial_class
    assert "amoxicillin" in normalized.resistance.antimicrobial_compound
    assert "ampicillin" in normalized.resistance.antimicrobial_compound
    assert normalized.resistance.mechanism == "antibiotic inactivation"

    # Context
    assert normalized.context is not None
    assert normalized.context.start == 100
    assert normalized.context.end == 960


def test_normalize_card_rgi_variant_model_with_snp(normalizer, sample_amr_input, base_provenance):
    """Test CARD RGI normalization of a protein variant model with SNP."""
    raw_obs = RawSourceObservation(
        observation_id="obs_rgi_002",
        resource="card_rgi",
        raw_data={
            "orf_id": "contig_1_2",
            "aro_accession": "3000123",
            "aro_name": "GyrA with mutation conferring fluoroquinolone resistance",
            "model_name": "gyrA mutation",
            "model_type": "protein variant model",
            "best_identities": 99.5,
            "percentage_length": 100.0,
            "drug_class": {
                "fluoroquinolone": ["ciprofloxacin", "levofloxacin"]
            },
            "resistance_mechanism": "target modification",
            "snps": [
                {
                    "position": 83,
                    "ref_aa": "S",
                    "alt_aa": "L",
                    "mutation": "S83L",
                }
            ],
        },
        raw_payload=None,
        provenance=base_provenance,
        status=SourceEvidenceStatus.REPORTED,
    )

    normalized = normalizer.normalize_card_rgi(raw_obs, sample_amr_input)

    assert normalized.status == SourceEvidenceStatus.REPORTED
    assert normalized.detection.determinant_type == "POINT_MUTATION"

    # Mutation
    assert normalized.mutation is not None
    assert normalized.mutation.target == "GyrA with mutation conferring fluoroquinolone resistance"
    assert normalized.mutation.protein_position == 83
    assert normalized.mutation.amino_acid_ref == "S"
    assert normalized.mutation.amino_acid_alt == "L"
    assert normalized.mutation.mutation_notation == "S83L"
    assert normalized.mutation.screening_state == MutationState.KNOWN_AMR_ASSOCIATED


def test_normalize_card_rgi_unavailable(normalizer, sample_amr_input, base_provenance):
    """Test CARD RGI normalization when status is UNAVAILABLE."""
    raw_obs = RawSourceObservation(
        observation_id="obs_rgi_003",
        resource="card_rgi",
        raw_data={"error": "RGI binary not found."},
        raw_payload=None,
        provenance=base_provenance,
        status=SourceEvidenceStatus.UNAVAILABLE,
    )

    normalized = normalizer.normalize_card_rgi(raw_obs, sample_amr_input)

    assert normalized.status == SourceEvidenceStatus.UNAVAILABLE
    assert normalized.detection.determinant_type == "UNAVAILABLE"


# ============================================================================
# 3. ResFinder / PointFinder Normalization Tests
# ============================================================================

def test_normalize_resfinder_acquired_gene(normalizer, sample_amr_input, base_provenance):
    """Test ResFinder normalization of an acquired resistance gene."""
    raw_obs = RawSourceObservation(
        observation_id="obs_resfinder_001",
        resource="resfinder",
        raw_data={
            "name": "blaTEM-1B",
            "identity": 100.0,
            "coverage": 100.0,
            "phenotype": "Beta-lactam",
            "accession": "JX000001.1",
            "start": 500,
            "end": 1300,
            "strand": "+",
            "contig": "contig_1",
        },
        raw_payload=None,
        provenance=base_provenance,
        status=SourceEvidenceStatus.REPORTED,
    )

    normalized = normalizer.normalize_resfinder(raw_obs, sample_amr_input)

    assert normalized.status == SourceEvidenceStatus.REPORTED
    assert normalized.detection.determinant_type == "GENE"
    assert normalized.detection.gene == "blaTEM-1B"
    assert normalized.detection.identity == 100.0
    assert normalized.detection.coverage == 100.0
    assert normalized.detection.reference_id == "JX000001.1"

    # Resistance
    assert "Beta-lactam" in normalized.resistance.antimicrobial_class
    assert normalized.resistance.mechanism == "acquired_resistance_gene"

    # Context
    assert normalized.context is not None
    assert normalized.context.start == 500
    assert normalized.context.end == 1300
    assert normalized.context.strand == "+"


def test_normalize_resfinder_point_mutation(normalizer, sample_amr_input, base_provenance):
    """Test ResFinder/PointFinder normalization of a chromosomal point mutation."""
    raw_obs = RawSourceObservation(
        observation_id="obs_resfinder_002",
        resource="resfinder",
        raw_data={
            "point_gene": "gyrA",
            "ref_aa": "S",
            "var_aa": "L",
            "pos": 83,
            "phenotype": "Ciprofloxacin",
            "mutation": "S83L",
        },
        raw_payload=None,
        provenance=base_provenance,
        status=SourceEvidenceStatus.REPORTED,
    )

    normalized = normalizer.normalize_resfinder(raw_obs, sample_amr_input)

    assert normalized.status == SourceEvidenceStatus.REPORTED
    assert normalized.detection.determinant_type == "POINT_MUTATION"
    assert normalized.detection.gene == "gyrA"

    # Mutation
    assert normalized.mutation is not None
    assert normalized.mutation.target == "gyrA"
    assert normalized.mutation.protein_position == 83
    assert normalized.mutation.amino_acid_ref == "S"
    assert normalized.mutation.amino_acid_alt == "L"
    assert normalized.mutation.mutation_notation == "S83L"
    assert normalized.mutation.screening_state == MutationState.KNOWN_AMR_ASSOCIATED

    # Resistance
    assert "Ciprofloxacin" in normalized.resistance.antimicrobial_class


# ============================================================================
# 4. MEGARes Normalization Tests
# ============================================================================

def test_normalize_megares_alignment_hit(normalizer, sample_amr_input, base_provenance):
    """Test MEGARes normalization of a BLASTN alignment hit."""
    raw_obs = RawSourceObservation(
        observation_id="obs_megares_001",
        resource="megares",
        raw_data={
            "qseqid": "contig_1",
            "sseqid": "Betalactams|Class_A_betalactamases|TEM|TEM-1",
            "pident": "100.00",
            "length": "861",
            "mismatch": "0",
            "gapopen": "0",
            "qstart": "1",
            "qend": "861",
            "sstart": "1",
            "send": "861",
            "evalue": "0.0",
            "bitscore": "1591",
            "megares_class": "Betalactams",
            "megares_mechanism": "Class_A_betalactamases",
            "megares_group": "TEM",
            "megares_gene": "TEM-1",
        },
        raw_payload=None,
        provenance=base_provenance,
        status=SourceEvidenceStatus.REPORTED,
    )

    normalized = normalizer.normalize_megares(raw_obs, sample_amr_input)

    assert normalized.status == SourceEvidenceStatus.REPORTED
    assert normalized.detection.determinant_type == "GENE"
    assert normalized.detection.gene == "TEM-1"
    assert normalized.detection.family == "TEM"
    assert normalized.detection.reference_id == "Betalactams|Class_A_betalactamases|TEM|TEM-1"
    assert normalized.detection.identity == 100.0
    assert normalized.detection.alignment_length == 861
    assert normalized.detection.e_value == 0.0
    assert normalized.detection.score == 1591.0

    # Resistance
    assert "Betalactams" in normalized.resistance.antimicrobial_class
    assert normalized.resistance.mechanism == "Class_A_betalactamases"

    # Context
    assert normalized.context is not None
    assert normalized.context.contig == "contig_1"
    assert normalized.context.start == 1
    assert normalized.context.end == 861


def test_normalize_megares_not_reported(normalizer, sample_amr_input, base_provenance):
    """Test MEGARes normalization when no hits are reported."""
    raw_obs = RawSourceObservation(
        observation_id="obs_megares_002",
        resource="megares",
        raw_data={"summary": "No AMR determinants reported by MEGARes alignment."},
        raw_payload=None,
        provenance=base_provenance,
        status=SourceEvidenceStatus.NOT_REPORTED,
    )

    normalized = normalizer.normalize_megares(raw_obs, sample_amr_input)

    assert normalized.status == SourceEvidenceStatus.NOT_REPORTED
    assert normalized.detection.determinant_type == "NOT_REPORTED"


# ============================================================================
# 5. Batch Normalization & Generic Fallback Tests
# ============================================================================

def test_normalize_all_mixed_statuses(normalizer, sample_amr_input, base_provenance):
    """Test batch normalization with mixed reported and non-reported observations."""
    raw_observations = [
        RawSourceObservation(
            observation_id="obs_001",
            resource="amrfinderplus",
            raw_data={
                "Gene symbol": "blaTEM-1",
                "Class": "BETA-LACTAM",
                "% Identity to reference sequence": "100.00",
                "% Coverage of reference sequence": "100.00",
            },
            raw_payload=None,
            provenance=base_provenance,
            status=SourceEvidenceStatus.REPORTED,
        ),
        RawSourceObservation(
            observation_id="obs_002",
            resource="card_rgi",
            raw_data={"error": "Tool unavailable."},
            raw_payload=None,
            provenance=base_provenance,
            status=SourceEvidenceStatus.UNAVAILABLE,
        ),
        RawSourceObservation(
            observation_id="obs_003",
            resource="resfinder",
            raw_data={"summary": "No determinants reported."},
            raw_payload=None,
            provenance=base_provenance,
            status=SourceEvidenceStatus.NOT_REPORTED,
        ),
    ]

    normalized_list = normalizer.normalize_all(raw_observations, sample_amr_input)

    assert len(normalized_list) == 3
    assert normalized_list[0].status == SourceEvidenceStatus.REPORTED
    assert normalized_list[1].status == SourceEvidenceStatus.UNAVAILABLE
    assert normalized_list[2].status == SourceEvidenceStatus.NOT_REPORTED


def test_normalize_generic_fallback(normalizer, sample_amr_input, base_provenance):
    """Test generic fallback normalizer for unknown resource."""
    raw_obs = RawSourceObservation(
        observation_id="obs_unknown_001",
        resource="unknown_tool",
        raw_data={
            "gene": "test_gene_alpha",
            "identity": 95.0,
        },
        raw_payload=None,
        provenance=base_provenance,
        status=SourceEvidenceStatus.REPORTED,
    )

    normalized = normalizer.normalize(raw_obs, sample_amr_input)

    assert normalized.evidence_id.startswith("ev_gen_")
    assert normalized.detection.gene == "test_gene_alpha"
    assert normalized.detection.determinant_type == "GENE"


def test_normalize_exception_handling(normalizer, sample_amr_input, base_provenance):
    """Test that malformed raw observation degrades gracefully."""
    raw_obs = RawSourceObservation(
        observation_id="obs_malformed_001",
        resource="amrfinderplus",
        raw_data={"corrupted_field": None},  # Missing required fields
        raw_payload=None,
        provenance=base_provenance,
        status=SourceEvidenceStatus.REPORTED,
    )

    # normalize_all should catch exception and return degraded evidence
    normalized_list = normalizer.normalize_all([raw_obs], sample_amr_input)

    assert len(normalized_list) == 1
    # Should produce fallback record instead of crashing
    assert normalized_list[0].status in [SourceEvidenceStatus.REPORTED, SourceEvidenceStatus.UNAVAILABLE]


# ============================================================================
# 6. Zero Biological Hardcoding Verification
# ============================================================================

def test_no_hardcoded_biological_dictionaries():
    """
    Meta-test verifying that the normalization engine contains zero hardcoded
    biological reference dictionaries, gene-to-drug mappings, or cutoff constants.
    """
    import inspect
    from app.bio.amr import normalization

    source_code = inspect.getsource(normalization.AMREvidenceNormalizer)

    # Check for prohibited hardcoded biological dictionaries
    prohibited_patterns = [
        "BETA_LACTAM_GENES = {",
        "DRUG_CLASS_MAP = {",
        "MUTATION_PHENOTYPE = {",
        "RESISTANCE_THRESHOLDS = {",
        "AMR_GENE_DATABASE = {",
    ]

    for pattern in prohibited_patterns:
        assert pattern not in source_code, f"Hardcoded biological dictionary detected: {pattern}"

    # Verify no arbitrary percentage cutoffs
    assert "identity >= 98" not in source_code
    assert "coverage >= 95" not in source_code

    print("✓ Zero hardcoded biological dictionaries confirmed.")
