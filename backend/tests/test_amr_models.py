"""
Unit tests for AMR Pydantic data models, enums, evidence contracts, and API schemas.
Ensures strict validation, correct defaults, and schema compliance.
"""

from datetime import datetime, timezone
import pytest
from pydantic import ValidationError

from app.models_amr import (
    SourceEvidenceStatus,
    CrossResourceRelationship,
    ConcordanceState,
    MutationState,
    StructureType,
    ResourceRole,
    ResourceState,
    AMRProvenance,
    AMRInput,
    AMRDetection,
    AMRResistance,
    AMRMutation,
    AMRGenomicContext,
    AMRStructural,
    RawSourceObservation,
    NormalizedSourceEvidence,
    ReconciledFinding,
    AnalysisManifest,
    AMRAnalysisRequest,
    AMRAnalysisResponse,
    ResourceCapabilitySchema,
    AMRStatusResponse,
    _utcnow,
)


def test_amr_enums():
    """Verify all formal taxonomy enums contain exact required members."""
    # Source Evidence Status
    assert SourceEvidenceStatus.REPORTED == "REPORTED"
    assert SourceEvidenceStatus.NOT_REPORTED == "NOT_REPORTED"
    assert SourceEvidenceStatus.NEGATIVE == "NEGATIVE"
    assert SourceEvidenceStatus.NOT_ASSESSED == "NOT_ASSESSED"
    assert SourceEvidenceStatus.UNSUPPORTED == "UNSUPPORTED"
    assert SourceEvidenceStatus.UNAVAILABLE == "UNAVAILABLE"

    # Cross-Resource Relationship
    assert CrossResourceRelationship.SAME_DETERMINANT == "SAME_DETERMINANT"
    assert CrossResourceRelationship.SAME_GENE_FAMILY == "SAME_GENE_FAMILY"
    assert CrossResourceRelationship.SAME_ALLELE == "SAME_ALLELE"
    assert CrossResourceRelationship.SAME_MUTATION == "SAME_MUTATION"
    assert CrossResourceRelationship.RELATED_FINDING == "RELATED_FINDING"
    assert CrossResourceRelationship.DISTINCT_FINDING == "DISTINCT_FINDING"
    assert CrossResourceRelationship.CONFLICTING_FINDING == "CONFLICTING_FINDING"
    assert CrossResourceRelationship.UNRESOLVED_RELATIONSHIP == "UNRESOLVED_RELATIONSHIP"

    # Concordance States
    assert ConcordanceState.HIGH_CONCORDANCE == "HIGH_CONCORDANCE"
    assert ConcordanceState.MODERATE_CONCORDANCE == "MODERATE_CONCORDANCE"
    assert ConcordanceState.LOW_CONCORDANCE == "LOW_CONCORDANCE"
    assert ConcordanceState.CONFLICTING_EVIDENCE == "CONFLICTING_EVIDENCE"

    # 6-state Mutation Taxonomy
    assert MutationState.KNOWN_AMR_ASSOCIATED == "KNOWN_AMR_ASSOCIATED"
    assert MutationState.DETECTED_UNASSOCIATED == "DETECTED_UNASSOCIATED"
    assert MutationState.SCREENED_NOT_DETECTED == "SCREENED_NOT_DETECTED"
    assert MutationState.NOT_SCREENED == "NOT_SCREENED"
    assert MutationState.UNSUPPORTED == "UNSUPPORTED"
    assert MutationState.AMBIGUOUS == "AMBIGUOUS"

    # Structural Hierarchy Types
    assert StructureType.EXPERIMENTAL_STRUCTURE == "EXPERIMENTAL_STRUCTURE"
    assert StructureType.TRUSTED_COMPUTED_MODEL == "TRUSTED_COMPUTED_MODEL"
    assert StructureType.TRUSTED_HOMOLOGY_MODEL == "TRUSTED_HOMOLOGY_MODEL"
    assert StructureType.ON_DEMAND_MODEL == "ON_DEMAND_MODEL"
    assert StructureType.NO_SUITABLE_STRUCTURE == "NO_SUITABLE_STRUCTURE"


def test_amr_provenance_validation():
    """Verify AMRProvenance validation and timezone handling."""
    prov = AMRProvenance(
        source_resource="card_rgi",
        engine="rgi",
        engine_version="6.0.3",
        database="card",
        database_version="3.2.8",
        release_date="2024-02-01",
        execution_mode="local_cli",
        command_or_endpoint="rgi main --input_sequence test.fasta",
    )
    assert prov.source_resource == "card_rgi"
    assert prov.engine == "rgi"
    assert prov.engine_version == "6.0.3"
    assert prov.timestamp.tzinfo == timezone.utc

    # Missing required fields raise ValidationError
    with pytest.raises(ValidationError):
        AMRProvenance(source_resource="card_rgi")  # missing engine


def test_amr_input_contract():
    """Verify AMRInput model attributes."""
    inp = AMRInput(
        sequence_id="seq_12345",
        sequence_hash="e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
        input_type="nucleotide_fasta",
        contig="contig_1",
    )
    assert inp.sequence_id == "seq_12345"
    assert inp.contig == "contig_1"
    assert inp.input_type == "nucleotide_fasta"


def test_raw_to_reconciled_hierarchy():
    """Verify instantiation and linkage of complete 5-layer hierarchy."""
    prov = AMRProvenance(
        source_resource="amrfinderplus",
        engine="amrfinder",
        engine_version="3.12.8",
        database="ncbi_amr",
    )

    # Layer 1: Raw Observation
    raw_obs = RawSourceObservation(
        observation_id="obs_001",
        resource="amrfinderplus",
        raw_data={"gene": "blaCTX-M-15", "identity": 100.0, "coverage": 100.0},
        raw_payload="blaCTX-M-15\tBETA-LACTAM\t100.0\t100.0\n",
        provenance=prov,
        status=SourceEvidenceStatus.REPORTED,
    )
    assert raw_obs.observation_id == "obs_001"
    assert raw_obs.status == SourceEvidenceStatus.REPORTED

    # Layer 2: Normalized Evidence
    inp = AMRInput(
        sequence_id="seq_001",
        sequence_hash="abcdef0123456789",
        input_type="nucleotide_fasta",
    )
    detection = AMRDetection(
        determinant_type="GENE",
        gene="blaCTX-M-15",
        family="blaCTX-M",
        allele="blaCTX-M-15",
        identity=100.0,
        coverage=100.0,
    )
    resistance = AMRResistance(
        mechanism="ANTIBIOTIC_INACTIVATION",
        antimicrobial_class=["BETA_LACTAMS", "CEPHALOSPORINS"],
        antimicrobial_compound=["ceftriaxone", "cefotaxime"],
    )
    norm_ev = NormalizedSourceEvidence(
        evidence_id="ev_001",
        raw_observation_id=raw_obs.observation_id,
        input=inp,
        detection=detection,
        resistance=resistance,
        provenance=prov,
        status=SourceEvidenceStatus.REPORTED,
    )
    assert norm_ev.evidence_id == "ev_001"
    assert norm_ev.raw_observation_id == "obs_001"

    # Layer 3: Reconciled Finding
    reconciled = ReconciledFinding(
        finding_id="find_001",
        primary_determinant="blaCTX-M-15",
        concordance=ConcordanceState.HIGH_CONCORDANCE,
        normalized_evidence_ids=[norm_ev.evidence_id],
        relationships={"amrfinderplus": CrossResourceRelationship.SAME_ALLELE},
        reconciled_resistance=resistance,
    )
    assert reconciled.finding_id == "find_001"
    assert reconciled.concordance == ConcordanceState.HIGH_CONCORDANCE
    assert "ev_001" in reconciled.normalized_evidence_ids


def test_analysis_manifest():
    """Verify AnalysisManifest lifecycle schema."""
    manifest = AnalysisManifest(
        analysis_id="run_999",
        input_id="seq_999",
        input_hash="hash999",
        selected_resources=["amrfinderplus", "card_rgi"],
        applicable_resources=["amrfinderplus", "card_rgi"],
        completed_resources=["amrfinderplus"],
        unavailable_resources=[],
        failed_resources=["card_rgi"],
        resource_versions={"amrfinderplus": "3.12.8"},
        engine_versions={"amrfinderplus": "3.12.8"},
        parameters={"evalue": 1e-10},
        timestamp_start=_utcnow(),
        final_status=ResourceState.PARTIAL,
    )
    assert manifest.analysis_id == "run_999"
    assert manifest.final_status == ResourceState.PARTIAL
    assert manifest.failed_resources == ["card_rgi"]
