"""
Phase 4 Test Suite: Cross-Resource Reconciliation & Deterministic Concordance.
Tests multi-factor deterministic concordance, cross-resource relationship mapping,
spatial clustering, and conflict detection without arbitrary percentage cutoffs.
"""

import pytest
from typing import List

from app.models_amr import (
    AMRInput,
    AMRProvenance,
    AMRDetection,
    AMRResistance,
    AMRMutation,
    AMRGenomicContext,
    NormalizedSourceEvidence,
    SourceEvidenceStatus,
    ConcordanceState,
    RelationType,
    MutationState,
    _utcnow,
)
from app.bio.amr.reconciliation import AMRReconciliationEngine


@pytest.fixture
def reconciliation_engine():
    return AMRReconciliationEngine(clustering_window_bp=2500)


@pytest.fixture
def sample_input():
    return AMRInput(
        sequence_id="test_seq_001",
        sequence_hash="a1b2c3d4e5f67890",
        input_type="nucleotide_fasta",
        contig="contig_1",
    )


def create_mock_evidence(
    evidence_id: str,
    resource: str,
    gene: str,
    allele: str = "NOT_PROVIDED",
    family: str = "NOT_PROVIDED",
    antimicrobial_class: List[str] = None,
    antimicrobial_compound: List[str] = None,
    mechanism: str = "NOT_PROVIDED",
    mutation: AMRMutation = None,
    contig: str = "contig_1",
    start: int = 100,
    end: int = 960,
    status: SourceEvidenceStatus = SourceEvidenceStatus.REPORTED,
    partial_full_state: str = "FULL",
    identity: float = 100.0,
    coverage: float = 100.0,
) -> NormalizedSourceEvidence:
    return NormalizedSourceEvidence(
        evidence_id=evidence_id,
        raw_observation_id=f"raw_{evidence_id}",
        input=AMRInput(
            sequence_id="test_seq_001",
            sequence_hash="a1b2c3d4e5f67890",
            input_type="nucleotide_fasta",
        ),
        detection=AMRDetection(
            determinant_type="GENE" if not mutation else "POINT_MUTATION",
            gene=gene,
            allele=allele,
            family=family,
            identity=identity,
            coverage=coverage,
            partial_full_state=partial_full_state,
        ),
        resistance=AMRResistance(
            mechanism=mechanism,
            antimicrobial_class=antimicrobial_class or [],
            antimicrobial_compound=antimicrobial_compound or [],
        ),
        mutation=mutation,
        context=AMRGenomicContext(
            contig=contig,
            start=start,
            end=end,
            strand="+",
        ) if contig else None,
        provenance=AMRProvenance(
            source_resource=resource,
            engine=resource,
            engine_version="1.0.0",
            database=resource,
            database_version="2024-01",
            execution_mode="local_cli",
            timestamp=_utcnow(),
        ),
        status=status,
    )


# ============================================================================
# 1. Multi-Resource Concordance & Relationship Tests
# ============================================================================

def test_reconciliation_multi_resource_exact_allele_high_concordance(reconciliation_engine):
    """
    Test when 3 independent resources (AMRFinder, CARD, ResFinder) all detect
    the exact same determinant/allele at the same locus.
    Expected: HIGH_CONCORDANCE with SAME_ALLELE / SAME_DETERMINANT relationships.
    """
    ev_amrfinder = create_mock_evidence(
        evidence_id="ev_01",
        resource="amrfinderplus",
        gene="blaTEM-1",
        allele="blaTEM-1",
        family="TEM",
        antimicrobial_class=["BETA-LACTAM"],
        antimicrobial_compound=["PENICILLIN"],
        start=100,
        end=960,
    )
    ev_card = create_mock_evidence(
        evidence_id="ev_02",
        resource="card_rgi",
        gene="blaTEM-1",
        allele="blaTEM-1",
        family="TEM",
        antimicrobial_class=["penam"],
        antimicrobial_compound=["ampicillin"],
        start=100,
        end=960,
    )
    ev_resfinder = create_mock_evidence(
        evidence_id="ev_03",
        resource="resfinder",
        gene="blaTEM-1",
        allele="blaTEM-1",
        family="TEM",
        antimicrobial_class=["Beta-lactam"],
        start=100,
        end=960,
    )

    findings = reconciliation_engine.reconcile([ev_amrfinder, ev_card, ev_resfinder])

    assert len(findings) == 1
    finding = findings[0]

    assert finding.primary_determinant == "blaTEM-1"
    assert finding.concordance == ConcordanceState.HIGH_CONCORDANCE.value
    assert len(finding.normalized_evidence_ids) == 3
    assert set(finding.normalized_evidence_ids) == {"ev_01", "ev_02", "ev_03"}

    # Check relationships
    assert finding.relationships["amrfinderplus"] in (RelationType.SAME_ALLELE.value, RelationType.SAME_DETERMINANT.value)
    assert finding.relationships["card_rgi"] in (RelationType.SAME_ALLELE.value, RelationType.SAME_DETERMINANT.value)
    assert finding.relationships["resfinder"] in (RelationType.SAME_ALLELE.value, RelationType.SAME_DETERMINANT.value)

    # Check consolidated resistance classes and compounds
    assert "BETA-LACTAM" in finding.reconciled_resistance.antimicrobial_class or "penam" in finding.reconciled_resistance.antimicrobial_class
    assert "ampicillin" in finding.reconciled_resistance.antimicrobial_compound


def test_reconciliation_gene_family_moderate_concordance(reconciliation_engine):
    """
    Test when tools agree on the gene family/group (e.g. TEM) but differ in specific allele resolution.
    Expected: MODERATE_CONCORDANCE with SAME_GENE_FAMILY relationship.
    """
    ev_amrfinder = create_mock_evidence(
        evidence_id="ev_01",
        resource="amrfinderplus",
        gene="blaTEM-1",
        allele="blaTEM-1",
        family="TEM",
        start=100,
        end=960,
    )
    ev_megares = create_mock_evidence(
        evidence_id="ev_02",
        resource="megares",
        gene="blaTEM-116",
        allele="blaTEM-116",
        family="TEM",
        start=100,
        end=960,
    )

    findings = reconciliation_engine.reconcile([ev_amrfinder, ev_megares])

    assert len(findings) == 1
    finding = findings[0]
    assert finding.concordance == ConcordanceState.MODERATE_CONCORDANCE.value
    assert RelationType.SAME_GENE_FAMILY.value in finding.relationships.values()


def test_reconciliation_point_mutation_same_mutation(reconciliation_engine):
    """
    Test when independent resources detect the exact same point mutation (e.g. GyrA S83L).
    Expected: HIGH_CONCORDANCE with SAME_MUTATION relationship.
    """
    mut_amr = AMRMutation(
        target="gyrA",
        protein_position=83,
        amino_acid_ref="S",
        amino_acid_alt="L",
        mutation_notation="S83L",
        mutation_type="SUBSTITUTION",
        screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
    )
    mut_res = AMRMutation(
        target="gyrA",
        protein_position=83,
        amino_acid_ref="S",
        amino_acid_alt="L",
        mutation_notation="S83L",
        mutation_type="SUBSTITUTION",
        screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
    )

    ev_amrfinder = create_mock_evidence(
        evidence_id="ev_01",
        resource="amrfinderplus",
        gene="gyrA_S83L",
        allele="gyrA_S83L",
        family="gyrA",
        mutation=mut_amr,
        start=2500,
        end=2700,
    )
    ev_resfinder = create_mock_evidence(
        evidence_id="ev_02",
        resource="resfinder",
        gene="gyrA",
        allele="gyrA_S83L",
        family="gyrA",
        mutation=mut_res,
        start=2500,
        end=2700,
    )

    findings = reconciliation_engine.reconcile([ev_amrfinder, ev_resfinder])

    assert len(findings) == 1
    finding = findings[0]
    assert finding.concordance == ConcordanceState.HIGH_CONCORDANCE.value
    assert finding.relationships["resfinder"] == RelationType.SAME_MUTATION.value
    assert len(finding.reconciled_mutations) == 1
    assert finding.reconciled_mutations[0].mutation_notation == "S83L"


# ============================================================================
# 2. Conflict Detection Tests
# ============================================================================

def test_reconciliation_explicit_conflict_detection(reconciliation_engine):
    """
    Test when one resource reports a determinant (REPORTED) and another actively
    assessed resource confirms absence/wild-type (NEGATIVE) for the same target.
    Expected: CONFLICTING_EVIDENCE concordance.
    """
    ev_positive = create_mock_evidence(
        evidence_id="ev_01",
        resource="card_rgi",
        gene="blaTEM-1",
        allele="blaTEM-1",
        family="TEM",
        start=100,
        end=960,
        status=SourceEvidenceStatus.REPORTED,
    )
    ev_negative = create_mock_evidence(
        evidence_id="ev_02",
        resource="amrfinderplus",
        gene="blaTEM-1",
        allele="blaTEM-1",
        family="TEM",
        start=100,
        end=960,
        status=SourceEvidenceStatus.NEGATIVE,
    )

    findings = reconciliation_engine.reconcile([ev_positive, ev_negative])

    assert len(findings) == 1
    finding = findings[0]
    assert finding.concordance == ConcordanceState.CONFLICTING_EVIDENCE.value


# ============================================================================
# 3. Spatial Clustering & Spatial Separation Tests
# ============================================================================

def test_reconciliation_distinct_spatial_loci(reconciliation_engine):
    """
    Test when multiple distinct determinants exist on the same contig but outside
    the spatial clustering window (e.g. at pos 1000 and pos 50000).
    Expected: Two independent ReconciledFindings.
    """
    ev_tem1 = create_mock_evidence(
        evidence_id="ev_01",
        resource="amrfinderplus",
        gene="blaTEM-1",
        start=1000,
        end=1860,
    )
    ev_mcr1 = create_mock_evidence(
        evidence_id="ev_02",
        resource="amrfinderplus",
        gene="mcr-1",
        start=50000,
        end=51600,
    )

    findings = reconciliation_engine.reconcile([ev_tem1, ev_mcr1])

    assert len(findings) == 2
    genes = {f.primary_determinant for f in findings}
    assert "blaTEM-1" in genes
    assert "mcr-1" in genes
