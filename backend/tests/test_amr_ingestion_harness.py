"""
Tests for AMR Real-Output Ingestion and Validation Harness.
Verifies parsing fidelity, evidence normalization, cross-resource reconciliation,
deterministic concordance, Level-4 mutation resolution, and genomic context
using authentic tool output formats (AMRFinderPlus, CARD/RGI, ResFinder/PointFinder, MEGARes).
"""

import os
import pytest
from app.bio.amr.ingestion_harness import AMRRealOutputIngestionHarness
from app.models_amr import (
    AMRInput,
    ConcordanceState,
    CrossResourceRelationship,
    MutationState,
    SourceEvidenceStatus,
)


@pytest.fixture
def harness():
    return AMRRealOutputIngestionHarness()


@pytest.fixture
def fixtures_dir():
    return os.path.join(os.path.dirname(__file__), "fixtures", "real_outputs")


# ============================================================================
# 1. AMRFinderPlus TSV Ingestion Tests
# ============================================================================

def test_ingest_amrfinder_tsv(harness, fixtures_dir):
    tsv_path = os.path.join(fixtures_dir, "amrfinder_real.tsv")
    observations = harness.ingest_amrfinder_tsv(tsv_path)

    assert len(observations) == 3
    assert all(obs.resource == "amrfinder" for obs in observations)
    assert all(obs.status == SourceEvidenceStatus.REPORTED for obs in observations)

    # Validate first observation: blaTEM-1
    tem1_obs = next(o for o in observations if o.raw_data.get("Gene symbol") == "blaTEM-1")
    assert tem1_obs.raw_data["Class"] == "BETA-LACTAM"
    assert tem1_obs.raw_data["Accession of closest sequence"] == "NG_050145.1"
    assert float(tem1_obs.raw_data["% Identity to reference sequence"]) == 100.0

    # Validate mutation observation: gyrA_S83L
    gyra_obs = next(o for o in observations if o.raw_data.get("Gene symbol") == "gyrA_S83L")
    assert gyra_obs.raw_data["Element type"] == "POINT"
    assert gyra_obs.raw_data["Class"] == "FLUOROQUINOLONE"


# ============================================================================
# 2. CARD / RGI JSON & TSV Ingestion Tests
# ============================================================================

def test_ingest_rgi_json(harness, fixtures_dir):
    json_path = os.path.join(fixtures_dir, "rgi_real.json")
    observations = harness.ingest_rgi_json(json_path)

    assert len(observations) == 3
    assert all(obs.resource == "card_rgi" for obs in observations)

    tem1 = next(o for o in observations if o.raw_data.get("ARO_name") == "TEM-1")
    assert tem1.raw_data["ARO_accession"] == "3000026"
    assert tem1.raw_data["resistance_mechanism"] == "antibiotic inactivation"

    gyra = next(o for o in observations if "gyrA" in o.raw_data.get("ARO_name", ""))
    assert gyra.raw_data["model_type"] == "protein variant model"
    assert gyra.raw_data["snps"][0]["mutation"] == "S83L"


def test_ingest_rgi_tsv(harness, fixtures_dir):
    tsv_path = os.path.join(fixtures_dir, "rgi_real.tsv")
    observations = harness.ingest_rgi_tsv(tsv_path)

    assert len(observations) == 3
    tem1 = next(o for o in observations if o.raw_data.get("Best_Hit_ARO") == "TEM-1")
    assert tem1.raw_data["ARO"] == "3000026"
    assert tem1.raw_data["Drug Class"] == "penam"


# ============================================================================
# 3. ResFinder & PointFinder Ingestion Tests
# ============================================================================

def test_ingest_resfinder_json(harness, fixtures_dir):
    json_path = os.path.join(fixtures_dir, "resfinder_real.json")
    observations = harness.ingest_resfinder_json(json_path)

    assert len(observations) == 3
    tem1 = next(o for o in observations if o.raw_data.get("name") == "blaTEM-1B")
    assert tem1.raw_data["accession"] == "AY458016"

    gyra = next(o for o in observations if o.raw_data.get("point_gene") == "gyrA")
    assert gyra.raw_data["pos"] == 83
    assert gyra.raw_data["mutation"] == "S83L"


def test_ingest_resfinder_tsv_acquired(harness, fixtures_dir):
    tsv_path = os.path.join(fixtures_dir, "resfinder_acquired.tsv")
    observations = harness.ingest_resfinder_tsv(tsv_path, is_pointfinder=False)

    assert len(observations) == 2
    tem = next(o for o in observations if o.raw_data.get("Resistance gene") == "blaTEM-1B")
    assert tem.raw_data["Position in contig"] == "100..960"
    assert tem.raw_data["Accession no."] == "AY458016"


def test_ingest_pointfinder_tsv(harness, fixtures_dir):
    tsv_path = os.path.join(fixtures_dir, "pointfinder_real.tsv")
    observations = harness.ingest_resfinder_tsv(tsv_path, is_pointfinder=True)

    assert len(observations) == 2
    s83l = next(o for o in observations if o.raw_data.get("Mutation") == "p.S83L")
    assert s83l.raw_data["point_gene"] == "gyrA"
    assert s83l.raw_data["Amino acid change"] == "Ser -> Leu"
    assert s83l.raw_data["Resistance"] == "Ciprofloxacin"


# ============================================================================
# 4. MEGARes BLAST Ingestion Tests
# ============================================================================

def test_ingest_megares_blast_tsv(harness, fixtures_dir):
    tsv_path = os.path.join(fixtures_dir, "megares_blast.tsv")
    observations = harness.ingest_megares_blast_tsv(tsv_path)

    assert len(observations) == 3
    assert all(obs.resource == "megares" for obs in observations)

    tem = next(o for o in observations if o.raw_data.get("megares_gene") == "TEM")
    assert tem.raw_data["megares_class"] == "Betalactams"
    assert tem.raw_data["megares_mechanism"] == "Class_A_betalactamases"
    assert float(tem.raw_data["pident"]) == 100.0


# ============================================================================
# 5. Full Phase 3 Pipeline Multi-Engine Integration Test
# ============================================================================

def test_full_phase3_multi_engine_pipeline(harness, fixtures_dir):
    """
    Ingests authentic outputs from all 4 engines and executes Phase 3 pipeline:
    RAW -> NORMALIZATION -> RECONCILIATION -> CONCORDANCE -> MUTATION -> GENOMIC CONTEXT.
    """
    all_observations = []
    all_observations.extend(harness.ingest_amrfinder_tsv(os.path.join(fixtures_dir, "amrfinder_real.tsv")))
    all_observations.extend(harness.ingest_rgi_json(os.path.join(fixtures_dir, "rgi_real.json")))
    all_observations.extend(harness.ingest_resfinder_json(os.path.join(fixtures_dir, "resfinder_real.json")))
    all_observations.extend(harness.ingest_megares_blast_tsv(os.path.join(fixtures_dir, "megares_blast.tsv")))

    assert len(all_observations) == 12  # 3 from each of the 4 engines

    input_data = AMRInput(
        sequence_id="multi_engine_benchmark",
        sequence_hash="a1b2c3d4e5f6",
        input_type="nucleotide_fasta",
    )

    result = harness.run_phase3_pipeline(all_observations, input_data)

    # 1. Manifest verification
    assert result.manifest.raw_observation_count == 12
    assert result.manifest.normalized_evidence_count == 12
    assert len(result.manifest.active_resources) == 4
    assert result.manifest.reconciled_finding_count >= 3

    # 2. Reconciled Findings: blaTEM cluster
    tem_finding = next(f for f in result.reconciled_findings if "tem" in f.primary_determinant.lower())
    assert tem_finding.concordance == ConcordanceState.HIGH
    assert len(tem_finding.normalized_evidence_ids) >= 3
    # Check relationship types present
    assert any(
        r in tem_finding.relationships.values() or r.value in tem_finding.relationships.values()
        for r in (CrossResourceRelationship.SAME_DETERMINANT, CrossResourceRelationship.SAME_GENE_FAMILY, CrossResourceRelationship.SAME_ALLELE)
    )

    # 3. Reconciled Findings: blaCTX-M cluster
    ctxm_finding = next(f for f in result.reconciled_findings if "ctx-m" in f.primary_determinant.lower())
    assert ctxm_finding.concordance == ConcordanceState.HIGH
    assert len(ctxm_finding.normalized_evidence_ids) >= 3

    # 4. Mutation Resolution: gyrA S83L
    gyra_finding = next(f for f in result.reconciled_findings if "gyra" in f.primary_determinant.lower())
    assert len(gyra_finding.reconciled_mutations) > 0
    mut = gyra_finding.reconciled_mutations[0]
    assert mut.protein_position == 83
    assert mut.screening_state == MutationState.KNOWN_AMR_ASSOCIATED

    # 5. Genomic Context Verification (Contig and Co-localization)
    assert tem_finding.genomic_locus is not None
    assert tem_finding.genomic_locus.contig == "contig_1"
    assert tem_finding.genomic_locus.start == 100
    assert tem_finding.genomic_locus.end == 960


# ============================================================================
# 6. Source Evidence Status Preservation & Non-Equivalence Tests
# ============================================================================

def test_source_evidence_status_non_equivalence(harness):
    """
    Validates that all 6 source evidence statuses are distinct and non-equivalent:
    NOT_REPORTED != NEGATIVE != UNAVAILABLE != UNSUPPORTED != NOT_ASSESSED != REPORTED.
    """
    statuses = [
        SourceEvidenceStatus.REPORTED,
        SourceEvidenceStatus.NEGATIVE,
        SourceEvidenceStatus.NOT_REPORTED,
        SourceEvidenceStatus.NOT_ASSESSED,
        SourceEvidenceStatus.UNSUPPORTED,
        SourceEvidenceStatus.UNAVAILABLE,
    ]

    # Verify all 6 are mutually unique
    assert len(set(statuses)) == 6
    assert SourceEvidenceStatus.NOT_REPORTED != SourceEvidenceStatus.NEGATIVE
    assert SourceEvidenceStatus.UNAVAILABLE != SourceEvidenceStatus.UNSUPPORTED
    assert SourceEvidenceStatus.NOT_ASSESSED != SourceEvidenceStatus.NOT_REPORTED
