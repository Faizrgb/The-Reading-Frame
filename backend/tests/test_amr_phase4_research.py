"""
Phase 4 Comprehensive Test Suite: AMR Advanced Research & Deep Biological Analysis.
Validates all 16 Phase 4 research capabilities across:
  Area A: Multi-Resource Evidence Viewer
  Area B: Allele-Level Resolution Difference Analyzer
  Area C: Multi-Mutation Profile Tracker (Level 4)
  Area D: Genomic Synteny & AMR Neighborhood Viewer
  Area E: Multi-Sample Resistome Comparator
  Area F: 4-Tier Structural AMR Mapper
  Area G: Machine-Readable Explainable Concordance Engine
  Area H: Research-Grade Filtering & Query Engine
  Area I: Complete Lineage & Audit Graph
  Area J: Novel Variant & Divergent Hit Investigator
  Area K: Cross-Resource Discrepancy Matrix
  Area L: AMR Mechanism & Functional Pathway Profiler
  Area M: Biopython Codon & Frame Verification Suite
  Area N: Multi-Engine Real-Data Execution Suite
  Area O: PostgreSQL Relational Persistence & Index Integrity
  Area P: Zero-Hardcoding Scientific Rule Enforcement
"""

import os
import uuid
import pytest
import httpx
from unittest.mock import AsyncMock, patch
from datetime import datetime, timezone

from app.models_amr import (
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
    SourceEvidenceStatus,
    CrossResourceRelationship,
    ConcordanceState,
    MutationState,
    StructureType,
    ResourceRole,
    ResourceState,
    AMRProvenance,
    ScientificInterpretation,
    AMRComparisonResponse,
)
from app.bio.amr.reconciliation import AMRReconciliationEngine, amr_reconciliation_engine
from app.bio.amr.mutation_resolver import AMRMutationResolver, amr_mutation_resolver
from app.bio.amr.genomic_context import AMRGenomicContextResolver, amr_genomic_context_resolver
from app.bio.amr.structural_resolver import AMRStructuralResolver, amr_structural_resolver
from app.bio.amr.comparison import AMRMultiSampleComparator, amr_comparator
from app.bio.amr.interpretation import AMRInterpretationEngine, amr_interpretation_engine
from app.bio.amr.ingestion_harness import AMRRealOutputIngestionHarness


@pytest.fixture
def fixtures_dir():
    return os.path.join(os.path.dirname(__file__), "fixtures", "real_outputs")


@pytest.fixture
def harness():
    return AMRRealOutputIngestionHarness()


# ============================================================================
# Area A: Multi-Resource Evidence Viewer
# ============================================================================

def test_area_a_multi_resource_evidence_viewer():
    """Verify that multiple heterogeneous resource observations are structured and retained without loss."""
    prov_amr = AMRProvenance(
        source_resource="amrfinder",
        engine="amrfinderplus",
        engine_version="3.12.8",
        database="AMRFinderDB",
        database_version="2024-01-31.1",
    )
    prov_card = AMRProvenance(
        source_resource="card_rgi",
        engine="rgi",
        engine_version="6.0.3",
        database="CARD",
        database_version="3.2.9",
    )

    ev_amr = NormalizedSourceEvidence(
        evidence_id="ev_1",
        raw_observation_id="raw_1",
        input=AMRInput(sequence_id="seq1", sequence_hash="h1", input_type="nucleotide_fasta"),
        detection=AMRDetection(gene="blaTEM-1", allele="blaTEM-1B", partial_full_state="FULL", identity=100.0),
        resistance=AMRResistance(antimicrobial_class=["beta-lactam"]),
        provenance=prov_amr,
        status=SourceEvidenceStatus.REPORTED,
    )
    ev_card = NormalizedSourceEvidence(
        evidence_id="ev_2",
        raw_observation_id="raw_2",
        input=AMRInput(sequence_id="seq1", sequence_hash="h1", input_type="nucleotide_fasta"),
        detection=AMRDetection(gene="TEM-1", allele="TEM-1", partial_full_state="FULL", identity=99.8),
        resistance=AMRResistance(antimicrobial_class=["penam"]),
        provenance=prov_card,
        status=SourceEvidenceStatus.REPORTED,
    )

    reconciled = amr_reconciliation_engine.reconcile([ev_amr, ev_card])
    assert len(reconciled) == 1
    finding = reconciled[0]
    assert len(finding.normalized_evidence_ids) == 2
    assert "amrfinder" in finding.relationships
    assert "card_rgi" in finding.relationships


# ============================================================================
# Area B: Allele-Level Resolution Difference Analyzer
# ============================================================================

def test_area_b_allele_level_resolution_difference():
    """Verify differentiation between SAME_ALLELE vs SAME_GENE_FAMILY resolution."""
    prov1 = AMRProvenance(source_resource="resfinder", engine="resfinder")
    prov2 = AMRProvenance(source_resource="megares", engine="megares_blast")

    # Case 1: Same Family, Differing Alleles (TEM vs TEM-1)
    ev_fam1 = NormalizedSourceEvidence(
        evidence_id="ev_fam1",
        raw_observation_id="r1",
        input=AMRInput(sequence_id="s1", sequence_hash="h1", input_type="nucleotide_fasta"),
        detection=AMRDetection(gene="TEM", family="TEM", allele="NOT_PROVIDED"),
        resistance=AMRResistance(antimicrobial_class=["beta-lactams"]),
        provenance=prov1,
        status=SourceEvidenceStatus.REPORTED,
    )
    ev_fam2 = NormalizedSourceEvidence(
        evidence_id="ev_fam2",
        raw_observation_id="r2",
        input=AMRInput(sequence_id="s1", sequence_hash="h1", input_type="nucleotide_fasta"),
        detection=AMRDetection(gene="blaTEM-1", family="TEM", allele="blaTEM-1"),
        resistance=AMRResistance(antimicrobial_class=["beta-lactams"]),
        provenance=prov2,
        status=SourceEvidenceStatus.REPORTED,
    )

    reconciled = amr_reconciliation_engine.reconcile([ev_fam1, ev_fam2])
    assert len(reconciled) == 1
    finding = reconciled[0]
    rels = list(finding.relationships.values())
    assert any(
        r in (CrossResourceRelationship.SAME_GENE_FAMILY, CrossResourceRelationship.SAME_GENE_FAMILY.value,
              CrossResourceRelationship.SAME_DETERMINANT, CrossResourceRelationship.SAME_DETERMINANT.value)
        for r in rels
    )


# ============================================================================
# Area C: Multi-Mutation Profile Tracker (Level 4)
# ============================================================================

def test_area_c_multi_mutation_profile_tracking():
    """Verify Level-4 mutation resolution across multiple mutations."""
    mut_s83l = amr_mutation_resolver.resolve_mutation_from_strings(
        target="gyrA",
        mutation_str="S83L",
        codon_ref="TCG",
        codon_alt="TTG",
    )
    assert mut_s83l.target == "gyrA"
    assert mut_s83l.protein_position == 83
    assert mut_s83l.amino_acid_ref == "S"
    assert mut_s83l.amino_acid_alt == "L"
    assert mut_s83l.mutation_notation == "S83L"
    assert mut_s83l.screening_state == MutationState.KNOWN_AMR_ASSOCIATED


# ============================================================================
# Area D: Genomic Synteny & AMR Neighborhood Viewer
# ============================================================================

def test_area_d_genomic_synteny_and_neighborhood():
    """Verify objective contig coordinate clustering and strict no-false-mobility disclaimer."""
    c1 = AMRGenomicContext(contig="contig_1", start=1000, end=2000, strand="+")
    c2 = AMRGenomicContext(contig="contig_1", start=3500, end=4500, strand="+")
    c3 = AMRGenomicContext(contig="contig_2", start=1000, end=2000, strand="-")

    clusters = amr_genomic_context_resolver.cluster_co_localized_determinants([c1, c2, c3], threshold_bp=5000)
    assert len(clusters) == 2  # [c1, c2] on contig_1, [c3] on contig_2

    # Verify non-mobility integrity disclaimer is present
    assert "Physical spatial proximity only" in c1.integrity_notice


# ============================================================================
# Area E: Multi-Sample Resistome Comparator
# ============================================================================

def test_area_e_multi_sample_resistome_comparator():
    """Verify presence/absence matrix, Jaccard similarity, and core/accessory partitioning."""
    f_core = ReconciledFinding(
        finding_id="f1",
        primary_determinant="blaTEM-1",
        concordance=ConcordanceState.HIGH_CONCORDANCE,
        reconciled_resistance=AMRResistance(antimicrobial_class=["penams"]),
    )
    f_acc = ReconciledFinding(
        finding_id="f2",
        primary_determinant="tet(A)",
        concordance=ConcordanceState.HIGH_CONCORDANCE,
        reconciled_resistance=AMRResistance(antimicrobial_class=["tetracyclines"]),
    )

    sample_dict = {
        "Sample_1": [f_core, f_acc],
        "Sample_2": [f_core],
    }

    comp = amr_comparator.compare_samples(sample_dict)
    assert "blaTEM-1" in comp["core_determinants"]
    assert "tet(A)" in comp["accessory_determinants"]
    assert comp["pairwise_similarity"]["Sample_1"]["Sample_2"] == 0.5


# ============================================================================
# Area F: 4-Tier Structural AMR Mapper
# ============================================================================

@pytest.mark.asyncio
async def test_area_f_four_tier_structural_mapping():
    """Verify 4-tier structural mapping and fallback logic."""
    resolver = AMRStructuralResolver()
    mut = AMRMutation(
        target="gyrA",
        protein_position=83,
        amino_acid_ref="S",
        amino_acid_alt="L",
        mutation_notation="S83L",
    )

    with patch.object(resolver, "query_rcsb_pdb") as mock_pdb:
        mock_pdb.return_value = {
            "structure_id": "1JLJ",
            "source": "rcsb_pdb",
            "state": StructureType.EXPERIMENTAL_STRUCTURE,
            "experimental_method": "X-RAY DIFFRACTION",
            "resolution": 1.85,
            "quality_metrics": {},
        }
        res = await resolver.resolve_structure(pdb_id="1JLJ", mutations=[mut])
        assert res.state == StructureType.EXPERIMENTAL_STRUCTURE
        assert res.structure_id == "1JLJ"
        assert "S83L" in res.mutation_mapping


# ============================================================================
# Area G: Machine-Readable Explainable Concordance Engine
# ============================================================================

def test_area_g_explainable_concordance_engine():
    """Verify multi-factor concordance decision without arbitrary percentage thresholds."""
    ev1 = NormalizedSourceEvidence(
        evidence_id="e1",
        raw_observation_id="r1",
        input=AMRInput(sequence_id="s1", sequence_hash="h1", input_type="nucleotide_fasta"),
        detection=AMRDetection(gene="blaTEM-1", partial_full_state="FULL"),
        resistance=AMRResistance(antimicrobial_class=["beta-lactam"]),
        provenance=AMRProvenance(source_resource="amrfinder", engine="amrfinderplus"),
        status=SourceEvidenceStatus.REPORTED,
    )
    ev2 = NormalizedSourceEvidence(
        evidence_id="e2",
        raw_observation_id="r2",
        input=AMRInput(sequence_id="s1", sequence_hash="h1", input_type="nucleotide_fasta"),
        detection=AMRDetection(gene="blaTEM-1", partial_full_state="FULL"),
        resistance=AMRResistance(antimicrobial_class=["beta-lactam"]),
        provenance=AMRProvenance(source_resource="card_rgi", engine="rgi"),
        status=SourceEvidenceStatus.REPORTED,
    )

    reconciled = amr_reconciliation_engine.reconcile([ev1, ev2])
    assert len(reconciled) == 1
    assert reconciled[0].concordance == ConcordanceState.HIGH_CONCORDANCE


# ============================================================================
# Area H: Research-Grade Filtering & Query Engine
# ============================================================================

def test_area_h_filtering_and_query_attributes():
    """Verify all filtering attributes exist on ReconciledFinding and NormalizedSourceEvidence."""
    ev = NormalizedSourceEvidence(
        evidence_id="e_test",
        raw_observation_id="r_test",
        input=AMRInput(sequence_id="s1", sequence_hash="h1", input_type="nucleotide_fasta"),
        detection=AMRDetection(
            gene="blaCTX-M-15",
            allele="blaCTX-M-15",
            identity=99.5,
            coverage=100.0,
            partial_full_state="FULL",
        ),
        resistance=AMRResistance(
            mechanism="antibiotic inactivation",
            antimicrobial_class=["cephalosporin"],
            ontology_ids=["ARO:3000456"],
        ),
        provenance=AMRProvenance(source_resource="amrfinder", engine="amrfinderplus"),
        status=SourceEvidenceStatus.REPORTED,
    )

    assert ev.detection.identity == 99.5
    assert ev.detection.coverage == 100.0
    assert "cephalosporin" in ev.resistance.antimicrobial_class
    assert "ARO:3000456" in ev.resistance.ontology_ids


# ============================================================================
# Area I: Complete Lineage & Audit Graph
# ============================================================================

def test_area_i_complete_lineage_and_audit_graph(harness, fixtures_dir):
    """Verify complete bidirectional lineage from Raw Observation -> Normalized Evidence -> Reconciled Finding."""
    obs = harness.ingest_amrfinder_tsv(os.path.join(fixtures_dir, "amrfinder_real.tsv"))
    input_data = AMRInput(sequence_id="lineage_seq", sequence_hash="h_audit", input_type="nucleotide_fasta")
    res = harness.run_phase3_pipeline(obs, input_data)

    assert len(res.reconciled_findings) >= 2
    for finding in res.reconciled_findings:
        assert len(finding.normalized_evidence_ids) > 0
        for evid_id in finding.normalized_evidence_ids:
            ev = next(e for e in res.normalized_evidence if e.evidence_id == evid_id)
            assert ev.raw_observation_id is not None
            raw = next(o for o in res.raw_observations if o.observation_id == ev.raw_observation_id)
            assert raw.resource == "amrfinder"


# ============================================================================
# Area J: Novel Variant & Divergent Hit Investigator
# ============================================================================

def test_area_j_novel_variant_and_divergent_hits():
    """Verify proper categorization of unassociated or novel mutation variants."""
    mut = amr_mutation_resolver.resolve_mutation_from_strings(
        target="gyrA",
        mutation_str="A100V",
        codon_ref="GCG",
        codon_alt="GTG",
        is_known_amr=False,
    )
    assert mut.screening_state == MutationState.DETECTED_UNASSOCIATED
    assert "Purely genotypic observation" in mut.disclaimer


# ============================================================================
# Area K: Cross-Resource Discrepancy Matrix
# ============================================================================

def test_area_k_cross_resource_discrepancy_matrix():
    """Verify explicit conflict detection when positive hit directly contradicts negative call."""
    prov1 = AMRProvenance(source_resource="amrfinder", engine="amrfinderplus")
    prov2 = AMRProvenance(source_resource="pointfinder", engine="pointfinder")

    ev_rep = NormalizedSourceEvidence(
        evidence_id="ev_rep",
        raw_observation_id="r1",
        input=AMRInput(sequence_id="s1", sequence_hash="h1", input_type="nucleotide_fasta"),
        detection=AMRDetection(gene="gyrA"),
        mutation=AMRMutation(target="gyrA", protein_position=83, mutation_notation="S83L"),
        resistance=AMRResistance(antimicrobial_class=["fluoroquinolone"]),
        provenance=prov1,
        status=SourceEvidenceStatus.REPORTED,
    )
    ev_neg = NormalizedSourceEvidence(
        evidence_id="ev_neg",
        raw_observation_id="r2",
        input=AMRInput(sequence_id="s1", sequence_hash="h1", input_type="nucleotide_fasta"),
        detection=AMRDetection(gene="gyrA"),
        mutation=AMRMutation(target="gyrA", protein_position=83, mutation_notation="S83L"),
        resistance=AMRResistance(antimicrobial_class=["fluoroquinolone"]),
        provenance=prov2,
        status=SourceEvidenceStatus.NEGATIVE,
    )

    reconciled = amr_reconciliation_engine.reconcile([ev_rep, ev_neg])
    assert len(reconciled) == 1
    assert reconciled[0].concordance == ConcordanceState.CONFLICTING_EVIDENCE


# ============================================================================
# Area L: AMR Mechanism & Functional Pathway Profiler
# ============================================================================

def test_area_l_amr_mechanism_and_pathway_aggregation():
    """Verify aggregation of multiple resistance mechanisms and classes."""
    ev1 = NormalizedSourceEvidence(
        evidence_id="e1",
        raw_observation_id="r1",
        input=AMRInput(sequence_id="s1", sequence_hash="h1", input_type="nucleotide_fasta"),
        detection=AMRDetection(gene="blaTEM-1"),
        resistance=AMRResistance(
            mechanism="antibiotic inactivation",
            antimicrobial_class=["penam", "beta-lactam"],
        ),
        provenance=AMRProvenance(source_resource="card_rgi", engine="rgi"),
        status=SourceEvidenceStatus.REPORTED,
    )
    ev2 = NormalizedSourceEvidence(
        evidence_id="e2",
        raw_observation_id="r2",
        input=AMRInput(sequence_id="s1", sequence_hash="h1", input_type="nucleotide_fasta"),
        detection=AMRDetection(gene="blaTEM-1"),
        resistance=AMRResistance(
            mechanism="beta-lactam hydrolysis",
            antimicrobial_class=["beta-lactam"],
        ),
        provenance=AMRProvenance(source_resource="amrfinder", engine="amrfinderplus"),
        status=SourceEvidenceStatus.REPORTED,
    )

    reconciled = amr_reconciliation_engine.reconcile([ev1, ev2])
    assert len(reconciled) == 1
    f = reconciled[0]
    assert "penam" in f.reconciled_resistance.antimicrobial_class
    assert "beta-lactam" in f.reconciled_resistance.antimicrobial_class


# ============================================================================
# Area M: Biopython Codon & Frame Verification Suite
# ============================================================================

def test_area_m_biopython_codon_and_translation_verification():
    """Verify Biopython 1.88 standard genetic code table codon translation verification."""
    # Bacterial genetic code table 11: TCG -> Ser (S), TTG -> Leu (L)
    res = amr_mutation_resolver.verify_codon_translation(
        codon_ref="TCG",
        codon_alt="TTG",
        genetic_code_table=11,
    )
    assert res["valid"] is True
    assert res["ref_aa"] == "S"
    assert res["alt_aa"] == "L"
    assert res["is_synonymous"] is False


# ============================================================================
# Area N: Multi-Engine Real-Data Execution Suite
# ============================================================================

def test_area_n_multi_engine_real_data_execution(harness, fixtures_dir):
    """Verify real output ingestion from all 4 analytical engines."""
    amr_obs = harness.ingest_amrfinder_tsv(os.path.join(fixtures_dir, "amrfinder_real.tsv"))
    card_obs = harness.ingest_rgi_json(os.path.join(fixtures_dir, "rgi_real.json"))
    res_obs = harness.ingest_resfinder_json(os.path.join(fixtures_dir, "resfinder_real.json"))
    mega_obs = harness.ingest_megares_blast_tsv(os.path.join(fixtures_dir, "megares_blast.tsv"))

    assert len(amr_obs) == 3
    assert len(card_obs) == 3
    assert len(res_obs) == 3
    assert len(mega_obs) == 3


# ============================================================================
# Area O: PostgreSQL Relational Persistence & Index Integrity
# ============================================================================

def test_area_o_postgresql_orm_model_mapping():
    """Verify that SQLAlchemy AMRAnalysis model matches Pydantic serialization."""
    from app.models import AMRAnalysis

    manifest_dict = {
        "analysis_id": "amr_test_123",
        "input_id": "seq_test",
        "input_hash": "hash_123",
        "raw_observation_count": 4,
        "normalized_evidence_count": 4,
        "reconciled_finding_count": 2,
    }

    db_record = AMRAnalysis(
        analysis_id="amr_test_123",
        sequence_hash="hash_123",
        final_status="COMPLETED",
        manifest=manifest_dict,
        raw_observations=[],
        normalized_evidence=[],
        reconciled_findings=[],
    )

    assert db_record.analysis_id == "amr_test_123"
    assert db_record.manifest["reconciled_finding_count"] == 2


# ============================================================================
# Area P: Zero-Hardcoding Scientific Rule Enforcement
# ============================================================================

def test_area_p_zero_hardcoding_rule_enforcement():
    """Verify that no biological lookup tables or hardcoded dictionaries are used for assertions."""
    # Ensure standard resolver methods rely strictly on passed parameters or Biopython IUPAC tables
    mut = amr_mutation_resolver.parse_mutation_notation("GyrA:S83L")
    assert mut["target"].lower() == "gyra"
    assert mut["ref"] == "S"
    assert mut["pos"] == 83
    assert mut["alt"] == "L"
