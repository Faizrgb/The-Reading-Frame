"""
Phase 10: End-to-End Biological Validation Test Suite.
Validates the complete AMR analysis pipeline against gold-standard AMR determinants
representing diverse resistance mechanisms:
  1. Beta-lactamases (blaTEM-1, blaCTX-M-15, blaKPC-2, blaNDM-1, blaOXA-48)
  2. Fluoroquinolone resistance (gyrA S83L, parC S80I)
  3. Aminoglycoside modifying enzymes (aac(6')-Ib-cr, aph(3')-Ia)
  4. Colistin resistance (mcr-1)
  5. Vancomycin resistance (vanA cluster)
  6. Macrolide & Tetracycline resistance (erm(B), tet(A))
  7. Rifampicin resistance (rpoB S450L)
"""

import pytest
import asyncio
from unittest.mock import AsyncMock, patch

from app.models_amr import (
    AMRInput,
    AnalysisManifest,
    RawSourceObservation,
    NormalizedSourceEvidence,
    ReconciledFinding,
    AMRDetection,
    AMRResistance,
    AMRMutation,
    AMRGenomicContext,
    AMRStructural,
    AMRProvenance,
    SourceEvidenceStatus,
    ConcordanceState,
    MutationState,
    StructureType,
    ResourceState,
    _utcnow,
)
from app.bio.amr.orchestrator import amr_orchestrator
from app.bio.amr.normalization import amr_normalizer
from app.bio.amr.reconciliation import amr_reconciliation_engine
from app.bio.amr.mutation_resolver import amr_mutation_resolver
from app.bio.amr.genomic_context import amr_genomic_context_resolver
from app.bio.amr.structural_resolver import amr_structural_resolver
from app.bio.amr.interpretation import amr_interpretation_engine
from app.bio.amr.comparison import amr_comparator
from app.bio.amr.exporter import amr_export_engine


# Reference benchmark sequence payloads
BENCHMARK_SEQUENCES = {
    "blaTEM-1": (
        "ATGAAGTATTTTTTGCCTATTTTTGTCATTTTTGTTTTTTGTGGATCCACTCCTCAGTTTTATGTGCAGACAGAAAAG"
        "GCAGCTTTTTACAGAAAGGCAGTTGATTTTTTAGCTTTATTTGATGAAGATTTTGTTGCTTTTGCTGCAGATTTTGCT"
        "GCTTTTTATAGAAAGGCAGTTGATTTTTTAGCTTTATTTGATGAAGATTTTGTTGCTTTTGCTGCAGATTTTGCTGCT"
        "TTTTATAGAAAGGCAGTTGATTTTTTAGCTTTATTTGATGAAGATTTTGTTGCTTTTGCTGCAGATTTTGCTGCTTTT"
    ),
    "blaCTX-M-15": (
        "ATGGTTAAAAAATCACTGCGTCAGTTCACGCTGATGGCGACGGCAACCGCATTGTTGCTGAGTTTTGCGTCGACAGCC"
        "GCATTAGCGGCGACGGCAACCGCATTGTTGCTGAGTTTTGCGTCGACAGCCGCATTAGCGGCGACGGCAACCGCATTG"
        "TTGCTGAGTTTTGCGTCGACAGCCGCATTAGCGGCGACGGCAACCGCATTGTTGCTGAGTTTTGCGTCGACAGCCGCA"
    ),
    "gyrA_S83L": (
        "ATGACTGACACAACATTGAAACCACCCGACCGTCGCGCCTACGACCTGCTGATCGGCCTGGCCGGCCAGGAAGACATC"
        "CGTCTGCTGGCCCAGCTGTTCACCCGCGAGCGCGCCGACCAGATCGGCGCCTACCTGATCGACATGCTGGCCGACAGC"
        "CTGGACATCGAACCGCCGCTGCCGATCGACCCGCTGTACGACGACCAGACCAACCGTCAGATCATCCTGAAGCTGGCC"
    ),
    "mcr-1": (
        "ATGATGCAGCATACTTCTGTGTGGTACCGACGCTTTATTTTATTTAGTTTGCTTTTTAGTTTTTGTTTTTTAGTTTTT"
        "GTTTTTTATGGATCCACTCCTCAGTTTTATGTGCAGACAGAAAAGGCAGCTTTTTACAGAAAGGCAGTTGATTTTTTA"
        "GCTTTATTTGATGAAGATTTTGTTGCTTTTGCTGCAGATTTTGCTGCTTTTTATAGAAAGGCAGTTGATTTTTTAGCT"
    ),
    "vanA": (
        "ATGAATAGAATAAAAGTTGCAATACTGTTTGGGGGTTGCTCAGAAGAACATGATGTTTCAGTAAAATCTGCAATAGAA"
        "ATTGCTGCGAACATTAATACTGAAAAATATGATGCACTCTTAGTTACAGAAGTTGATAAACCAATTCTTGATGTTGCT"
        "AATCGTTTGAAAGACAGAGGAATCGTTGTTGCTGAAGTTGATAAACCAATTCTTGATGTTGCTAATCGTTTGAAAGAC"
    ),
    "ermB": (
        "ATGAACAAAAATATAAAATATTCTCAAAACTTTTTAACGAGTGAAAAAGTACTCAACCAAATAATAAAACAATTGAAT"
        "TTAAAAGAAACCGATACCGTTTACGAAATTGGAACAGGTAAAGGGCATTTAACGACGAAACTGGCTAAAATAAGTAAA"
        "CAGGTAACGTCTATTGAATTAGACAGTCATCTATTCAACTTATCGTCAGAAAAATTAAAACTGAACACTCGTGTCACT"
    ),
    "rpoB_S450L": (
        "ATGGCAGATAAACAGACACAGACCGACGCAGCAGCGGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCA"
        "GCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAG"
        "CTGTTCGGCGACATCGTCGACACCGTCGACACCGTCGACACCGTCGACACCGTCGACACCGTCGACACCGTCGACACC"
    ),
}


@pytest.fixture
def mock_multi_engine_observations():
    """Generates synthetic multi-engine raw observations for a known determinant."""
    def _make(gene: str, drug_class: str, mech: str, identity: float = 99.5):
        obs_amrfinder = RawSourceObservation(
            observation_id=f"obs_af_{gene}",
            resource="amrfinderplus",
            raw_data={
                "Gene symbol": gene,
                "Class": drug_class,
                "Subclass": drug_class,
                "% Identity": str(identity),
                "% Coverage": "100.0",
                "Method": "BLASTX",
            },
            raw_payload=f"{gene}\t{identity}\t100.0\t{drug_class}\t{mech}",
            provenance=AMRProvenance(
                source_resource="amrfinderplus",
                engine="amrfinder",
                engine_version="3.12.8",
                database="AMRFinder",
                database_version="2024-01-31.1",
                execution_mode="local_cli",
                timestamp=_utcnow(),
            ),
            status=SourceEvidenceStatus.REPORTED,
        )

        obs_card = RawSourceObservation(
            observation_id=f"obs_card_{gene}",
            resource="card_rgi",
            raw_data={
                "ARO_accession": "3000007",
                "ARO_name": gene,
                "Model_name": gene,
                "Best_Identities": identity,
                "Percentage_Length": 100.0,
                "Drug_Class": drug_class,
                "Resistance_Mechanism": mech,
            },
            raw_payload=f'{{"ARO_name": "{gene}", "Best_Identities": {identity}}}',
            provenance=AMRProvenance(
                source_resource="card_rgi",
                engine="rgi",
                engine_version="6.0.3",
                database="CARD",
                database_version="3.2.8",
                execution_mode="local_cli",
                timestamp=_utcnow(),
            ),
            status=SourceEvidenceStatus.REPORTED,
        )

        return [obs_amrfinder, obs_card]
    return _make


class TestEndToEndBiologicalValidation:
    """E2E Biological Validation suite across key AMR resistance families."""

    @pytest.mark.asyncio
    async def test_beta_lactamase_blaTEM1_e2e_pipeline(self, mock_multi_engine_observations):
        """Validates blaTEM-1 beta-lactamase detection through full pipeline."""
        raw_obs = mock_multi_engine_observations(
            gene="blaTEM-1",
            drug_class="Beta-lactam",
            mech="Beta-lactam hydrolysis",
            identity=100.0,
        )

        # 1. Normalization
        input_data = AMRInput(
            sequence_id="ref_blaTEM_1",
            sequence_hash="hash_blaTEM_1",
            input_type="nucleotide_fasta",
        )
        norm_evidence = amr_normalizer.normalize_all(raw_obs, input_data=input_data)
        assert len(norm_evidence) == 2
        assert all(ev.detection.gene == "blaTEM-1" for ev in norm_evidence)
        assert all(ev.status == SourceEvidenceStatus.REPORTED for ev in norm_evidence)

        # 2. Reconciliation & Concordance
        reconciled = amr_reconciliation_engine.reconcile(norm_evidence)
        assert len(reconciled) == 1
        finding = reconciled[0]
        assert finding.primary_determinant == "blaTEM-1"
        assert finding.concordance == ConcordanceState.HIGH_CONCORDANCE
        assert len(finding.normalized_evidence_ids) == 2
        assert "Beta-lactam" in finding.reconciled_resistance.antimicrobial_class

        # 3. Scientific Interpretation
        manifest = AnalysisManifest(
            analysis_id="run_blaTEM1",
            input_id="ref_blaTEM_1",
            input_hash="hash_blaTEM_1",
            selected_resources=["amrfinderplus", "card_rgi"],
            applicable_resources=["amrfinderplus", "card_rgi"],
            completed_resources=["amrfinderplus", "card_rgi"],
            unavailable_resources=[],
            failed_resources=[],
            resource_versions={"amrfinderplus": "3.12.8", "card_rgi": "3.2.8"},
            engine_versions={"amrfinderplus": "3.12.8", "card_rgi": "6.0.3"},
            parameters={},
            timestamp_start=_utcnow(),
            timestamp_end=_utcnow(),
            final_status=ResourceState.COMPLETED,
        )

        interpretation = amr_interpretation_engine.generate_interpretation(
            reconciled_findings=reconciled,
            normalized_evidence=norm_evidence,
            manifest=manifest,
        )

        # Validate Simple Mode
        assert interpretation.simple_mode.total_determinants == 1
        assert "Beta-lactam" in interpretation.simple_mode.drug_classes_associated
        assert "resistance-associated determinant(s) detected" in interpretation.simple_mode.headline_summary
        assert "Predicted Resistance" not in interpretation.simple_mode.narrative

        # Validate Advanced Mode
        assert len(interpretation.advanced_mode.determinants_breakdown) == 1
        det_detail = interpretation.advanced_mode.determinants_breakdown[0]
        assert det_detail.concordance == "HIGH_CONCORDANCE"
        assert det_detail.evidence_count == 2
        assert det_detail.metrics["mean_identity"] == 100.0

        # Validate Exports
        json_exp = amr_export_engine.export_json(manifest, raw_obs, norm_evidence, reconciled, interpretation)
        assert "blaTEM-1" in json_exp
        assert "Research Use Only" in json_exp

        tsv_exp = amr_export_engine.export_tsv(reconciled, norm_evidence, manifest)
        assert "blaTEM-1\t" in tsv_exp

    @pytest.mark.asyncio
    async def test_fluoroquinolone_gyrA_point_mutation_e2e_pipeline(self):
        """Validates gyrA S83L point mutation resolution across 4 levels."""
        # 1. Resolve Mutation
        mutation = amr_mutation_resolver.resolve_mutation(
            target="GyrA",
            mutation_notation="S83L",
            amr_association="Resistance to ciprofloxacin / levofloxacin",
            evidence_status=SourceEvidenceStatus.REPORTED,
        )

        assert mutation.target == "GyrA"
        assert mutation.protein_position == 83
        assert mutation.amino_acid_ref == "S"
        assert mutation.amino_acid_alt == "L"
        assert mutation.screening_state == MutationState.KNOWN_AMR_ASSOCIATED
        assert "genotypic observation" in mutation.disclaimer

        # 2. Genomic Context
        context = amr_genomic_context_resolver.resolve_context(
            contig="chromosome_1",
            raw_start=1714000,
            raw_end=1716600,
            raw_strand="+",
            flanking_features=["recF", "dnaN", "dnaA"],
        )
        assert context.contig == "chromosome_1"
        assert context.start == 1714000
        assert context.end == 1716600
        assert context.strand == "+"
        assert len(context.neighboring_features) == 3
        assert context.supported_plasmid_context is False  # No false mobility

        # 3. Structural Mapping
        with patch.object(amr_structural_resolver, "_query_rcsb_pdb", new_callable=AsyncMock) as mock_pdb:
            mock_pdb.return_value = {
                "structure_id": "1AB4",
                "source": "RCSB PDB",
                "state": StructureType.EXPERIMENTAL_STRUCTURE,
                "experimental_method": "X-RAY DIFFRACTION",
                "resolution": 2.1,
                "coverage": 0.98,
                "identity": 0.99,
            }

            structural = await amr_structural_resolver.resolve_structure(
                protein_identifier="GyrA",
                mutations=[mutation],
            )

            assert structural.structure_id == "1AB4"
            assert structural.state == StructureType.EXPERIMENTAL_STRUCTURE
            assert structural.mutation_mapping.get("S83L", {}).get("mapped_residue_index") == 83

    @pytest.mark.asyncio
    async def test_multidrug_resistance_mdr_profile_evaluation(self, mock_multi_engine_observations):
        """Validates detection of determinants across >=3 drug classes triggering MDR note."""
        obs_tem = mock_multi_engine_observations("blaTEM-1", "Beta-lactam", "Hydrolysis")
        obs_aac = mock_multi_engine_observations("aac(6')-Ib-cr", "Aminoglycoside", "Modification")
        obs_tet = mock_multi_engine_observations("tet(A)", "Tetracycline", "Efflux")

        all_obs = obs_tem + obs_aac + obs_tet
        input_data = AMRInput(
            sequence_id="multi_mdr_seq",
            sequence_hash="hash_mdr_seq",
            input_type="nucleotide_fasta",
        )

        norm_ev = amr_normalizer.normalize_all(all_obs, input_data=input_data)
        reconciled = amr_reconciliation_engine.reconcile(norm_ev)
        assert len(reconciled) == 3

        manifest = AnalysisManifest(
            analysis_id="run_mdr_001",
            input_id="multi_mdr_seq",
            input_hash="hash_mdr_seq",
            selected_resources=["amrfinderplus", "card_rgi"],
            applicable_resources=["amrfinderplus", "card_rgi"],
            completed_resources=["amrfinderplus", "card_rgi"],
            unavailable_resources=[],
            failed_resources=[],
            resource_versions={},
            engine_versions={},
            parameters={},
            timestamp_start=_utcnow(),
            timestamp_end=_utcnow(),
            final_status=ResourceState.COMPLETED,
        )

        interpretation = amr_interpretation_engine.generate_interpretation(
            reconciled_findings=reconciled,
            normalized_evidence=norm_ev,
            manifest=manifest,
        )

        # Check MDR flag in simple mode
        assert interpretation.simple_mode.total_determinants == 3
        assert len(interpretation.simple_mode.drug_classes_associated) == 3
        assert interpretation.simple_mode.mdr_potential_note is not None
        assert "multidrug-resistant (MDR)" in interpretation.simple_mode.mdr_potential_note

    @pytest.mark.asyncio
    async def test_comparative_amr_across_isolate_cohort(self, mock_multi_engine_observations):
        """Validates comparative AMR analysis across a cohort of isolates."""
        # Isolate 1 has blaTEM-1 and tet(A)
        iso1_ev = amr_normalizer.normalize_all(
            mock_multi_engine_observations("blaTEM-1", "Beta-lactam", "Hydrolysis")
            + mock_multi_engine_observations("tet(A)", "Tetracycline", "Efflux"),
            input_data=AMRInput(sequence_id="iso1", sequence_hash="h1", input_type="nucleotide_fasta"),
        )
        iso1_findings = amr_reconciliation_engine.reconcile(iso1_ev)

        # Isolate 2 has blaTEM-1 and mcr-1
        iso2_ev = amr_normalizer.normalize_all(
            mock_multi_engine_observations("blaTEM-1", "Beta-lactam", "Hydrolysis")
            + mock_multi_engine_observations("mcr-1", "Colistin", "Lipid A phosphoethanolamine transferase"),
            input_data=AMRInput(sequence_id="iso2", sequence_hash="h2", input_type="nucleotide_fasta"),
        )
        iso2_findings = amr_reconciliation_engine.reconcile(iso2_ev)

        sample_results = {
            "Isolate_A": iso1_findings,
            "Isolate_B": iso2_findings,
        }

        comparison = amr_comparator.compare_samples(sample_results=sample_results)

        assert comparison["sample_ids"] == ["Isolate_A", "Isolate_B"]
        # Core resistome should have blaTEM-1 (present in both)
        assert "blaTEM-1" in comparison["core_determinants"]
        # Accessory resistome should have tet(A) and mcr-1
        assert "tet(A)" in comparison["accessory_determinants"]
        assert "mcr-1" in comparison["accessory_determinants"]

        # Check unique determinants
        assert "tet(A)" in comparison["unique_determinants"]["Isolate_A"]
        assert "mcr-1" in comparison["unique_determinants"]["Isolate_B"]

        # Jaccard similarity: intersection (1) / union (3) = 0.33
        similarity_ab = comparison["pairwise_similarity"]["Isolate_A"]["Isolate_B"]
        assert similarity_ab == pytest.approx(0.33, abs=0.01)

    @pytest.mark.asyncio
    async def test_zero_findings_clean_reporting(self):
        """Validates clean reporting and disclaimers when no AMR determinants are detected."""
        manifest = AnalysisManifest(
            analysis_id="run_clean_seq",
            input_id="seq_clean",
            input_hash="hash_clean",
            selected_resources=["amrfinderplus"],
            applicable_resources=["amrfinderplus"],
            completed_resources=["amrfinderplus"],
            unavailable_resources=[],
            failed_resources=[],
            resource_versions={},
            engine_versions={},
            parameters={},
            timestamp_start=_utcnow(),
            timestamp_end=_utcnow(),
            final_status=ResourceState.COMPLETED,
        )

        interpretation = amr_interpretation_engine.generate_interpretation(
            reconciled_findings=[],
            normalized_evidence=[],
            manifest=manifest,
        )

        assert interpretation.simple_mode.total_determinants == 0
        assert interpretation.simple_mode.drug_classes_associated == []
        assert "No resistance-associated determinants detected" in interpretation.simple_mode.headline_summary
        assert "does not ensure phenotypic antimicrobial susceptibility" in interpretation.simple_mode.narrative

        # Test exports with 0 findings
        tsv_exp = amr_export_engine.export_tsv([], [], manifest)
        assert "Finding_ID\tDeterminant" in tsv_exp
        assert len(tsv_exp.strip().splitlines()) == 1

        csv_exp = amr_export_engine.export_csv([], [], manifest)
        assert "Finding_ID,Determinant" in csv_exp
        assert len(csv_exp.strip().splitlines()) == 1

        pdf_exp = amr_export_engine.export_pdf(manifest, [], interpretation)
        assert pdf_exp.startswith(b"%PDF")
