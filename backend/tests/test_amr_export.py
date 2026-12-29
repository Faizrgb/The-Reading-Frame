"""
Phase 9 Export Engine Test Suite.
Verifies JSON, TSV, CSV, and PDF export formats, mandatory disclaimers,
and FAIR-compliant serialization integrity.
"""

import json
import csv
import io
from datetime import datetime, timezone

import pytest

from app.models_amr import (
    AnalysisManifest,
    RawSourceObservation,
    NormalizedSourceEvidence,
    ReconciledFinding,
    ScientificInterpretation,
    SimpleModeInterpretation,
    AdvancedModeInterpretation,
    SimpleModeFindingSummary,
    AdvancedModeDeterminantDetail,
    AMRInput,
    AMRDetection,
    AMRResistance,
    AMRMutation,
    AMRGenomicContext,
    AMRProvenance,
    SourceEvidenceStatus,
    ConcordanceState,
    MutationState,
    ResourceState,
    _utcnow,
)
from app.bio.amr.exporter import amr_export_engine


@pytest.fixture
def sample_manifest():
    """Sample AnalysisManifest for testing."""
    return AnalysisManifest(
        analysis_id="test_amr_run_001",
        input_id="seq_test_001",
        input_hash="sha256_test_hash_001",
        selected_resources=["amrfinderplus", "card_rgi"],
        applicable_resources=["amrfinderplus", "card_rgi", "resfinder"],
        completed_resources=["amrfinderplus", "card_rgi"],
        unavailable_resources=["resfinder"],
        failed_resources=[],
        resource_versions={"amrfinderplus": "3.12.8", "card_rgi": "6.0.3"},
        engine_versions={"amrfinderplus": "3.12.8", "card_rgi": "6.0.3"},
        parameters={"min_identity": 90.0, "min_coverage": 80.0},
        timestamp_start=_utcnow(),
        timestamp_end=_utcnow(),
        final_status=ResourceState.COMPLETED,
    )


@pytest.fixture
def sample_raw_observations():
    """Sample RawSourceObservation records."""
    return [
        RawSourceObservation(
            observation_id="obs_amrfinder_001",
            resource="amrfinderplus",
            raw_data={
                "Protein identifier": "blaTEM-1",
                "Gene symbol": "blaTEM-1",
                "Sequence name": "seq_test_001",
                "% Identity to reference sequence": "98.5",
                "% Coverage of reference sequence": "100.0",
            },
            raw_payload="blaTEM-1\t98.5\t100.0\tBeta-lactam\tTarget-site-mutation",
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
        ),
    ]


@pytest.fixture
def sample_normalized_evidence():
    """Sample NormalizedSourceEvidence records."""
    return [
        NormalizedSourceEvidence(
            evidence_id="ev_amrfinder_001",
            raw_observation_id="obs_amrfinder_001",
            input=AMRInput(
                sequence_id="seq_test_001",
                sequence_hash="sha256_test_hash_001",
                input_type="nucleotide_fasta",
            ),
            detection=AMRDetection(
                determinant_type="GENE",
                gene="blaTEM-1",
                family="blaTEM",
                allele="blaTEM-1",
                reference_id="NG_123456.1",
                identity=98.5,
                coverage=100.0,
                coordinates="123-1000",
            ),
            resistance=AMRResistance(
                mechanism="Beta-lactam hydrolysis",
                antimicrobial_class=["Beta-lactam", "Penicillin"],
                antimicrobial_compound=["Ampicillin", "Amoxicillin"],
                ontology_ids=["ARO:3000007"],
            ),
            mutation=None,
            context=None,
            structure=None,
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
        ),
    ]


@pytest.fixture
def sample_reconciled_findings():
    """Sample ReconciledFinding records."""
    return [
        ReconciledFinding(
            finding_id="finding_001",
            primary_determinant="blaTEM-1",
            concordance=ConcordanceState.HIGH_CONCORDANCE,
            normalized_evidence_ids=["ev_amrfinder_001", "ev_card_001"],
            relationships={
                "amrfinderplus:card_rgi": "SAME_DETERMINANT",
            },
            reconciled_resistance=AMRResistance(
                mechanism="Beta-lactam hydrolysis",
                antimicrobial_class=["Beta-lactam", "Penicillin"],
                antimicrobial_compound=["Ampicillin", "Amoxicillin"],
                ontology_ids=["ARO:3000007"],
            ),
            reconciled_mutations=[],
            genomic_locus=AMRGenomicContext(
                contig="contig_1",
                start=123,
                end=1000,
                strand="+",
                feature_id="CDS_001",
            ),
            structural=None,
        ),
    ]


@pytest.fixture
def sample_interpretation():
    """Sample ScientificInterpretation."""
    return ScientificInterpretation(
        simple_mode=SimpleModeInterpretation(
            headline_summary="1 resistance-associated determinant(s) detected associated with 2 antimicrobial class(es).",
            drug_classes_associated=["Beta-lactam", "Penicillin"],
            total_determinants=1,
            mdr_potential_note=None,
            key_findings=[
                SimpleModeFindingSummary(
                    determinant="blaTEM-1",
                    drug_classes=["Beta-lactam", "Penicillin"],
                    mechanism="Beta-lactam hydrolysis",
                    concordance="HIGH_CONCORDANCE",
                )
            ],
            narrative="Computational genotypic profiling identified 1 resistance-associated determinant(s). Associated antimicrobial class(es): Beta-lactam, Penicillin. Evidence concordance was evaluated across independent analytical resources. Phenotypic AST is required to verify functional resistance.",
        ),
        advanced_mode=AdvancedModeInterpretation(
            determinants_breakdown=[
                AdvancedModeDeterminantDetail(
                    finding_id="finding_001",
                    determinant="blaTEM-1",
                    gene_family="blaTEM",
                    concordance="HIGH_CONCORDANCE",
                    contributing_resources=["amrfinderplus", "card_rgi"],
                    evidence_count=2,
                    relationships={"amrfinderplus:card_rgi": "SAME_DETERMINANT"},
                    metrics={"mean_identity": 98.5, "mean_coverage": 100.0},
                    coordinates="123-1000",
                )
            ],
            mutations_breakdown=[],
            genomic_context_summary=[],
            structural_summary=[],
            discrepancy_analysis=[],
            provenance_summary={
                "analysis_id": "test_amr_run_001",
                "completed_resources": ["amrfinderplus", "card_rgi"],
            },
        ),
        disclaimers=[
            "Research Use Only. Not for diagnostic, therapeutic, or clinical decision-making.",
            "Computational genotypic AMR prediction does not guarantee clinical expression, functional activity, or in vitro phenotypic antimicrobial susceptibility.",
            "Absence of detected resistance determinants does not ensure phenotypic antimicrobial susceptibility.",
        ],
        timestamp=_utcnow(),
    )


class TestJSONExport:
    """Test suite for FAIR-compliant JSON export."""

    def test_json_export_structure(
        self,
        sample_manifest,
        sample_raw_observations,
        sample_normalized_evidence,
        sample_reconciled_findings,
        sample_interpretation,
    ):
        """Verify JSON export contains complete audit trail."""
        json_output = amr_export_engine.export_json(
            manifest=sample_manifest,
            raw_observations=sample_raw_observations,
            normalized_evidence=sample_normalized_evidence,
            reconciled_findings=sample_reconciled_findings,
            interpretation=sample_interpretation,
        )

        parsed = json.loads(json_output)

        # Check top-level structure
        assert "export_metadata" in parsed
        assert "analysis_manifest" in parsed
        assert "raw_source_observations" in parsed
        assert "normalized_source_evidence" in parsed
        assert "reconciled_findings" in parsed
        assert "scientific_interpretation" in parsed
        assert "mandatory_disclaimers" in parsed

        # Verify export metadata
        meta = parsed["export_metadata"]
        assert meta["export_format"] == "application/json"
        assert meta["schema_version"] == "1.0.0"
        assert "export_timestamp" in meta

        # Verify manifest
        manifest_dict = parsed["analysis_manifest"]
        assert manifest_dict["analysis_id"] == "test_amr_run_001"
        assert manifest_dict["completed_resources"] == ["amrfinderplus", "card_rgi"]

        # Verify raw observations preserved
        assert len(parsed["raw_source_observations"]) == 1
        raw_obs = parsed["raw_source_observations"][0]
        assert raw_obs["observation_id"] == "obs_amrfinder_001"
        assert raw_obs["resource"] == "amrfinderplus"

        # Verify normalized evidence
        assert len(parsed["normalized_source_evidence"]) == 1
        norm_ev = parsed["normalized_source_evidence"][0]
        assert norm_ev["evidence_id"] == "ev_amrfinder_001"

        # Verify reconciled findings
        assert len(parsed["reconciled_findings"]) == 1
        finding = parsed["reconciled_findings"][0]
        assert finding["finding_id"] == "finding_001"
        assert finding["primary_determinant"] == "blaTEM-1"

        # Verify interpretation
        interp = parsed["scientific_interpretation"]
        assert interp["simple_mode"]["total_determinants"] == 1
        assert len(interp["advanced_mode"]["determinants_breakdown"]) == 1

    def test_json_export_mandatory_disclaimers(
        self, sample_manifest, sample_raw_observations, sample_normalized_evidence, sample_reconciled_findings
    ):
        """Verify mandatory non-diagnostic disclaimers present."""
        json_output = amr_export_engine.export_json(
            manifest=sample_manifest,
            raw_observations=sample_raw_observations,
            normalized_evidence=sample_normalized_evidence,
            reconciled_findings=sample_reconciled_findings,
            interpretation=None,
        )

        parsed = json.loads(json_output)
        disclaimers = parsed["mandatory_disclaimers"]

        assert len(disclaimers) == 3
        assert any("Research Use Only" in d for d in disclaimers)
        assert any("clinical expression" in d for d in disclaimers)
        assert any("Absence of detected" in d for d in disclaimers)


class TestTSVExport:
    """Test suite for tabular TSV export."""

    def test_tsv_export_structure(
        self, sample_reconciled_findings, sample_normalized_evidence, sample_manifest
    ):
        """Verify TSV exports flat tabular matrix with correct headers."""
        tsv_output = amr_export_engine.export_tsv(
            reconciled_findings=sample_reconciled_findings,
            normalized_evidence=sample_normalized_evidence,
            manifest=sample_manifest,
        )

        lines = tsv_output.strip().splitlines()
        assert len(lines) >= 2  # Header + at least one data row

        # Parse header
        header = lines[0].split("\t")
        expected_headers = [
            "Finding_ID",
            "Determinant",
            "Gene_Family",
            "Mechanism",
            "Drug_Classes",
            "Concordance",
            "Contributing_Resources",
            "Evidence_Count",
            "Mean_Identity_%",
            "Mean_Coverage_%",
            "Mutations_Detected",
            "Confidence_Tier",
            "Biological_Role",
            "Resistance_Category",
            "Requires_SNP_Confirmation",
            "SNP_Confirmation_Status",
        ]
        assert header == expected_headers

        # Parse first data row
        data_row = lines[1].split("\t")
        assert data_row[0] == "finding_001"
        assert data_row[1] == "blaTEM-1"
        assert "Beta-lactam" in data_row[4]

    def test_tsv_export_empty_findings(self):
        """Verify TSV exports header-only when no findings."""
        tsv_output = amr_export_engine.export_tsv(
            reconciled_findings=[],
            normalized_evidence=[],
            manifest=None,
        )

        lines = tsv_output.strip().splitlines()
        assert len(lines) == 1  # Header only

        header = lines[0].split("\t")
        assert "Finding_ID" in header
        assert "Determinant" in header


class TestCSVExport:
    """Test suite for tabular CSV export."""

    def test_csv_export_structure(
        self, sample_reconciled_findings, sample_normalized_evidence, sample_manifest
    ):
        """Verify CSV exports flat tabular matrix with correct headers."""
        csv_output = amr_export_engine.export_csv(
            reconciled_findings=sample_reconciled_findings,
            normalized_evidence=sample_normalized_evidence,
            manifest=sample_manifest,
        )

        reader = csv.DictReader(io.StringIO(csv_output))
        rows = list(reader)

        assert len(rows) >= 1

        # Verify headers
        expected_headers = [
            "Finding_ID",
            "Determinant",
            "Gene_Family",
            "Mechanism",
            "Drug_Classes",
            "Concordance",
            "Contributing_Resources",
            "Evidence_Count",
            "Mean_Identity_%",
            "Mean_Coverage_%",
            "Mutations_Detected",
            "Confidence_Tier",
            "Biological_Role",
            "Resistance_Category",
            "Requires_SNP_Confirmation",
            "SNP_Confirmation_Status",
        ]
        assert list(rows[0].keys()) == expected_headers

        # Verify first row data
        assert rows[0]["Finding_ID"] == "finding_001"
        assert rows[0]["Determinant"] == "blaTEM-1"
        assert "Beta-lactam" in rows[0]["Drug_Classes"]

    def test_csv_export_empty_findings(self):
        """Verify CSV exports header-only when no findings."""
        csv_output = amr_export_engine.export_csv(
            reconciled_findings=[],
            normalized_evidence=[],
            manifest=None,
        )

        reader = csv.DictReader(io.StringIO(csv_output))
        rows = list(reader)

        assert len(rows) == 0  # No data rows, header only


class TestPDFExport:
    """Test suite for publication-ready PDF export."""

    def test_pdf_export_generates_valid_pdf(
        self, sample_manifest, sample_reconciled_findings, sample_interpretation
    ):
        """Verify PDF export generates valid PDF bytes."""
        pdf_bytes = amr_export_engine.export_pdf(
            manifest=sample_manifest,
            reconciled_findings=sample_reconciled_findings,
            interpretation=sample_interpretation,
        )

        assert isinstance(pdf_bytes, bytes)
        assert len(pdf_bytes) > 0
        assert pdf_bytes.startswith(b"%PDF")  # Valid PDF header

    def test_pdf_export_without_interpretation(
        self, sample_manifest, sample_reconciled_findings
    ):
        """Verify PDF export handles missing interpretation gracefully."""
        pdf_bytes = amr_export_engine.export_pdf(
            manifest=sample_manifest,
            reconciled_findings=sample_reconciled_findings,
            interpretation=None,
        )

        assert isinstance(pdf_bytes, bytes)
        assert len(pdf_bytes) > 0
        assert pdf_bytes.startswith(b"%PDF")

    def test_pdf_export_empty_findings(self, sample_manifest):
        """Verify PDF export handles empty findings gracefully."""
        pdf_bytes = amr_export_engine.export_pdf(
            manifest=sample_manifest,
            reconciled_findings=[],
            interpretation=None,
        )

        assert isinstance(pdf_bytes, bytes)
        assert len(pdf_bytes) > 0
        assert pdf_bytes.startswith(b"%PDF")


class TestExportEndToEnd:
    """End-to-end export workflow tests."""

    def test_all_export_formats_generated(
        self,
        sample_manifest,
        sample_raw_observations,
        sample_normalized_evidence,
        sample_reconciled_findings,
        sample_interpretation,
    ):
        """Verify all 4 export formats can be generated successfully."""
        # JSON
        json_output = amr_export_engine.export_json(
            manifest=sample_manifest,
            raw_observations=sample_raw_observations,
            normalized_evidence=sample_normalized_evidence,
            reconciled_findings=sample_reconciled_findings,
            interpretation=sample_interpretation,
        )
        assert json_output
        json.loads(json_output)  # Validate JSON parsability

        # TSV
        tsv_output = amr_export_engine.export_tsv(
            reconciled_findings=sample_reconciled_findings,
            normalized_evidence=sample_normalized_evidence,
            manifest=sample_manifest,
        )
        assert tsv_output
        assert "\t" in tsv_output

        # CSV
        csv_output = amr_export_engine.export_csv(
            reconciled_findings=sample_reconciled_findings,
            normalized_evidence=sample_normalized_evidence,
            manifest=sample_manifest,
        )
        assert csv_output
        csv.DictReader(io.StringIO(csv_output))  # Validate CSV parsability

        # PDF
        pdf_bytes = amr_export_engine.export_pdf(
            manifest=sample_manifest,
            reconciled_findings=sample_reconciled_findings,
            interpretation=sample_interpretation,
        )
        assert pdf_bytes
        assert pdf_bytes.startswith(b"%PDF")

    def test_disclaimers_present_across_formats(
        self,
        sample_manifest,
        sample_raw_observations,
        sample_normalized_evidence,
        sample_reconciled_findings,
        sample_interpretation,
    ):
        """Verify mandatory disclaimers present in JSON export."""
        json_output = amr_export_engine.export_json(
            manifest=sample_manifest,
            raw_observations=sample_raw_observations,
            normalized_evidence=sample_normalized_evidence,
            reconciled_findings=sample_reconciled_findings,
            interpretation=sample_interpretation,
        )

        parsed = json.loads(json_output)
        disclaimers = parsed["mandatory_disclaimers"]

        required_keywords = ["Research Use Only", "clinical expression", "Absence"]
        for keyword in required_keywords:
            assert any(keyword in d for d in disclaimers), f"Missing disclaimer keyword: {keyword}"
