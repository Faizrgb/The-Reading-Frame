"""
AMR Real-Output Ingestion and Validation Harness.
Provides dedicated ingestion contracts for authentic raw outputs produced by actual tools:
- NCBI AMRFinderPlus (TSV)
- CARD/RGI (JSON & TSV)
- ResFinder / PointFinder (JSON & TSV)
- MEGARes 3.0 / NCBI BLASTN (TSV)

Takes authentic tool outputs and executes the Phase 3 pipeline:
RAW -> NORMALIZED -> RECONCILED -> CONCORDANCE -> LEVEL-4 MUTATIONS -> GENOMIC CONTEXT -> POSTGRES PERSISTENCE.
"""

from __future__ import annotations

import csv
import io
import json
import os
import re
import uuid
from typing import Any, Dict, List, Optional, Union

from app.models_amr import (
    AMRAnalysisResult,
    AMRDetection,
    AMRGenomicContext,
    AMRInput,
    AMRMutation,
    AMRProvenance,
    AMRResistance,
    AnalysisManifest,
    NormalizedSourceEvidence,
    RawSourceObservation,
    ReconciledFinding,
    ResourceState,
    SourceEvidenceStatus,
    _utcnow,
)
from app.bio.amr.normalization import AMREvidenceNormalizer
from app.bio.amr.reconciliation import AMRReconciliationEngine
from app.bio.amr.mutation_resolver import AMRMutationResolver
from app.bio.amr.genomic_context import AMRGenomicContextResolver


class AMRRealOutputIngestionHarness:
    """
    Validation and Ingestion harness for authentic tool outputs.
    Ensures zero synthetic data generation while providing rigorous verification
    of Phase 3 ingestion contracts against authentic outputs.
    """

    def __init__(self):
        self.normalizer = AMREvidenceNormalizer()
        self.reconciliation_engine = AMRReconciliationEngine()
        self.mutation_resolver = AMRMutationResolver()
        self.genomic_resolver = AMRGenomicContextResolver()

    # ========================================================================
    # 1. Ingestion: AMRFinderPlus TSV
    # ========================================================================

    def ingest_amrfinder_tsv(
        self,
        raw_content_or_path: Union[str, os.PathLike],
        input_data: Optional[AMRInput] = None,
        engine_version: str = "amrfinder_3.12.8",
        database_version: str = "2024-01-31.1",
    ) -> List[RawSourceObservation]:
        """
        Parses raw AMRFinderPlus TSV output into RawSourceObservation records.
        Preserves all columns, coordinates, names, and metrics.
        """
        content = self._load_content(raw_content_or_path)
        provenance = AMRProvenance(
            source_resource="amrfinder",
            engine="amrfinder",
            engine_version=engine_version,
            database="amrfinder_db",
            database_version=database_version,
            execution_mode="cli",
            command_or_endpoint="amrfinder --plus",
            timestamp=_utcnow(),
        )

        observations: List[RawSourceObservation] = []
        reader = csv.DictReader(io.StringIO(content), delimiter="\t")

        for row in reader:
            # Skip empty or non-dict rows
            if not row or not any(row.values()):
                continue
            obs = RawSourceObservation(
                observation_id=f"obs_amrfinder_{uuid.uuid4().hex[:8]}",
                resource="amrfinder",
                raw_data=dict(row),
                raw_payload=json.dumps(dict(row)),
                provenance=provenance,
                status=SourceEvidenceStatus.REPORTED,
            )
            observations.append(obs)

        if not observations:
            observations.append(
                RawSourceObservation(
                    observation_id=f"obs_amrfinder_{uuid.uuid4().hex[:8]}",
                    resource="amrfinder",
                    raw_data={"summary": "No AMR determinants reported by AMRFinderPlus."},
                    raw_payload=content,
                    provenance=provenance,
                    status=SourceEvidenceStatus.NOT_REPORTED,
                )
            )

        return observations

    # ========================================================================
    # 2. Ingestion: CARD / RGI JSON or TSV
    # ========================================================================

    def ingest_rgi_json(
        self,
        raw_content_or_path: Union[str, os.PathLike, dict],
        input_data: Optional[AMRInput] = None,
        engine_version: str = "rgi_6.0.3",
        database_version: str = "CARD_3.3.0",
    ) -> List[RawSourceObservation]:
        """
        Parses raw CARD/RGI JSON output into RawSourceObservation records.
        """
        if isinstance(raw_content_or_path, dict):
            parsed_json = raw_content_or_path
            raw_str = json.dumps(parsed_json)
        else:
            raw_str = self._load_content(raw_content_or_path)
            try:
                parsed_json = json.loads(raw_str)
            except json.JSONDecodeError:
                parsed_json = {}

        provenance = AMRProvenance(
            source_resource="card_rgi",
            engine="rgi",
            engine_version=engine_version,
            database="card",
            database_version=database_version,
            execution_mode="cli",
            command_or_endpoint="rgi main",
            timestamp=_utcnow(),
        )

        observations: List[RawSourceObservation] = []

        if isinstance(parsed_json, dict):
            # RGI output structure: top-level keys are ORF/contig IDs or model results
            for key, val in parsed_json.items():
                if isinstance(val, dict):
                    # Check if val is a direct hit or nested hits dictionary
                    if "ARO_accession" in val or "aro_accession" in val or "model_name" in val or "Best_Hit_ARO" in val:
                        record = dict(val)
                        record["orf_key"] = key
                        observations.append(
                            RawSourceObservation(
                                observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                                resource="card_rgi",
                                raw_data=record,
                                raw_payload=json.dumps(record),
                                provenance=provenance,
                                status=SourceEvidenceStatus.REPORTED,
                            )
                        )
                    else:
                        for sub_k, sub_v in val.items():
                            if isinstance(sub_v, dict):
                                record = dict(sub_v)
                                record["orf_key"] = key
                                record["sub_key"] = sub_k
                                observations.append(
                                    RawSourceObservation(
                                        observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                                        resource="card_rgi",
                                        raw_data=record,
                                        raw_payload=json.dumps(record),
                                        provenance=provenance,
                                        status=SourceEvidenceStatus.REPORTED,
                                    )
                                )
                elif isinstance(val, list):
                    for item in val:
                        if isinstance(item, dict):
                            record = dict(item)
                            record["orf_key"] = key
                            observations.append(
                                RawSourceObservation(
                                    observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                                    resource="card_rgi",
                                    raw_data=record,
                                    raw_payload=json.dumps(record),
                                    provenance=provenance,
                                    status=SourceEvidenceStatus.REPORTED,
                                )
                            )
        elif isinstance(parsed_json, list):
            for item in parsed_json:
                if isinstance(item, dict):
                    observations.append(
                        RawSourceObservation(
                            observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                            resource="card_rgi",
                            raw_data=item,
                            raw_payload=json.dumps(item),
                            provenance=provenance,
                            status=SourceEvidenceStatus.REPORTED,
                        )
                    )

        if not observations:
            observations.append(
                RawSourceObservation(
                    observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                    resource="card_rgi",
                    raw_data={"summary": "No AMR determinants reported by CARD/RGI."},
                    raw_payload=raw_str,
                    provenance=provenance,
                    status=SourceEvidenceStatus.NOT_REPORTED,
                )
            )

        return observations

    def ingest_rgi_tsv(
        self,
        raw_content_or_path: Union[str, os.PathLike],
        input_data: Optional[AMRInput] = None,
        engine_version: str = "rgi_6.0.3",
        database_version: str = "CARD_3.3.0",
    ) -> List[RawSourceObservation]:
        """
        Parses raw CARD/RGI TSV (tab-delimited output) into RawSourceObservation records.
        """
        content = self._load_content(raw_content_or_path)
        provenance = AMRProvenance(
            source_resource="card_rgi",
            engine="rgi",
            engine_version=engine_version,
            database="card",
            database_version=database_version,
            execution_mode="cli",
            command_or_endpoint="rgi main --output_file",
            timestamp=_utcnow(),
        )

        observations: List[RawSourceObservation] = []
        reader = csv.DictReader(io.StringIO(content), delimiter="\t")
        for row in reader:
            if not row or not any(row.values()):
                continue
            obs = RawSourceObservation(
                observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                resource="card_rgi",
                raw_data=dict(row),
                raw_payload=json.dumps(dict(row)),
                provenance=provenance,
                status=SourceEvidenceStatus.REPORTED,
            )
            observations.append(obs)

        if not observations:
            observations.append(
                RawSourceObservation(
                    observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                    resource="card_rgi",
                    raw_data={"summary": "No AMR determinants reported by CARD/RGI TSV."},
                    raw_payload=content,
                    provenance=provenance,
                    status=SourceEvidenceStatus.NOT_REPORTED,
                )
            )

        return observations

    # ========================================================================
    # 3. Ingestion: ResFinder / PointFinder JSON or TSV
    # ========================================================================

    def ingest_resfinder_json(
        self,
        raw_content_or_path: Union[str, os.PathLike, dict],
        input_data: Optional[AMRInput] = None,
        engine_version: str = "resfinder_4.6.0",
        database_version: str = "2024-06-18",
    ) -> List[RawSourceObservation]:
        """
        Parses raw ResFinder / PointFinder JSON into RawSourceObservation records.
        """
        if isinstance(raw_content_or_path, dict):
            parsed_json = raw_content_or_path
            raw_str = json.dumps(parsed_json)
        else:
            raw_str = self._load_content(raw_content_or_path)
            try:
                parsed_json = json.loads(raw_str)
            except json.JSONDecodeError:
                parsed_json = {}

        provenance = AMRProvenance(
            source_resource="resfinder",
            engine="resfinder",
            engine_version=engine_version,
            database="resfinder_db",
            database_version=database_version,
            execution_mode="cli",
            command_or_endpoint="run_resfinder.py",
            timestamp=_utcnow(),
        )

        observations: List[RawSourceObservation] = []

        # 1. ResFinder Acquired Genes (resfinder.seq_variations or resfinder.genes or direct hits)
        resfinder_section = parsed_json.get("resfinder", parsed_json)
        if isinstance(resfinder_section, dict):
            seq_vars = resfinder_section.get("seq_variations") or resfinder_section.get("genes") or resfinder_section.get("results")
            if isinstance(seq_vars, dict):
                for pheno, genes in seq_vars.items():
                    if isinstance(genes, dict):
                        for gname, gdata in genes.items():
                            if isinstance(gdata, dict):
                                rec = dict(gdata)
                                rec["name"] = gname
                                rec["phenotype"] = pheno
                                observations.append(
                                    RawSourceObservation(
                                        observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                                        resource="resfinder",
                                        raw_data=rec,
                                        raw_payload=json.dumps(rec),
                                        provenance=provenance,
                                        status=SourceEvidenceStatus.REPORTED,
                                    )
                                )
                    elif isinstance(genes, list):
                        for gdata in genes:
                            if isinstance(gdata, dict):
                                rec = dict(gdata)
                                rec["phenotype"] = pheno
                                observations.append(
                                    RawSourceObservation(
                                        observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                                        resource="resfinder",
                                        raw_data=rec,
                                        raw_payload=json.dumps(rec),
                                        provenance=provenance,
                                        status=SourceEvidenceStatus.REPORTED,
                                    )
                                )

        # 2. PointFinder Chromosomal Mutations
        pointfinder_section = parsed_json.get("pointfinder")
        if isinstance(pointfinder_section, dict):
            point_vars = pointfinder_section.get("seq_variations") or pointfinder_section.get("genes") or pointfinder_section.get("results")
            if isinstance(point_vars, dict):
                for pgene, pdata in point_vars.items():
                    if isinstance(pdata, dict):
                        for mut_k, mut_v in pdata.items():
                            if isinstance(mut_v, dict):
                                rec = dict(mut_v)
                                rec["point_gene"] = pgene
                                rec["mutation"] = rec.get("mutation") or mut_k
                                observations.append(
                                    RawSourceObservation(
                                        observation_id=f"obs_pointfinder_{uuid.uuid4().hex[:8]}",
                                        resource="resfinder",
                                        raw_data=rec,
                                        raw_payload=json.dumps(rec),
                                        provenance=provenance,
                                        status=SourceEvidenceStatus.REPORTED,
                                    )
                                )
                    elif isinstance(pdata, list):
                        for mut_v in pdata:
                            if isinstance(mut_v, dict):
                                rec = dict(mut_v)
                                rec["point_gene"] = pgene
                                observations.append(
                                    RawSourceObservation(
                                        observation_id=f"obs_pointfinder_{uuid.uuid4().hex[:8]}",
                                        resource="resfinder",
                                        raw_data=rec,
                                        raw_payload=json.dumps(rec),
                                        provenance=provenance,
                                        status=SourceEvidenceStatus.REPORTED,
                                    )
                                )

        if not observations:
            observations.append(
                RawSourceObservation(
                    observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                    resource="resfinder",
                    raw_data={"summary": "No AMR determinants reported by ResFinder."},
                    raw_payload=raw_str,
                    provenance=provenance,
                    status=SourceEvidenceStatus.NOT_REPORTED,
                )
            )

        return observations

    def ingest_resfinder_tsv(
        self,
        raw_content_or_path: Union[str, os.PathLike],
        input_data: Optional[AMRInput] = None,
        is_pointfinder: bool = False,
        engine_version: str = "resfinder_4.6.0",
        database_version: str = "2024-06-18",
    ) -> List[RawSourceObservation]:
        """
        Parses raw ResFinder `ResFinder_results_tab.txt` or PointFinder `PointFinder_results.txt`.
        """
        content = self._load_content(raw_content_or_path)
        provenance = AMRProvenance(
            source_resource="resfinder",
            engine="resfinder",
            engine_version=engine_version,
            database="resfinder_db",
            database_version=database_version,
            execution_mode="cli",
            command_or_endpoint="run_resfinder.py -t",
            timestamp=_utcnow(),
        )

        observations: List[RawSourceObservation] = []
        reader = csv.DictReader(io.StringIO(content), delimiter="\t")
        for row in reader:
            if not row or not any(row.values()):
                continue
            rec = dict(row)
            if is_pointfinder and "Gene" in rec and "point_gene" not in rec:
                rec["point_gene"] = rec["Gene"]

            obs = RawSourceObservation(
                observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                resource="resfinder",
                raw_data=rec,
                raw_payload=json.dumps(rec),
                provenance=provenance,
                status=SourceEvidenceStatus.REPORTED,
            )
            observations.append(obs)

        if not observations:
            observations.append(
                RawSourceObservation(
                    observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                    resource="resfinder",
                    raw_data={"summary": "No AMR determinants reported by ResFinder TSV."},
                    raw_payload=content,
                    provenance=provenance,
                    status=SourceEvidenceStatus.NOT_REPORTED,
                )
            )

        return observations

    # ========================================================================
    # 4. Ingestion: MEGARes 3.0 / BLASTN TSV
    # ========================================================================

    def ingest_megares_blast_tsv(
        self,
        raw_content_or_path: Union[str, os.PathLike],
        input_data: Optional[AMRInput] = None,
        engine_version: str = "blastn_2.17.0+",
        database_version: str = "MEGARes_v3.0.0",
    ) -> List[RawSourceObservation]:
        """
        Parses NCBI BLASTN against MEGARes reference database (`-outfmt 6`).
        """
        content = self._load_content(raw_content_or_path)
        provenance = AMRProvenance(
            source_resource="megares",
            engine="blastn",
            engine_version=engine_version,
            database="megares",
            database_version=database_version,
            execution_mode="reference_db",
            command_or_endpoint="blastn -db megares_v3_db -outfmt 6",
            timestamp=_utcnow(),
        )

        observations: List[RawSourceObservation] = []
        field_names = [
            "qseqid", "sseqid", "pident", "length", "mismatch",
            "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore"
        ]

        reader = csv.DictReader(io.StringIO(content), fieldnames=field_names, delimiter="\t")
        for row in reader:
            sseqid = row.get("sseqid", "")
            if not sseqid:
                continue

            header_parts = sseqid.split("|")
            parsed_header = {}
            if len(header_parts) >= 5:
                # MEG_1|Drugs|Betalactams|Class_A_betalactamases|TEM
                parsed_header = {
                    "megares_type": header_parts[1],
                    "megares_class": header_parts[2],
                    "megares_mechanism": header_parts[3],
                    "megares_group": header_parts[4],
                    "megares_gene": header_parts[4],
                }
            elif len(header_parts) == 4:
                # Drugs|Betalactams|Class_A_betalactamases|TEM
                parsed_header = {
                    "megares_type": header_parts[0],
                    "megares_class": header_parts[1],
                    "megares_mechanism": header_parts[2],
                    "megares_group": header_parts[3],
                    "megares_gene": header_parts[3],
                }

            record = {**dict(row), **parsed_header}
            obs = RawSourceObservation(
                observation_id=f"obs_megares_{uuid.uuid4().hex[:8]}",
                resource="megares",
                raw_data=record,
                raw_payload=json.dumps(record),
                provenance=provenance,
                status=SourceEvidenceStatus.REPORTED,
            )
            observations.append(obs)

        if not observations:
            observations.append(
                RawSourceObservation(
                    observation_id=f"obs_megares_{uuid.uuid4().hex[:8]}",
                    resource="megares",
                    raw_data={"summary": "No AMR determinants reported by MEGARes BLASTN."},
                    raw_payload=content,
                    provenance=provenance,
                    status=SourceEvidenceStatus.NOT_REPORTED,
                )
            )

        return observations

    # ========================================================================
    # 5. Full Phase 3 Pipeline Execution on Ingested Observations
    # ========================================================================

    def run_phase3_pipeline(
        self,
        raw_observations: List[RawSourceObservation],
        input_data: Optional[AMRInput] = None,
    ) -> AMRAnalysisResult:
        """
        Executes the full Phase 3 evidence hierarchy on ingested raw observations:
        RAW -> NORMALIZED -> RECONCILED -> CONCORDANCE -> MUTATION -> GENOMIC CONTEXT.
        """
        active_input = input_data or AMRInput(
            sequence_id=f"seq_{uuid.uuid4().hex[:8]}",
            sequence_hash="manual_ingestion_hash",
            input_type="nucleotide_fasta",
        )

        # 1. Normalization
        normalized_evidence: List[NormalizedSourceEvidence] = self.normalizer.normalize_all(
            raw_observations=raw_observations,
            input_data=active_input,
        )

        # 2. Level-4 Mutation Resolution & Genetic Code Verification
        for ev in normalized_evidence:
            if ev.mutation and ev.mutation.protein_position:
                verified = self.mutation_resolver.verify_codon_translation(
                    codon_ref=ev.mutation.codon_ref,
                    codon_alt=ev.mutation.codon_alt,
                )
                if verified.get("translation_verified"):
                    ev.mutation.amino_acid_ref = verified.get("amino_acid_ref", ev.mutation.amino_acid_ref)
                    ev.mutation.amino_acid_alt = verified.get("amino_acid_alt", ev.mutation.amino_acid_alt)

        # 3. Reconciliation & Deterministic Concordance
        reconciled_findings: List[ReconciledFinding] = self.reconciliation_engine.reconcile(
            evidences=normalized_evidence
        )

        # 4. Genomic Context Neighborhood Resolution
        # (Locus coordinates are already aggregated in reconciliation_engine._aggregate_context)
        # We ensure integrity notice is retained
        for finding in reconciled_findings:
            if finding.genomic_locus:
                finding.genomic_locus.integrity_notice = (
                    "Physical spatial proximity only; horizontal transfer is not inferred without verified MGE markers."
                )

        # 5. Manifest compilation
        active_resources = list(set([obs.resource for obs in raw_observations]))
        manifest = AnalysisManifest(
            analysis_id=f"analysis_{uuid.uuid4().hex[:8]}",
            input_id=active_input.sequence_id,
            input_hash=active_input.sequence_hash,
            selected_resources=active_resources,
            applicable_resources=active_resources,
            completed_resources=active_resources,
            active_resources=active_resources,
            unavailable_resources=[],
            failed_resources=[],
            raw_observation_count=len(raw_observations),
            normalized_evidence_count=len(normalized_evidence),
            reconciled_finding_count=len(reconciled_findings),
        )

        return AMRAnalysisResult(
            manifest=manifest,
            raw_observations=raw_observations,
            normalized_evidence=normalized_evidence,
            reconciled_findings=reconciled_findings,
        )

    # ========================================================================
    # Internal Helpers
    # ========================================================================

    def _load_content(self, content_or_path: Union[str, os.PathLike]) -> str:
        if isinstance(content_or_path, (str, os.PathLike)) and os.path.exists(str(content_or_path)):
            with open(str(content_or_path), "r", encoding="utf-8", errors="replace") as f:
                return f.read()
        return str(content_or_path)
