"""
Focused regression tests for AMR reporting consistency (amr_run_9cfc6693 review):
  1. ORGANISM_REQUIRED mutation status wording across PDF, JSON, ZIP, and API interpretation.
  2. tet(C) CDS coordinate tie-breaking (86..1276 with stop codon vs 86..1273 single-source AMRFinderPlus).
  3. blaTEM canonical gene-level agreement vs source-specific blaTEM-1A allele annotation.
  4. Single-representative alignment metrics consistency (no spliced maxima across distinct HSPs).
"""

from __future__ import annotations

import base64
import io
import json
import re
import zipfile
import zlib

from app.bio.amr.exporter import amr_export_engine
from app.bio.amr.interpretation import amr_interpretation_engine
from app.bio.amr.normalization import amr_normalizer
from app.bio.amr.reconciliation import AMRReconciliationEngine
from app.models_amr import (
    AMRInput,
    AMRProvenance,
    AnalysisManifest,
    RawSourceObservation,
    ResourceState,
    SourceEvidenceStatus,
)


def _extract_pdf_text(pdf_bytes: bytes) -> str:
    chunks = []
    for m in re.finditer(rb"stream[\r\n]+(.*?)endstream", pdf_bytes, flags=re.DOTALL):
        raw = m.group(1).strip()
        if raw.endswith(b"~>"):
            try:
                if not raw.startswith(b"<~"):
                    raw = b"<~" + raw
                raw = base64.a85decode(raw, adobe=True, ignorechars=b" \t\r\n")
            except Exception:
                pass
        try:
            chunks.append(zlib.decompress(raw).decode("latin-1", errors="ignore"))
        except Exception:
            chunks.append(raw.decode("latin-1", errors="ignore"))
    return "\n".join(chunks)


def _inp(contig: str = "J01749.1") -> AMRInput:
    return AMRInput(sequence_id=contig, sequence_hash="pbr322_hash", input_type="nucleotide_fasta", contig=contig)


def _prov(resource: str, db_ver: str = "1.0") -> AMRProvenance:
    return AMRProvenance(
        source_resource=resource,
        engine="blastn" if resource == "megares" else resource,
        engine_version="1.0.0",
        database=f"{resource}_db",
        database_version=db_ver,
    )


def test_mutation_status_organism_required_never_prints_no_mutations_detected():
    """Case 1: ORGANISM_REQUIRED + pointfinder_screen_run=False never claims 'No resistance-associated point mutations detected.'"""
    manifest = AnalysisManifest(
        analysis_id="amr_run_mut_check",
        input_id="J01749.1",
        input_hash="abc123",
        input_sequence_length=4361,
        selected_resources=["amrfinderplus", "card_rgi", "resfinder", "megares"],
        completed_resources=["amrfinderplus", "card_rgi", "resfinder", "megares"],
        final_status=ResourceState.COMPLETED,
        mutation_screen_status="ORGANISM_REQUIRED",
        mutation_screen_details={
            "status": "ORGANISM_REQUIRED",
            "organism_supplied": None,
            "pointfinder_screen_run": False,
            "amrfinder_point_screen_run": False,
            "mutations_detected_count": 0,
        },
    )

    interp = amr_interpretation_engine.generate_interpretation([], [], manifest=manifest)
    assert interp.simple_mode.mutation_screening_status == "ORGANISM_REQUIRED"
    assert "not performed" in (interp.simple_mode.mutation_screening_summary or "").lower()
    assert "organism" in (interp.simple_mode.mutation_screening_summary or "").lower()
    assert "no resistance-associated point mutations detected" not in interp.simple_mode.narrative.lower()
    assert "screened point mutations" not in interp.simple_mode.narrative.lower()
    assert interp.advanced_mode.mutation_screening_status == "ORGANISM_REQUIRED"
    assert "not performed" in (interp.advanced_mode.mutation_screening_summary or "").lower()

    json_str = amr_export_engine.export_json(manifest, [], [], [], interpretation=interp)
    json_data = json.loads(json_str)
    assert json_data["mutation_screening_status"] == "ORGANISM_REQUIRED"
    assert "not performed" in json_data["mutation_screening_summary"].lower()

    pdf_bytes = amr_export_engine.export_pdf(manifest, [], interpretation=interp, normalized_evidence=[], raw_observations=[])
    pdf_txt = _extract_pdf_text(pdf_bytes)
    assert "No resistance-associated point mutations detected" not in pdf_txt
    assert "Organism-specific mutation screening was not performed" in pdf_txt

    zip_bytes = amr_export_engine.export_zip("amr_run_mut_check", manifest, [], [], [], interpretation=interp)
    with zipfile.ZipFile(io.BytesIO(zip_bytes), "r") as zf:
        mut_sec = json.loads(zf.read("AMR_Analysis_Export/sections/mutations.json"))
    assert mut_sec["status"] == "organism_required"
    assert mut_sec["execution_status"] == "ORGANISM_REQUIRED"
    assert "not performed" in mut_sec["summary"].lower()
    assert "no resistance-associated point mutations detected" not in mut_sec["summary"].lower()

    # Contrast: when organism-specific screening genuinely completed with 0 hits, negative wording IS appropriate
    manifest_done = manifest.model_copy(
        update={
            "mutation_screen_status": "COMPLETED_NO_HITS",
            "mutation_screen_details": {
                "status": "COMPLETED_NO_HITS",
                "organism_supplied": "Escherichia coli",
                "pointfinder_screen_run": True,
                "amrfinder_point_screen_run": True,
                "mutations_detected_count": 0,
            },
        }
    )
    interp_done = amr_interpretation_engine.generate_interpretation([], [], manifest=manifest_done)
    assert "no resistance-associated point mutations detected" in (interp_done.simple_mode.mutation_screening_summary or "").lower()


def test_tetc_coordinates_include_stop_codon_when_supported_by_cds_evidence_but_never_blindly_extend():
    """Case 2: Full-CDS 86..1276 wins tie over stop-excluded AMRFinderPlus 86..1273; standalone AMRFinderPlus is NOT blindly extended."""
    inp = _inp("J01749.1")
    ev_amrf = amr_normalizer.normalize_amrfinder(
        RawSourceObservation(
            observation_id="o_tetc_amrf",
            resource="amrfinderplus",
            raw_data={
                "Element symbol": "tet(C)",
                "Type": "AMR",
                "Subtype": "AMR",
                "Scope": "core",
                "Class": "TETRACYCLINE",
                "Method": "EXACTX",
                "Contig id": "J01749.1",
                "Start": "86",
                "Stop": "1273",
                "Strand": "+",
                "% Identity to reference": "100.0",
                "% Coverage of reference": "100.0",
                "Accession of closest sequence": "WP_010891057.1",
            },
            provenance=_prov("amrfinderplus"),
            status=SourceEvidenceStatus.REPORTED,
        ),
        inp,
    )
    ev_rf = amr_normalizer.normalize_resfinder(
        RawSourceObservation(
            observation_id="o_tetc_rf",
            resource="resfinder",
            raw_data={
                "name": "tet(C)",
                "identity": 100.0,
                "coverage": 100.0,
                "query_id": "J01749.1",
                "query_start_pos": 86,
                "query_end_pos": 1276,
                "phenotypes": ["tetracycline"],
                "ref_id": "tet(C)_3_AF055345",
            },
            provenance=_prov("resfinder"),
            status=SourceEvidenceStatus.REPORTED,
        ),
        inp,
    )
    ev_card = amr_normalizer.normalize_card_rgi(
        RawSourceObservation(
            observation_id="o_tetc_card",
            resource="card_rgi",
            raw_data={
                "ARO_name": "tet(C)",
                "ARO_accession": "3000167",
                "model_type": "protein homolog model",
                "type_match": "Strict",
                "perc_identity": 99.75,
                "percentage_length": 100.0,
                "orf_start": 86,
                "orf_end": 1276,
                "orf_strand": "+",
                "orf_from": "J01749.1",
            },
            provenance=_prov("card_rgi"),
            status=SourceEvidenceStatus.REPORTED,
        ),
        inp,
    )

    # Multi-resource with ResFinder + CARD full-CDS evidence -> 86..1276 (+)
    merged = AMRReconciliationEngine().reconcile([ev_amrf, ev_rf, ev_card])
    assert len(merged) == 1
    assert merged[0].genomic_locus.start == 86
    assert merged[0].genomic_locus.end == 1276
    assert merged[0].genomic_locus.strand == "+"

    # Single-source AMRFinderPlus only -> must keep exact reported 86..1273 (no blind +3 extension)
    solo = AMRReconciliationEngine().reconcile([ev_amrf])
    assert len(solo) == 1
    assert solo[0].genomic_locus.start == 86
    assert solo[0].genomic_locus.end == 1273


def test_blatem_canonical_vs_source_allele_and_representative_alignment_metrics_consistency():
    """
    Cases 3 & 4:
      - Canonical blaTEM-1 preserved alongside ResFinder blaTEM-1A without claiming unanimous allele agreement.
      - Displayed identity, ref coverage, query coverage, accession, and confidence_reason refer to the SAME representative alignment.
    """
    inp = _inp("J01749.1")
    evs = [
        amr_normalizer.normalize_amrfinder(
            RawSourceObservation(
                observation_id="o_tem_amrf",
                resource="amrfinderplus",
                raw_data={
                    "Element symbol": "blaTEM-1",
                    "Type": "AMR",
                    "Subtype": "AMR",
                    "Scope": "core",
                    "Class": "BETA-LACTAM",
                    "Method": "ALLELEX",
                    "Contig id": "J01749.1",
                    "Start": "3296",
                    "Stop": "4153",
                    "Strand": "-",
                    "% Identity to reference": "100.0",
                    "% Coverage of reference": "100.0",
                    "Accession of closest sequence": "WP_000027057.1",
                },
                provenance=_prov("amrfinderplus"),
                status=SourceEvidenceStatus.REPORTED,
            ),
            inp,
        ),
        amr_normalizer.normalize_card_rgi(
            RawSourceObservation(
                observation_id="o_tem_card",
                resource="card_rgi",
                raw_data={
                    "ARO_name": "TEM-1",
                    "ARO_accession": "3000873",
                    "model_type": "protein homolog model",
                    "type_match": "Perfect",
                    "perc_identity": 100.0,
                    "percentage_length": 100.0,
                    "bit_score": 591.267,
                    "orf_start": 3293,
                    "orf_end": 4153,
                    "orf_strand": "-",
                    "orf_from": "J01749.1",
                },
                provenance=_prov("card_rgi"),
                status=SourceEvidenceStatus.REPORTED,
            ),
            inp,
        ),
        amr_normalizer.normalize_resfinder(
            RawSourceObservation(
                observation_id="o_tem_rf",
                resource="resfinder",
                raw_data={
                    "name": "blaTEM-1A",
                    "identity": 100.0,
                    "coverage": 100.0,
                    "query_id": "J01749.1",
                    "query_start_pos": 3293,
                    "query_end_pos": 4153,
                    "phenotypes": ["ampicillin"],
                    "ref_id": "blaTEM-1A_1_HM749966",
                },
                provenance=_prov("resfinder"),
                status=SourceEvidenceStatus.REPORTED,
            ),
            inp,
        ),
        # Partial high-bitscore MEGARes hit (99.586% id, 86.84% rcov, bitscore 2204)
        amr_normalizer.normalize_megares(
            RawSourceObservation(
                observation_id="o_tem_meg_partial",
                resource="megares",
                raw_data={
                    "qseqid": "J01749.1",
                    "sseqid": "MEG_6909|Drugs|betalactams|Class_A_betalactamases|TEM",
                    "pident": "99.586",
                    "length": "1208",
                    "mismatch": "5",
                    "gapopen": "0",
                    "qstart": "4361",
                    "qend": "3154",
                    "sstart": "1",
                    "send": "1208",
                    "qlen": "4361",
                    "slen": "1391",
                    "qcovhsp": "28.0",
                    "evalue": "0.0",
                    "bitscore": "2204.0",
                },
                provenance=_prov("megares"),
                status=SourceEvidenceStatus.REPORTED,
            ),
            inp,
        ),
    ]

    findings = AMRReconciliationEngine().reconcile(evs)
    assert len(findings) == 1
    f = findings[0]
    ls = f.locus_summary
    assert ls is not None

    # Case 3: Canonical blaTEM-1 preserved + ResFinder blaTEM-1A preserved; gene-level != exact allele agreement
    assert f.canonical_determinant == "blaTEM-1"
    assert f.primary_determinant == "blaTEM-1"
    assert ls.database_annotations["resfinder"]["determinant"] == "blaTEM-1A"
    assert ls.source_allele_annotations["resfinder"] == "blaTEM-1A"
    assert ls.source_allele_annotations["amrfinderplus"] == "blaTEM-1"
    assert ls.canonical_gene_agreement is True
    assert ls.exact_allele_agreement is False
    assert ls.agreement_level == "CANONICAL_GENE_AGREEMENT"
    assert "not unanimous" in (ls.agreement_summary or "").lower()

    # Case 4: Representative alignment is a coherent 100%/100% alignment, NEVER MEG_6909 with spliced 100%/100%
    assert ls.representative_accession != "MEG_6909"
    assert ls.best_identity == 100.0
    assert ls.best_reference_coverage == 100.0
    assert "100.0%" in (ls.confidence_reason or "")
    assert "86.84%" not in (ls.confidence_reason or "")

    # Also test two distinct MEGARes HSPs where HSP A has higher identity (99.5% / 85.0% rcov)
    # and HSP B has higher coverage (95.0% / 98.0% rcov) — metrics must come from ONE alignment, never (99.5%, 98.0%)!
    hsp_a = amr_normalizer.normalize_megares(
        RawSourceObservation(
            observation_id="o_hsp_a",
            resource="megares",
            raw_data={
                "qseqid": "J01749.1",
                "sseqid": "MEG_A|Drugs|betalactams|Class_A_betalactamases|TEM",
                "pident": "99.5",
                "length": "850",
                "qstart": "3293",
                "qend": "4142",
                "sstart": "1",
                "send": "850",
                "qlen": "4361",
                "slen": "1000",
                "qcovhsp": "19.5",
                "evalue": "0.0",
                "bitscore": "1550.0",
            },
            provenance=_prov("megares"),
            status=SourceEvidenceStatus.REPORTED,
        ),
        inp,
    )
    hsp_b = amr_normalizer.normalize_megares(
        RawSourceObservation(
            observation_id="o_hsp_b",
            resource="megares",
            raw_data={
                "qseqid": "J01749.1",
                "sseqid": "MEG_B|Drugs|betalactams|Class_A_betalactamases|TEM",
                "pident": "95.0",
                "length": "980",
                "qstart": "3293",
                "qend": "4272",
                "sstart": "1",
                "send": "980",
                "qlen": "4361",
                "slen": "1000",
                "qcovhsp": "22.5",
                "evalue": "0.0",
                "bitscore": "1400.0",
            },
            provenance=_prov("megares"),
            status=SourceEvidenceStatus.REPORTED,
        ),
        inp,
    )
    two_hsp = AMRReconciliationEngine().reconcile([hsp_a, hsp_b])
    assert len(two_hsp) == 1
    ls2 = two_hsp[0].locus_summary
    assert ls2 is not None
    # HSP B is FULL (98.0% rcov >= 90%), so HSP B is representative -> BOTH identity (95.0%) AND rcov (98.0%) come from MEG_B!
    assert ls2.representative_accession == "MEG_B"
    assert ls2.best_identity == 95.0
    assert ls2.best_reference_coverage == 98.0
    assert ls2.best_query_coverage == 22.5
    assert "95.0%" in (ls2.confidence_reason or "") and "98.0%" in (ls2.confidence_reason or "")
