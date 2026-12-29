"""
Phase 9: Multi-Format AMR Export Engine.
Generates FAIR-compliant exports across multiple formats:
  - JSON: Full audit graph with complete provenance and raw payloads
  - TSV/CSV: Flat tabular matrices for determinants, mutations, and drug classes
  - PDF: Publication-ready formatted reports with executive summaries and disclaimers
"""

from __future__ import annotations

import json
import csv
import io
import re
import zipfile
from typing import Dict, Any, List, Optional

from app.models_amr import (
    AnalysisManifest,
    RawSourceObservation,
    NormalizedSourceEvidence,
    ReconciledFinding,
    ScientificInterpretation,
    SourceEvidenceStatus,
    _utcnow,
)


class AMRExportEngine:
    """
    Multi-format export engine for AMR analysis results supporting
    FAIR data principles and publication-ready reporting.
    """

    def export_json(
        self,
        manifest: AnalysisManifest,
        raw_observations: List[RawSourceObservation],
        normalized_evidence: List[NormalizedSourceEvidence],
        reconciled_findings: List[ReconciledFinding],
        interpretation: Optional[ScientificInterpretation] = None,
        _pre_dumped: Optional[Dict[str, Any]] = None,
    ) -> str:
        """
        Exports complete AMR analysis audit trail as FAIR-compliant JSON.
        Preserves full provenance graph, raw payloads, and execution parameters.
        """
        from app.bio.amr.interpretation import format_mutation_screening_summary
        mut_count = sum(len(f.reconciled_mutations) for f in reconciled_findings)
        mut_stat, mut_sum = format_mutation_screening_summary(manifest, detected_mutation_count=mut_count)
        pre = _pre_dumped or {}
        export_payload = {
            "export_metadata": {
                "export_format": "application/json",
                "export_timestamp": _utcnow().isoformat(),
                "schema_version": "1.0.0",
                "export_purpose": "FAIR-compliant AMR analysis audit trail",
            },
            "mutation_screening_status": mut_stat,
            "mutation_screening_summary": mut_sum,
            "analysis_manifest": pre["manifest"] if "manifest" in pre else (manifest.model_dump(mode="json") if manifest else None),
            "raw_source_observations": pre["raw"] if "raw" in pre else [
                obs.model_dump(mode="json") for obs in raw_observations
            ],
            "normalized_source_evidence": pre["norm"] if "norm" in pre else [
                ev.model_dump(mode="json") for ev in normalized_evidence
            ],
            "reconciled_findings": pre["findings"] if "findings" in pre else [
                finding.model_dump(mode="json") for finding in reconciled_findings
            ],
            "scientific_interpretation": (
                pre["interpretation"] if "interpretation" in pre else (interpretation.model_dump(mode="json") if interpretation else None)
            ),
            "mandatory_disclaimers": [
                "Research Use Only. Not for diagnostic, therapeutic, or clinical decision-making.",
                "Computational genotypic AMR prediction does not guarantee clinical expression, functional activity, or in vitro phenotypic antimicrobial susceptibility.",
                "Absence of detected resistance determinants does not ensure phenotypic antimicrobial susceptibility.",
            ],
        }

        return json.dumps(export_payload, indent=2, ensure_ascii=False)

    def export_tsv(
        self,
        reconciled_findings: List[ReconciledFinding],
        normalized_evidence: List[NormalizedSourceEvidence],
        manifest: Optional[AnalysisManifest] = None,
    ) -> str:
        """
        Exports flat tabular TSV matrix of reconciled determinants with
        nomenclature, drug classes, mechanisms, concordance states, and metrics.
        """
        evidence_by_id: Dict[str, NormalizedSourceEvidence] = {
            ev.evidence_id: ev for ev in normalized_evidence
        }

        rows: List[Dict[str, Any]] = []

        for finding in reconciled_findings:
            # Aggregate metrics from contributing evidence
            identities: List[float] = []
            coverages: List[float] = []
            contributing_resources: List[str] = []

            for ev_id in finding.normalized_evidence_ids:
                ev = evidence_by_id.get(ev_id)
                if ev:
                    if ev.provenance:
                        contributing_resources.append(ev.provenance.source_resource)
                    if ev.detection:
                        if ev.detection.identity is not None:
                            identities.append(ev.detection.identity)
                        if ev.detection.coverage is not None:
                            coverages.append(ev.detection.coverage)

            mean_identity = (
                round(sum(identities) / len(identities), 2) if identities else None
            )
            mean_coverage = (
                round(sum(coverages) / len(coverages), 2) if coverages else None
            )

            res = finding.reconciled_resistance
            drug_classes_str = (
                ";".join(getattr(res, "antimicrobial_class", []))
                if res
                else ""
            )
            mechanism_str = getattr(res, "mechanism", "NOT_PROVIDED") if res else "NOT_PROVIDED"
            gene_family_str = finding.gene_family or (getattr(res, "gene_family", "") if res else "") or ""

            conc_str = (
                finding.concordance.value
                if hasattr(finding.concordance, "value")
                else str(finding.concordance)
            )
            ls = finding.locus_summary

            row = {
                "Finding_ID": finding.finding_id,
                "Determinant": finding.primary_determinant,
                "Gene_Family": gene_family_str,
                "Mechanism": mechanism_str,
                "Drug_Classes": drug_classes_str,
                "Concordance": conc_str,
                "Contributing_Resources": ";".join(sorted(set(contributing_resources))),
                "Evidence_Count": len(finding.normalized_evidence_ids),
                "Mean_Identity_%": mean_identity if mean_identity else "",
                "Mean_Coverage_%": mean_coverage if mean_coverage else "",
                "Mutations_Detected": len(finding.reconciled_mutations),
                "Confidence_Tier": finding.confidence_tier or (ls.confidence_tier if ls else "") or "",
                "Biological_Role": finding.biological_role or (ls.biological_role if ls else "") or "",
                "Resistance_Category": finding.resistance_category or (ls.resistance_category if ls else "") or "",
                "Requires_SNP_Confirmation": str(bool(finding.requires_snp_confirmation)),
                "SNP_Confirmation_Status": finding.snp_confirmation_status or (ls.snp_confirmation_status if ls else "NOT_REQUIRED") or "NOT_REQUIRED",
            }
            rows.append(row)

        if not rows:
            # Return empty TSV with header only
            headers = [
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
            return "\t".join(headers) + "\n"

        # Write TSV
        output = io.StringIO(newline="")
        writer = csv.DictWriter(output, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

        tsv_content = output.getvalue()
        output.close()

        return tsv_content

    def export_csv(
        self,
        reconciled_findings: List[ReconciledFinding],
        normalized_evidence: List[NormalizedSourceEvidence],
        manifest: Optional[AnalysisManifest] = None,
    ) -> str:
        """
        Exports flat tabular CSV matrix (identical structure to TSV, comma-delimited).
        """
        evidence_by_id: Dict[str, NormalizedSourceEvidence] = {
            ev.evidence_id: ev for ev in normalized_evidence
        }

        rows: List[Dict[str, Any]] = []

        for finding in reconciled_findings:
            identities: List[float] = []
            coverages: List[float] = []
            contributing_resources: List[str] = []

            for ev_id in finding.normalized_evidence_ids:
                ev = evidence_by_id.get(ev_id)
                if ev:
                    if ev.provenance:
                        contributing_resources.append(ev.provenance.source_resource)
                    if ev.detection:
                        if ev.detection.identity is not None:
                            identities.append(ev.detection.identity)
                        if ev.detection.coverage is not None:
                            coverages.append(ev.detection.coverage)

            mean_identity = (
                round(sum(identities) / len(identities), 2) if identities else None
            )
            mean_coverage = (
                round(sum(coverages) / len(coverages), 2) if coverages else None
            )

            res = finding.reconciled_resistance
            drug_classes_str = (
                ";".join(getattr(res, "antimicrobial_class", []))
                if res
                else ""
            )
            mechanism_str = getattr(res, "mechanism", "NOT_PROVIDED") if res else "NOT_PROVIDED"
            gene_family_str = finding.gene_family or (getattr(res, "gene_family", "") if res else "") or ""

            conc_str = (
                finding.concordance.value
                if hasattr(finding.concordance, "value")
                else str(finding.concordance)
            )
            ls = finding.locus_summary

            row = {
                "Finding_ID": finding.finding_id,
                "Determinant": finding.primary_determinant,
                "Gene_Family": gene_family_str,
                "Mechanism": mechanism_str,
                "Drug_Classes": drug_classes_str,
                "Concordance": conc_str,
                "Contributing_Resources": ";".join(sorted(set(contributing_resources))),
                "Evidence_Count": len(finding.normalized_evidence_ids),
                "Mean_Identity_%": mean_identity if mean_identity else "",
                "Mean_Coverage_%": mean_coverage if mean_coverage else "",
                "Mutations_Detected": len(finding.reconciled_mutations),
                "Confidence_Tier": finding.confidence_tier or (ls.confidence_tier if ls else "") or "",
                "Biological_Role": finding.biological_role or (ls.biological_role if ls else "") or "",
                "Resistance_Category": finding.resistance_category or (ls.resistance_category if ls else "") or "",
                "Requires_SNP_Confirmation": str(bool(finding.requires_snp_confirmation)),
                "SNP_Confirmation_Status": finding.snp_confirmation_status or (ls.snp_confirmation_status if ls else "NOT_REQUIRED") or "NOT_REQUIRED",
            }
            rows.append(row)

        if not rows:
            headers = [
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
            return ",".join(headers) + "\n"

        output = io.StringIO(newline="")
        writer = csv.DictWriter(output, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

        csv_content = output.getvalue()
        output.close()

        return csv_content

    def export_pdf(
        self,
        manifest: Optional[AnalysisManifest],
        reconciled_findings: List[ReconciledFinding],
        interpretation: Optional[ScientificInterpretation] = None,
        normalized_evidence: Optional[List[NormalizedSourceEvidence]] = None,
        raw_observations: Optional[List[RawSourceObservation]] = None,
    ) -> bytes:
        """
        Generates a publication-ready, multi-section PDF report with wrapped table cells,
        repeated headers, page numbers, database comparison, locus summaries, and disclaimers.
        """
        try:
            from reportlab.lib.pagesizes import letter, landscape
            from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
            from reportlab.lib.units import inch
            from reportlab.platypus import (
                SimpleDocTemplate,
                Paragraph,
                Spacer,
                Table,
                TableStyle,
                PageBreak,
            )
            from reportlab.lib import colors
            from reportlab.lib.enums import TA_CENTER, TA_LEFT, TA_JUSTIFY
        except ImportError:
            raise ImportError(
                "ReportLab is required for PDF export. Install with: pip install reportlab"
            )

        from xml.sax.saxutils import escape as _xml_escape

        def _p(text: Any, style_obj: ParagraphStyle) -> Paragraph:
            return Paragraph(_xml_escape(str(text if text is not None else "N/A")), style_obj)

        def _fmt_pct(val: Optional[float]) -> str:
            return f"{val:.1f}%" if val is not None else "N/A"

        analysis_id = manifest.analysis_id if manifest else "amr_report"
        buffer = io.BytesIO()
        doc = SimpleDocTemplate(
            buffer,
            pagesize=letter,
            rightMargin=0.55 * inch,
            leftMargin=0.55 * inch,
            topMargin=0.75 * inch,
            bottomMargin=0.7 * inch,
            title=f"The Reading Frame V2 - AMR Analysis Report ({analysis_id})",
            author="The Reading Frame V2",
        )

        def _draw_header_footer(canvas, doc_obj):
            canvas.saveState()
            w, h = doc_obj.pagesize
            canvas.setFont("Helvetica", 8)
            canvas.setFillColor(colors.HexColor("#475569"))
            canvas.drawString(0.55 * inch, h - 0.45 * inch, f"THE READING FRAME V2  |  AMR Analysis Report  |  {analysis_id}")
            canvas.line(0.55 * inch, h - 0.52 * inch, w - 0.55 * inch, h - 0.52 * inch)
            canvas.line(0.55 * inch, 0.52 * inch, w - 0.55 * inch, 0.52 * inch)
            canvas.drawString(0.55 * inch, 0.36 * inch, "Research Use Only — Not for diagnostic or clinical antimicrobial susceptibility testing (AST).")
            canvas.drawRightString(w - 0.55 * inch, 0.36 * inch, f"Page {doc_obj.page}")
            canvas.restoreState()

        styles = getSampleStyleSheet()
        title_style = ParagraphStyle(
            "RFTitle",
            parent=styles["Heading1"],
            fontSize=17,
            leading=21,
            textColor=colors.HexColor("#0f172a"),
            spaceAfter=6,
            alignment=TA_LEFT,
        )
        subtitle_style = ParagraphStyle(
            "RFSubtitle",
            parent=styles["Normal"],
            fontSize=10,
            textColor=colors.HexColor("#475569"),
            spaceAfter=12,
        )
        h2_style = ParagraphStyle(
            "RFH2",
            parent=styles["Heading2"],
            fontSize=12.5,
            leading=16,
            textColor=colors.HexColor("#1e3a8a"),
            spaceBefore=10,
            spaceAfter=6,
            keepWithNext=True,
        )
        body_style = ParagraphStyle(
            "RFBody",
            parent=styles["Normal"],
            fontSize=9,
            leading=12.5,
            textColor=colors.HexColor("#1e293b"),
        )
        cell_style = ParagraphStyle(
            "RFCell",
            parent=styles["Normal"],
            fontSize=7.8,
            leading=10,
            textColor=colors.HexColor("#0f172a"),
        )
        cell_hdr_style = ParagraphStyle(
            "RFCellHdr",
            parent=styles["Normal"],
            fontSize=8,
            leading=10,
            textColor=colors.white,
            fontName="Helvetica-Bold",
        )
        disclaimer_style = ParagraphStyle(
            "RFDisclaimer",
            parent=styles["Normal"],
            fontSize=8.5,
            leading=11.5,
            textColor=colors.HexColor("#991b1b"),
            backColor=colors.HexColor("#fef2f2"),
            borderColor=colors.HexColor("#dc2626"),
            borderWidth=0.75,
            borderPadding=7,
            spaceAfter=10,
            alignment=TA_JUSTIFY,
        )

        story = []
        norm_ev = normalized_evidence or []
        raw_obs = raw_observations or []

        # ── Section 1: Cover & Executive Summary ──────────────────────────────
        story.append(Paragraph("The Reading Frame V2 — Antimicrobial Resistance (AMR) Report", title_style))
        story.append(Paragraph("Computational Genotypic Resistome, Mutation & Cross-Database Comparison", subtitle_style))
        story.append(
            Paragraph(
                "<b>RESEARCH USE ONLY — NOT FOR CLINICAL OR DIAGNOSTIC USE.</b> "
                "Computational genotypic AMR predictions do not guarantee gene expression, functional activity, "
                "or <i>in vitro</i> phenotypic antimicrobial susceptibility. Absence of detected determinants does not "
                "ensure phenotypic susceptibility. Clinical decisions must rely on validated laboratory AST.",
                disclaimer_style,
            )
        )

        ts_str = manifest.timestamp_start.strftime("%Y-%m-%d %H:%M:%S UTC") if manifest and manifest.timestamp_start else "N/A"
        final_st = (
            manifest.final_status.value
            if manifest and hasattr(manifest.final_status, "value")
            else str(manifest.final_status) if manifest else "N/A"
        )
        seq_len_str = f"{manifest.input_sequence_length} bp/aa" if manifest and manifest.input_sequence_length else "Not retained"
        seq_hash_str = manifest.input_hash if manifest else "N/A"
        auth_sum = manifest.authoritative_summary if manifest else None

        meta_rows = [
            [_p("Field", cell_hdr_style), _p("Value", cell_hdr_style)],
            [_p("Analysis ID", cell_style), _p(analysis_id, cell_style)],
            [_p("Analysis Timestamp", cell_style), _p(ts_str, cell_style)],
            [_p("Sample / Sequence ID", cell_style), _p(manifest.input_id if manifest else "N/A", cell_style)],
            [_p("Sequence Length / SHA-256", cell_style), _p(f"{seq_len_str}  |  {seq_hash_str[:24]}...", cell_style)],
            [_p("Final Analysis Status", cell_style), _p(final_st, cell_style)],
            [
                _p("Authoritative Counters", cell_style),
                _p(
                    f"Raw observations: {auth_sum.total_raw_observations if auth_sum else len(raw_obs)} | "
                    f"Positive raw hits: {auth_sum.total_positive_raw_hits if auth_sum else sum(1 for o in raw_obs if o.status == SourceEvidenceStatus.REPORTED)} | "
                    f"Normalized positive evidence: {auth_sum.total_normalized_positive_evidence if auth_sum else len(norm_ev)} | "
                    f"Deduplicated loci / Reconciled findings: {auth_sum.total_reconciled_findings if auth_sum else len(reconciled_findings)}",
                    cell_style,
                ),
            ],
        ]
        meta_tbl = Table(meta_rows, colWidths=[1.75 * inch, 5.35 * inch], repeatRows=1)
        meta_tbl.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e3a8a")),
            ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cbd5e1")),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f8fafc")]),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("TOPPADDING", (0, 0), (-1, -1), 4),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
        ]))
        story.append(meta_tbl)
        story.append(Spacer(1, 0.12 * inch))

        if interpretation and interpretation.simple_mode:
            story.append(Paragraph("Executive Summary", h2_style))
            story.append(Paragraph(_xml_escape(interpretation.simple_mode.headline_summary), body_style))
            story.append(Spacer(1, 0.05 * inch))
            story.append(Paragraph(_xml_escape(interpretation.simple_mode.narrative), body_style))
            if interpretation.simple_mode.mdr_potential_note:
                story.append(Spacer(1, 0.05 * inch))
                story.append(Paragraph(f"<b>Multi-Class Note:</b> {_xml_escape(interpretation.simple_mode.mdr_potential_note)}", body_style))

        # ── Section 2: Database Execution & Comparison ────────────────────────
        story.append(Paragraph("Database Execution & Comparison", h2_style))
        db_comp = manifest.database_comparison if manifest and manifest.database_comparison else []
        if db_comp:
            db_rows = [[
                _p("Database", cell_hdr_style),
                _p("Execution Status", cell_hdr_style),
                _p("Software / DB Version", cell_hdr_style),
                _p("Raw Hits", cell_hdr_style),
                _p("Loci", cell_hdr_style),
                _p("Dets", cell_hdr_style),
                _p("Main Result / Status Reason", cell_hdr_style),
            ]]
            for dc in db_comp:
                st_val = dc.execution_status.value if hasattr(dc.execution_status, "value") else str(dc.execution_status)
                st_val_disp = st_val.replace("_", " ")
                ver_txt = f"{dc.software_version} / {dc.database_version}"
                main_res = (
                    ", ".join(dc.reported_gene_families[:4])
                    if dc.positive_hit_count > 0 and dc.reported_gene_families
                    else dc.status_reason
                )
                if len(main_res) > 180:
                    main_res = main_res[:177] + "..."
                db_rows.append([
                    _p(dc.resource, cell_style),
                    _p(st_val_disp, cell_style),
                    _p(ver_txt, cell_style),
                    _p(str(dc.positive_hit_count), cell_style),
                    _p(str(dc.deduplicated_locus_count), cell_style),
                    _p(str(dc.unique_determinant_count), cell_style),
                    _p(main_res, cell_style),
                ])
            db_tbl = Table(
                db_rows,
                colWidths=[0.85 * inch, 1.15 * inch, 1.2 * inch, 0.5 * inch, 0.45 * inch, 0.45 * inch, 2.5 * inch],
                repeatRows=1,
            )
            db_tbl.setStyle(TableStyle([
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#0f172a")),
                ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cbd5e1")),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f8fafc")]),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("TOPPADDING", (0, 0), (-1, -1), 4),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
            ]))
            story.append(db_tbl)
        else:
            story.append(Paragraph("No database comparison records available for this analysis.", body_style))

        # ── Section 3: Reconciled Findings ────────────────────────────────────
        story.append(Paragraph("Reconciled Findings (Deduplicated by Genomic Locus)", h2_style))
        if reconciled_findings:
            ev_by_id = {ev.evidence_id: ev for ev in norm_ev}
            f_rows = [[
                _p("Finding / Role / Tier", cell_hdr_style),
                _p("Mechanism & Class", cell_hdr_style),
                _p("Support & Databases", cell_hdr_style),
                _p("Identity", cell_hdr_style),
                _p("Q-Cov", cell_hdr_style),
                _p("R-Cov", cell_hdr_style),
                _p("Coordinates", cell_hdr_style),
            ]]
            for f in reconciled_findings:
                ls = f.locus_summary
                res = f.reconciled_resistance
                classes = ", ".join(getattr(res, "antimicrobial_class", []) or []) or "N/A"
                mech = getattr(res, "mechanism", "NOT_PROVIDED")
                if mech == "NOT_PROVIDED":
                    mech = "N/A"
                if len(mech) > 110:
                    mech = mech[:107] + "..."
                supp_dbs = ", ".join(f.supporting_resources) if f.supporting_resources else "N/A"
                supp_lbl = f.evidence_support or (f.concordance.value if hasattr(f.concordance, "value") else str(f.concordance))

                # Metrics from the single representative alignment in locus_summary (never spliced across HSPs)
                ident = ls.best_identity if ls else None
                qcov = ls.best_query_coverage if ls else None
                rcov = ls.best_reference_coverage if ls else None
                if ls is None and f.normalized_evidence_ids:
                    evs = [ev_by_id[eid] for eid in f.normalized_evidence_ids if eid in ev_by_id]
                    if evs:
                        rep_ev = max(
                            evs,
                            key=lambda x: (
                                x.detection.confidence_tier == "TIER_A",
                                x.detection.partial_full_state == "FULL",
                                round(
                                    x.detection.reference_coverage
                                    if x.detection.reference_coverage is not None
                                    else (x.detection.coverage or 0.0),
                                    4,
                                ),
                                round(x.detection.identity or 0.0, 4),
                                x.detection.score or 0.0,
                            ),
                        )
                        ident = rep_ev.detection.identity
                        qcov = rep_ev.detection.query_coverage
                        rcov = (
                            rep_ev.detection.reference_coverage
                            if rep_ev.detection.reference_coverage is not None
                            else rep_ev.detection.coverage
                        )

                coords = "N/A"
                if f.genomic_locus and f.genomic_locus.start is not None:
                    coords = f"{f.genomic_locus.contig or 'contig'}:{f.genomic_locus.start}..{f.genomic_locus.end} ({f.genomic_locus.strand or '+'})"

                tier_lbl = (f.confidence_tier or (ls.confidence_tier if ls else "TIER_A") or "TIER_A").replace("_", " ")
                role_lbl = (f.biological_role or (ls.biological_role if ls else "") or "").replace("_", " ").title()
                snp_note = f" [{f.snp_confirmation_status}]" if f.requires_snp_confirmation else ""
                gene_label = f"{f.primary_determinant} ({f.finding_id})\n[{tier_lbl}]{snp_note}"
                if role_lbl:
                    gene_label += f"\n{role_lbl}"
                if ls and ls.raw_reference_match_count > 1:
                    gene_label += f"\n[{ls.raw_reference_match_count} total locus evidence]"

                f_rows.append([
                    _p(gene_label, cell_style),
                    _p(f"{mech.replace('_', ' ')} | {classes}", cell_style),
                    _p(f"{supp_lbl.replace('_', ' ')} ({supp_dbs})", cell_style),
                    _p(_fmt_pct(ident), cell_style),
                    _p(_fmt_pct(qcov), cell_style),
                    _p(_fmt_pct(rcov), cell_style),
                    _p(coords, cell_style),
                ])

            f_tbl = Table(
                f_rows,
                colWidths=[1.22 * inch, 1.38 * inch, 1.15 * inch, 0.60 * inch, 0.56 * inch, 0.59 * inch, 1.60 * inch],
                repeatRows=1,
            )
            f_tbl.setStyle(TableStyle([
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e3a8a")),
                ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cbd5e1")),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f8fafc")]),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), 3),
                ("RIGHTPADDING", (0, 0), (-1, -1), 3),
                ("TOPPADDING", (0, 0), (-1, -1), 4),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
            ]))
            story.append(f_tbl)
        else:
            story.append(Paragraph("No resistance-associated determinants detected under active screening panels.", body_style))

        # ── Section 4: Representative Locus Evidence & Mutations/Context ──────
        if reconciled_findings:
            story.append(Paragraph("Representative Locus & Reference Evidence", h2_style))
            for f in reconciled_findings:
                ls = f.locus_summary
                if ls:
                    alt_note = f" | {len(ls.alternative_reference_ids)} alternative reference IDs in JSON/CSV" if ls.alternative_reference_ids else ""
                    res_bk = ", ".join(f"{k}: {v}" for k, v in sorted(ls.resource_evidence_counts.items())) if ls.resource_evidence_counts else ""
                    bk_note = f" [{res_bk}]" if res_bk else ""
                    annot_parts = []
                    for r_name, ann in sorted((ls.database_annotations or {}).items()):
                        det_s = ann.get("determinant") or ann.get("gene_symbol") or ""
                        fam_s = ann.get("gene_family") or ""
                        if fam_s and fam_s.lower() != det_s.lower():
                            annot_parts.append(f"{r_name}: {det_s} ({fam_s})")
                        elif det_s:
                            annot_parts.append(f"{r_name}: {det_s}")
                    annot_note = f"<br/><i>Database annotations:</i> {_xml_escape('; '.join(annot_parts))}" if annot_parts else ""
                    ctx_note = ""
                    if f.genomic_locus and f.genomic_locus.nearby_amr_determinants:
                        nb_str = ", ".join(f.genomic_locus.nearby_amr_determinants[:4])
                        mge_str = f" | {f.genomic_locus.integron_context_marker}" if f.genomic_locus.integron_context_marker else ""
                        ctx_note = f"<br/><i>Genomic neighborhood (5 kb):</i> {_xml_escape(nb_str + mge_str)}"
                    alt_lbl_note = ""
                    if f.alternative_labels:
                        alt_items = [
                            f"{a.get('label')} ({a.get('resource')}, {a.get('reason_code')})"
                            for a in f.alternative_labels[:4]
                        ]
                        alt_lbl_note = f"<br/><i>Consolidated same-locus alternative labels (non-primary):</i> {_xml_escape('; '.join(alt_items))}"
                    agree_note = ""
                    if ls.agreement_summary:
                        agree_note = f"<br/><i>Agreement level ({_xml_escape(ls.agreement_level or 'ASSESSED')}):</i> {_xml_escape(ls.agreement_summary)}"
                    conf_note = ""
                    if ls.confidence_reason:
                        conf_note = f"<br/><i>Representative alignment evidence:</i> {_xml_escape(ls.confidence_reason)}"
                    story.append(
                        Paragraph(
                            f"<b>{_xml_escape(f.primary_determinant)}</b> — Rep. Source: {_xml_escape(ls.source_database or 'N/A')} "
                            f"({_xml_escape(ls.source_database_version or 'N/A')}) | Representative: {_xml_escape(ls.representative_accession or 'N/A')} | "
                            f"Total locus evidence: {ls.raw_reference_match_count}{_xml_escape(bk_note)} | Unique refs: {ls.unique_reference_entry_count}{_xml_escape(alt_note)}{agree_note}{conf_note}{annot_note}{alt_lbl_note}{ctx_note}",
                            body_style,
                        )
                    )
                    story.append(Spacer(1, 0.04 * inch))

        # Retained Tier C partial fragments summary (if any)
        tier_c_list = (manifest.retained_partial_or_tier_c_findings if manifest else None) or []
        if tier_c_list:
            story.append(Paragraph("Retained Partial / Low-Confidence Alignments (Tier C — Research Review Only)", h2_style))
            story.append(
                Paragraph(
                    f"{len(tier_c_list)} short or low-coverage alignment group(s) (<50% reference coverage) were excluded from "
                    "primary resistance findings to prevent false-positive enzyme/class promotion and are retained below for review:",
                    body_style,
                )
            )
            tc_summary = ", ".join(
                f"{item.get('gene_or_family')} ({item.get('best_reference_coverage_percent')}% R-Cov, {item.get('contig')}:{item.get('start')}..{item.get('end')})"
                for item in tier_c_list[:12]
            )
            if len(tier_c_list) > 12:
                tc_summary += f" (+{len(tier_c_list) - 12} more in JSON/CSV)"
            story.append(Paragraph(_xml_escape(tc_summary), body_style))

        story.append(Paragraph("Mutations & Genomic Context", h2_style))
        from app.bio.amr.interpretation import format_mutation_screening_summary
        mut_list = [m for f in reconciled_findings for m in f.reconciled_mutations]
        mut_status_str, mut_summary_str = format_mutation_screening_summary(manifest, detected_mutation_count=len(mut_list))
        story.append(Paragraph(f"<b>Mutation Screen Status:</b> {_xml_escape(mut_status_str)} — {_xml_escape(mut_summary_str)}", body_style))
        if mut_list:
            m_rows = [[
                _p("Target", cell_hdr_style),
                _p("Mutation", cell_hdr_style),
                _p("Type", cell_hdr_style),
                _p("Position", cell_hdr_style),
                _p("Association", cell_hdr_style),
            ]]
            for m in mut_list:
                m_rows.append([
                    _p(m.target, cell_style),
                    _p(m.mutation_notation, cell_style),
                    _p(m.mutation_type, cell_style),
                    _p(str(m.protein_position or m.genomic_position or "N/A"), cell_style),
                    _p(m.amr_association, cell_style),
                ])
            m_tbl = Table(m_rows, colWidths=[1.3 * inch, 1.3 * inch, 1.2 * inch, 0.95 * inch, 2.35 * inch], repeatRows=1)
            m_tbl.setStyle(TableStyle([
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#0f172a")),
                ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cbd5e1")),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ]))
            story.append(m_tbl)
        elif mut_status_str == "ORGANISM_REQUIRED":
            pf_run_flag = bool(((manifest.mutation_screen_details or {}).get("pointfinder_screen_run")) if manifest else False)
            story.append(
                Paragraph(
                    f"PointFinder/AMRFinderPlus chromosomal mutation screening did not execute (pointfinder_screen_run={str(pf_run_flag).lower()}). "
                    "Supply an organism/species parameter to perform organism-specific point-mutation screening.",
                    body_style,
                )
            )

        # ── Section 5: Methods, Provenance & Limitations ──────────────────────
        story.append(Paragraph("Methods, Provenance & Limitations", h2_style))
        if manifest and manifest.parameters:
            p_items = [f"{k}={v}" for k, v in manifest.parameters.items() if v is not None and k not in ("input_sequence_hash",)]
            params_str = ", ".join(p_items)
        else:
            params_str = "Default configured database thresholds"
        story.append(Paragraph(f"<b>Parameters & Thresholds:</b> {_xml_escape(params_str)}", body_style))
        story.append(Spacer(1, 0.04 * inch))
        for note in [
            "1. This report reflects computational genotypic screening only and is not a clinical AST result.",
            "2. A completed database search with zero hits is reported as COMPLETED_NO_HITS and never implies confirmed phenotypic susceptibility.",
            "3. Overlapping alignments from a single database are grouped by genomic locus to prevent inflated multi-hit support.",
            "4. Full raw database records are preserved in the accompanying JSON/CSV/ZIP exports.",
        ]:
            story.append(Paragraph(note, body_style))

        doc.build(story, onFirstPage=_draw_header_footer, onLaterPages=_draw_header_footer)
        pdf_bytes = buffer.getvalue()
        buffer.close()
        return pdf_bytes

    @staticmethod
    def _safe_filename(name: str) -> str:
        cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "_", (name or "resource").strip())
        return cleaned.strip("._") or "resource"

    def export_zip(
        self,
        analysis_id: str,
        manifest: Optional[AnalysisManifest],
        raw_observations: List[RawSourceObservation],
        normalized_evidence: List[NormalizedSourceEvidence],
        reconciled_findings: List[ReconciledFinding],
        interpretation: Optional[ScientificInterpretation] = None,
        original_fasta: Optional[str] = None,
        sequence_hash: Optional[str] = None,
    ) -> bytes:
        """
        Generate a complete, self-contained ZIP archive of an existing AMR analysis
        without rerunning any analytical engines.
        """
        export_ts = _utcnow().isoformat()
        root = "AMR_Analysis_Export"

        completed_res = list(manifest.completed_resources) if manifest else []
        unavailable_res = list(manifest.unavailable_resources) if manifest else []
        failed_res = list(manifest.failed_resources) if manifest else []
        selected_res = list(manifest.selected_resources) if manifest else []
        applicable_res = list(manifest.applicable_resources) if manifest else []
        overall_status = (
            manifest.final_status.value
            if manifest and hasattr(manifest.final_status, "value")
            else str(manifest.final_status) if manifest else "UNKNOWN"
        )

        def _dump(obj: Any) -> str:
            return json.dumps(obj, indent=2, ensure_ascii=False, default=str)

        # Pre-serialize Pydantic models ONCE and reuse across all ZIP JSON sections & raw_outputs
        dumped_manifest = manifest.model_dump(mode="json") if manifest else None
        dumped_findings = [f.model_dump(mode="json") for f in reconciled_findings]
        dumped_norm = [ev.model_dump(mode="json") for ev in normalized_evidence]
        dumped_raw = [obs.model_dump(mode="json") for obs in raw_observations]
        dumped_interp = interpretation.model_dump(mode="json") if interpretation else None
        dumped_raw_by_resource: Dict[str, List[Dict[str, Any]]] = {}
        for obs, obs_dict in zip(raw_observations, dumped_raw):
            dumped_raw_by_resource.setdefault(obs.resource, []).append(obs_dict)

        # Group raw observations by resource for status, error messages, and raw_outputs/
        obs_by_resource: Dict[str, List[RawSourceObservation]] = {}
        for obs in raw_observations:
            obs_by_resource.setdefault(obs.resource, []).append(obs)

        resource_errors: Dict[str, List[str]] = {}
        for res_name, obs_list in obs_by_resource.items():
            errs: List[str] = []
            for obs in obs_list:
                if obs.status in (SourceEvidenceStatus.FAILED, SourceEvidenceStatus.UNAVAILABLE):
                    msg = None
                    if isinstance(obs.raw_data, dict):
                        msg = obs.raw_data.get("error") or obs.raw_data.get("message") or obs.raw_data.get("reason")
                    if not msg and obs.raw_payload:
                        msg = obs.raw_payload[:500]
                    if msg and str(msg) not in errs:
                        errs.append(str(msg))
            if errs:
                resource_errors[res_name] = errs

        # Build explicit section payloads for all 10 sections
        all_resources = list(dict.fromkeys(selected_res + applicable_res + list(obs_by_resource.keys())))
        resource_rows: List[Dict[str, Any]] = []
        for r in all_resources:
            if r in completed_res:
                r_state = "completed"
            elif r in failed_res:
                r_state = "failed"
            elif r in unavailable_res:
                r_state = "unavailable"
            elif r in selected_res:
                r_state = "not_executed"
            else:
                r_state = "not_selected"
            resource_rows.append(
                {
                    "resource": r,
                    "status": r_state,
                    "engine_version": (manifest.engine_versions.get(r) if manifest else None) or "UNAVAILABLE",
                    "database_version": (manifest.resource_versions.get(r) if manifest else None) or "UNAVAILABLE",
                    "observation_count": len(obs_by_resource.get(r, [])),
                    "errors_or_reasons": resource_errors.get(r, []),
                }
            )

        # Section 1: Overview
        sec_overview = {
            "section": "overview",
            "status": "populated" if completed_res else ("failed" if failed_res else "unavailable"),
            "analysis_id": analysis_id,
            "overall_status": overall_status,
            "counts": {
                "raw_observations": len(raw_observations),
                "normalized_evidence": len(normalized_evidence),
                "reconciled_findings": len(reconciled_findings),
            },
            "simple_mode": dumped_interp.get("simple_mode") if dumped_interp else None,
            "mandatory_disclaimers": (
                list(interpretation.disclaimers)
                if interpretation
                else [
                    "Research Use Only. Not for diagnostic, therapeutic, or clinical decision-making.",
                    "Computational genotypic AMR prediction does not guarantee clinical expression, functional activity, or in vitro phenotypic antimicrobial susceptibility.",
                    "Absence of detected resistance determinants does not ensure phenotypic antimicrobial susceptibility.",
                ]
            ),
        }

        # Section 2: Resource Status
        sec_resource_status = {
            "section": "resource_status",
            "status": "populated" if resource_rows else "not_executed",
            "overall_status": overall_status,
            "completed_resources": completed_res,
            "unavailable_resources": unavailable_res,
            "failed_resources": failed_res,
            "selected_resources": selected_res,
            "resources": resource_rows,
        }

        # Section 3: Findings
        sec_findings = {
            "section": "findings",
            "status": (
                "populated"
                if reconciled_findings
                else ("no_findings_detected" if completed_res else ("failed" if failed_res else "unavailable"))
            ),
            "count": len(reconciled_findings),
            "reconciled_findings": dumped_findings,
        }

        # Section 4: Cross-Resource Evidence
        sec_cross_resource = {
            "section": "cross_resource_evidence",
            "status": (
                "populated"
                if normalized_evidence
                else ("no_findings_detected" if completed_res else ("failed" if failed_res else "unavailable"))
            ),
            "count": len(normalized_evidence),
            "normalized_evidence": dumped_norm,
        }

        # Section 5: Mutations
        mutation_records: List[Dict[str, Any]] = []
        for f in reconciled_findings:
            for m in f.reconciled_mutations:
                mutation_records.append(
                    {
                        "finding_id": f.finding_id,
                        "determinant": f.primary_determinant,
                        **m.model_dump(mode="json"),
                    }
                )
        for ev in normalized_evidence:
            if ev.mutation is not None and not any(
                mr.get("mutation_notation") == ev.mutation.mutation_notation and mr.get("target") == ev.mutation.target
                for mr in mutation_records
            ):
                mutation_records.append(
                    {
                        "evidence_id": ev.evidence_id,
                        "resource": ev.provenance.source_resource if ev.provenance else None,
                        **ev.mutation.model_dump(mode="json"),
                    }
                )
        exec_mut_status = (manifest.mutation_screen_status if manifest and manifest.mutation_screen_status else "NOT_RUN")
        if mutation_records:
            mut_sec_status = "populated"
        elif exec_mut_status == "COMPLETED_NO_HITS":
            mut_sec_status = "no_findings_detected"
        elif exec_mut_status in (
            "ORGANISM_REQUIRED",
            "UNSUPPORTED_ORGANISM",
            "NOT_RUN",
            "NOT_APPLICABLE",
            "UNAVAILABLE",
            "FAILED",
            "SNP_SCREEN_NOT_RUN",
            "SNP_SCREEN_UNAVAILABLE",
        ):
            mut_sec_status = exec_mut_status.lower()
        else:
            mut_sec_status = "not_executed"

        from app.bio.amr.interpretation import format_mutation_screening_summary
        _, mut_sec_summary = format_mutation_screening_summary(manifest, detected_mutation_count=len(mutation_records))
        sec_mutations = {
            "section": "mutations",
            "status": mut_sec_status,
            "execution_status": exec_mut_status,
            "summary": mut_sec_summary,
            "screening_details": manifest.mutation_screen_details if manifest else {},
            "count": len(mutation_records),
            "mutations": mutation_records,
        }

        # Section 6: Discrepancy Matrix
        adv_interp = dumped_interp.get("advanced_mode") if dumped_interp else None
        discrepancies = [
            {
                "finding_id": f.finding_id,
                "determinant": f.primary_determinant,
                "concordance": f.concordance.value if hasattr(f.concordance, "value") else str(f.concordance),
                "normalized_evidence_ids": f.normalized_evidence_ids,
                "relationships": {
                    k: (v.value if hasattr(v, "value") else str(v))
                    for k, v in f.relationships.items()
                },
            }
            for f in reconciled_findings
        ]
        sec_discrepancy = {
            "section": "discrepancy_matrix",
            "status": "populated" if (discrepancies or adv_interp) else "no_findings_detected",
            "findings_matrix": discrepancies,
            "advanced_mode_breakdown": adv_interp,
        }

        # Section 7: Genomic Context
        context_records: List[Dict[str, Any]] = []
        for f in reconciled_findings:
            if f.genomic_locus is not None:
                context_records.append(
                    {
                        "finding_id": f.finding_id,
                        "determinant": f.primary_determinant,
                        **f.genomic_locus.model_dump(mode="json"),
                    }
                )
        for ev in normalized_evidence:
            if ev.context is not None:
                context_records.append(
                    {
                        "evidence_id": ev.evidence_id,
                        "resource": ev.provenance.source_resource if ev.provenance else None,
                        **ev.context.model_dump(mode="json"),
                    }
                )
        sec_genomic_context = {
            "section": "genomic_context",
            "status": "populated" if context_records else ("no_findings_detected" if completed_res else "not_executed"),
            "count": len(context_records),
            "genomic_context": context_records,
        }

        # Section 8: Structural Mapping
        struct_records: List[Dict[str, Any]] = []
        for f in reconciled_findings:
            if f.structural is not None:
                struct_records.append(
                    {
                        "finding_id": f.finding_id,
                        "determinant": f.primary_determinant,
                        **f.structural.model_dump(mode="json"),
                    }
                )
        for ev in normalized_evidence:
            if ev.structure is not None:
                struct_records.append(
                    {
                        "evidence_id": ev.evidence_id,
                        "resource": ev.provenance.source_resource if ev.provenance else None,
                        **ev.structure.model_dump(mode="json"),
                    }
                )
        sec_structural = {
            "section": "structural_mapping",
            "status": "populated" if struct_records else ("not_applicable" if not any("pdb" in r or "alphafold" in r or "swiss" in r for r in selected_res) else "no_findings_detected"),
            "count": len(struct_records),
            "structural_mapping": struct_records,
        }

        # Section 9: Raw Evidence
        sec_raw_evidence = {
            "section": "raw_evidence",
            "status": "populated" if raw_observations else "not_executed",
            "count": len(raw_observations),
            "raw_observations": dumped_raw,
        }

        # Section 10: Provenance
        sec_provenance = {
            "section": "provenance",
            "status": "populated",
            "manifest": dumped_manifest,
            "observation_provenance": [
                {
                    "observation_id": obs_d.get("observation_id"),
                    "resource": obs_d.get("resource"),
                    "status": obs_d.get("status"),
                    "provenance": obs_d.get("provenance"),
                }
                for obs_d in dumped_raw
            ],
        }

        # Export Manifest
        seq_clean = original_fasta.strip() if original_fasta and original_fasta.strip() else None
        seq_body_len = (
            len("".join(l.strip() for l in seq_clean.splitlines() if l.strip() and not l.lstrip().startswith(">")))
            if seq_clean
            else None
        )
        zip_manifest = {
            "export_format": "application/zip",
            "export_version": "1.0.0",
            "export_timestamp_utc": export_ts,
            "analysis_id": analysis_id,
            "original_analysis_timestamp_utc": manifest.timestamp_start.isoformat() if manifest else None,
            "input_sequence_id": manifest.input_id if manifest else None,
            "input_sequence_hash": sequence_hash or (manifest.input_hash if manifest else None),
            "input_sequence_length": seq_body_len,
            "overall_status": overall_status,
            "selected_resources": selected_res,
            "applicable_resources": applicable_res,
            "completed_resources": completed_res,
            "unavailable_resources": unavailable_res,
            "failed_resources": failed_res,
            "software_versions": manifest.engine_versions if manifest else {},
            "database_versions": manifest.resource_versions if manifest else {},
            "parameters": manifest.parameters if manifest else {},
        }

        seq_metadata = {
            "sequence_id": manifest.input_id if manifest else None,
            "sequence_hash": sequence_hash or (manifest.input_hash if manifest else None),
            "sequence_length": seq_body_len,
            "fasta_retained": seq_clean is not None,
            "retention_note": (
                "Original submitted nucleotide/protein FASTA included in input/original_input.fasta."
                if seq_clean is not None
                else "Raw sequence text is not stored on standalone AMRAnalysis records unless linked to a Sequence record."
            ),
        }

        readme_text = (
            f"THE READING FRAME V2 — AMR ANALYSIS COMPLETE EXPORT\n"
            f"Analysis ID: {analysis_id}\n"
            f"Export Timestamp (UTC): {export_ts}\n"
            f"Overall Status: {overall_status}\n"
            f"Completed Resources: {', '.join(completed_res) or 'None'}\n"
            f"Unavailable Resources: {', '.join(unavailable_res) or 'None'}\n"
            f"Failed Resources: {', '.join(failed_res) or 'None'}\n\n"
            f"DISCLAIMERS:\n"
            f"- Research Use Only. Not for diagnostic, therapeutic, or clinical decision-making.\n"
            f"- Computational genotypic AMR prediction does not guarantee clinical expression or in vitro phenotypic susceptibility.\n"
            f"- Absence of detected resistance determinants does not ensure phenotypic antimicrobial susceptibility.\n"
        )

        # Build ZIP in memory
        zip_buf = io.BytesIO()
        with zipfile.ZipFile(zip_buf, mode="w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr(f"{root}/README.txt", readme_text)
            zf.writestr(f"{root}/manifest.json", _dump(zip_manifest))
            zf.writestr(
                f"{root}/complete_analysis.json",
                self.export_json(
                    manifest=manifest,
                    raw_observations=raw_observations,
                    normalized_evidence=normalized_evidence,
                    reconciled_findings=reconciled_findings,
                    interpretation=interpretation,
                    _pre_dumped={
                        "manifest": dumped_manifest,
                        "raw": dumped_raw,
                        "norm": dumped_norm,
                        "findings": dumped_findings,
                        "interpretation": dumped_interp,
                    },
                ),
            )
            zf.writestr(f"{root}/input/sequence_metadata.json", _dump(seq_metadata))
            if seq_clean is not None:
                fasta_out = seq_clean if seq_clean.startswith(">") else f">{manifest.input_id if manifest else analysis_id}\n{seq_clean}\n"
                zf.writestr(f"{root}/input/original_input.fasta", fasta_out)

            # PDF report
            try:
                pdf_bytes = self.export_pdf(
                    manifest=manifest,
                    reconciled_findings=reconciled_findings,
                    interpretation=interpretation,
                    normalized_evidence=normalized_evidence,
                    raw_observations=raw_observations,
                )
                zf.writestr(f"{root}/reports/complete_report.pdf", pdf_bytes)
            except Exception as exc:
                zf.writestr(f"{root}/reports/pdf_generation_error.txt", f"PDF export unavailable: {exc}\n")

            # Database comparison section
            db_comp_list = [
                dc.model_dump(mode="json")
                for dc in (manifest.database_comparison if manifest and manifest.database_comparison else [])
            ]
            sec_db_comparison = {
                "section": "database_comparison",
                "status": "populated" if db_comp_list else "not_executed",
                "count": len(db_comp_list),
                "databases": db_comp_list,
            }

            # 11 JSON sections
            sections_map = {
                "overview.json": sec_overview,
                "resource_status.json": sec_resource_status,
                "findings.json": sec_findings,
                "cross_resource_evidence.json": sec_cross_resource,
                "mutations.json": sec_mutations,
                "discrepancy_matrix.json": sec_discrepancy,
                "genomic_context.json": sec_genomic_context,
                "structural_mapping.json": sec_structural,
                "raw_evidence.json": sec_raw_evidence,
                "provenance.json": sec_provenance,
                "database_comparison.json": sec_db_comparison,
            }
            for fname, payload in sections_map.items():
                zf.writestr(f"{root}/sections/{fname}", _dump(payload))

            # Raw outputs per resource that actually ran
            for res_name, obs_list in obs_by_resource.items():
                safe_res = self._safe_filename(res_name)
                zf.writestr(
                    f"{root}/raw_outputs/{safe_res}_raw.json",
                    _dump(dumped_raw_by_resource.get(res_name, [])),
                )
                payload_texts = [o.raw_payload for o in obs_list if o.raw_payload]
                if payload_texts:
                    zf.writestr(
                        f"{root}/raw_outputs/{safe_res}_payload.txt",
                        "\n---\n".join(payload_texts),
                    )

            # Tables
            zf.writestr(
                f"{root}/tables/findings.csv",
                self.export_csv(reconciled_findings, normalized_evidence, manifest),
            )
            zf.writestr(
                f"{root}/tables/findings.tsv",
                self.export_tsv(reconciled_findings, normalized_evidence, manifest),
            )

            # Mutations CSV
            mut_buf = io.StringIO(newline="")
            mut_fields = [
                "Target", "Mutation_Notation", "Mutation_Type", "Protein_Position",
                "Amino_Acid_Ref", "Amino_Acid_Alt", "AMR_Association",
            ]
            mut_writer = csv.DictWriter(mut_buf, fieldnames=mut_fields)
            mut_writer.writeheader()
            for mr in mutation_records:
                mut_writer.writerow(
                    {
                        "Target": mr.get("target", ""),
                        "Mutation_Notation": mr.get("mutation_notation", ""),
                        "Mutation_Type": mr.get("mutation_type", ""),
                        "Protein_Position": mr.get("protein_position", ""),
                        "Amino_Acid_Ref": mr.get("amino_acid_ref", ""),
                        "Amino_Acid_Alt": mr.get("amino_acid_alt", ""),
                        "AMR_Association": mr.get("amr_association", ""),
                    }
                )
            zf.writestr(f"{root}/tables/mutations.csv", mut_buf.getvalue())

            # Resource summary CSV
            res_buf = io.StringIO(newline="")
            res_fields = ["Resource", "Status", "Engine_Version", "Database_Version", "Observation_Count", "Errors_Or_Reasons"]
            res_writer = csv.DictWriter(res_buf, fieldnames=res_fields)
            res_writer.writeheader()
            for rr in resource_rows:
                res_writer.writerow(
                    {
                        "Resource": rr["resource"],
                        "Status": rr["status"],
                        "Engine_Version": rr["engine_version"],
                        "Database_Version": rr["database_version"],
                        "Observation_Count": rr["observation_count"],
                        "Errors_Or_Reasons": "; ".join(rr["errors_or_reasons"]),
                    }
                )
            zf.writestr(f"{root}/tables/resource_summary.csv", res_buf.getvalue())
            zf.writestr(f"{root}/tables/resource_execution_summary.csv", res_buf.getvalue())

            # Database comparison CSV & TSV
            dc_fields = [
                "Resource", "Execution_Status", "Software_Version", "Database_Version",
                "Raw_Hits", "Positive_Hits", "Deduplicated_Loci", "Unique_Determinants",
                "Identity_%", "Query_Coverage_%", "Reference_Coverage_%", "Reported_Families", "Status_Reason",
            ]
            for ext, delim in (("csv", ","), ("tsv", "\t")):
                dc_buf = io.StringIO(newline="")
                dc_writer = csv.DictWriter(dc_buf, fieldnames=dc_fields, delimiter=delim)
                dc_writer.writeheader()
                for dc in (manifest.database_comparison if manifest and manifest.database_comparison else []):
                    st_val = dc.execution_status.value if hasattr(dc.execution_status, "value") else str(dc.execution_status)
                    dc_writer.writerow({
                        "Resource": dc.resource,
                        "Execution_Status": st_val,
                        "Software_Version": dc.software_version,
                        "Database_Version": dc.database_version,
                        "Raw_Hits": dc.raw_observation_count,
                        "Positive_Hits": dc.positive_hit_count,
                        "Deduplicated_Loci": dc.deduplicated_locus_count,
                        "Unique_Determinants": dc.unique_determinant_count,
                        "Identity_%": dc.identity_percent if dc.identity_percent is not None else "",
                        "Query_Coverage_%": dc.query_coverage_percent if dc.query_coverage_percent is not None else "",
                        "Reference_Coverage_%": dc.reference_coverage_percent if dc.reference_coverage_percent is not None else "",
                        "Reported_Families": ";".join(dc.reported_gene_families),
                        "Status_Reason": dc.status_reason,
                    })
                zf.writestr(f"{root}/tables/database_comparison.{ext}", dc_buf.getvalue())

            # Determinant evidence CSV (per-normalized-evidence)
            de_buf = io.StringIO(newline="")
            de_fields = [
                "Evidence_ID", "Resource", "Gene", "Family", "Allele", "Reference_Accession",
                "Confidence_Tier", "Completeness_State", "Biological_Role", "Resistance_Category",
                "Requires_SNP_Confirmation", "SNP_Confirmation_Status", "HSP_Count",
                "Identity_%", "Query_Coverage_%", "Reference_Coverage_%", "Contig", "Start", "End", "Strand",
            ]
            de_writer = csv.DictWriter(de_buf, fieldnames=de_fields)
            de_writer.writeheader()
            for ev in normalized_evidence:
                de_writer.writerow({
                    "Evidence_ID": ev.evidence_id,
                    "Resource": ev.provenance.source_resource if ev.provenance else "",
                    "Gene": ev.detection.gene,
                    "Family": ev.detection.family,
                    "Allele": ev.detection.allele,
                    "Reference_Accession": ev.detection.reference_accession or ev.detection.reference_id or "",
                    "Confidence_Tier": ev.detection.confidence_tier or "TIER_A",
                    "Completeness_State": ev.detection.completeness_state or "",
                    "Biological_Role": ev.detection.biological_role or "",
                    "Resistance_Category": ev.detection.resistance_category or "",
                    "Requires_SNP_Confirmation": ev.detection.requires_snp_confirmation,
                    "SNP_Confirmation_Status": ev.detection.snp_confirmation_status or "NOT_REQUIRED",
                    "HSP_Count": ev.detection.hsp_count,
                    "Identity_%": ev.detection.identity if ev.detection.identity is not None else "",
                    "Query_Coverage_%": ev.detection.query_coverage if ev.detection.query_coverage is not None else "",
                    "Reference_Coverage_%": ev.detection.reference_coverage if ev.detection.reference_coverage is not None else "",
                    "Contig": ev.context.contig if ev.context else "",
                    "Start": ev.context.start if ev.context else "",
                    "End": ev.context.end if ev.context else "",
                    "Strand": ev.context.strand if ev.context else "",
                })
            zf.writestr(f"{root}/tables/determinant_evidence.csv", de_buf.getvalue())

            # Locus summary CSV
            ls_buf = io.StringIO(newline="")
            ls_fields = [
                "Finding_ID", "Primary_Determinant", "Canonical_Determinant", "Confidence_Tier",
                "Biological_Role", "Resistance_Category", "Requires_SNP_Confirmation", "SNP_Confirmation_Status",
                "Support_Classification", "Exact_Gene_Agreement",
                "Supporting_Resources", "Total_Locus_Evidence", "Resource_Evidence_Breakdown",
                "Unique_Ref_Count", "Contig", "Start", "End",
                "Best_Identity_%", "Best_Query_Cov_%", "Best_Ref_Cov_%", "Representative_Accession",
                "Database_Annotations",
            ]
            ls_writer = csv.DictWriter(ls_buf, fieldnames=ls_fields)
            ls_writer.writeheader()
            for f in reconciled_findings:
                ls = f.locus_summary
                res_bk = ";".join(f"{k}:{v}" for k, v in sorted(ls.resource_evidence_counts.items())) if ls and ls.resource_evidence_counts else ""
                db_ann = ";".join(
                    f"{k}={v.get('determinant') or v.get('gene_symbol')}"
                    + (f"[{v.get('gene_family')}]" if v.get("gene_family") else "")
                    for k, v in sorted((ls.database_annotations or {}).items())
                ) if ls and ls.database_annotations else ""
                ls_writer.writerow({
                    "Finding_ID": f.finding_id,
                    "Primary_Determinant": f.primary_determinant,
                    "Canonical_Determinant": f.canonical_determinant or f.primary_determinant,
                    "Confidence_Tier": f.confidence_tier or (ls.confidence_tier if ls else "TIER_A"),
                    "Biological_Role": f.biological_role or (ls.biological_role if ls else ""),
                    "Resistance_Category": f.resistance_category or (ls.resistance_category if ls else ""),
                    "Requires_SNP_Confirmation": f.requires_snp_confirmation,
                    "SNP_Confirmation_Status": f.snp_confirmation_status or "NOT_REQUIRED",
                    "Support_Classification": f.evidence_support or (f.concordance.value if hasattr(f.concordance, "value") else str(f.concordance)),
                    "Exact_Gene_Agreement": ls.exact_gene_agreement if ls and ls.exact_gene_agreement is not None else "",
                    "Supporting_Resources": ";".join(f.supporting_resources),
                    "Total_Locus_Evidence": ls.raw_reference_match_count if ls else len(f.normalized_evidence_ids),
                    "Resource_Evidence_Breakdown": res_bk,
                    "Unique_Ref_Count": ls.unique_reference_entry_count if ls else 1,
                    "Contig": ls.contig if ls else (f.genomic_locus.contig if f.genomic_locus else ""),
                    "Start": ls.query_start if ls else (f.genomic_locus.start if f.genomic_locus else ""),
                    "End": ls.query_end if ls else (f.genomic_locus.end if f.genomic_locus else ""),
                    "Best_Identity_%": ls.best_identity if ls and ls.best_identity is not None else "",
                    "Best_Query_Cov_%": ls.best_query_coverage if ls and ls.best_query_coverage is not None else "",
                    "Best_Ref_Cov_%": ls.best_reference_coverage if ls and ls.best_reference_coverage is not None else "",
                    "Representative_Accession": ls.representative_accession if ls else "",
                    "Database_Annotations": db_ann,
                })
            zf.writestr(f"{root}/tables/locus_summary.csv", ls_buf.getvalue())

        zip_bytes = zip_buf.getvalue()
        zip_buf.close()
        return zip_bytes


amr_export_engine = AMRExportEngine()
