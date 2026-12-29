import { csvText, datasetsFor, datasetTitle, fastaFor, htmlReport, reportSummary, reportTitle, valueText, type ExportPackage, type ExportResult } from "./tool1-export-data";

const encoder = new TextEncoder();
const reportPalette = { ink: [23, 43, 58], blue: [35, 91, 133], teal: [35, 107, 105], line: [217, 227, 234], stripe: [242, 246, 249] } as const;
let fonts: Promise<string[]> | undefined;
async function reportFonts() {
  fonts ??= Promise.all(["ReportSans.ttf", "ReportSans-Bold.ttf"].map(async (file) => {
    const response = await fetch(`/fonts/${file}`);
    if (!response.ok) throw new Error("Report fonts could not be loaded. Please retry.");
    const bytes = new Uint8Array(await response.arrayBuffer());
    let binary = "";
    for (let offset = 0; offset < bytes.length; offset += 8192) binary += String.fromCharCode(...bytes.subarray(offset, offset + 8192));
    return btoa(binary);
  })).catch((error: unknown) => { fonts = undefined; throw error; });
  return fonts;
}

export async function pdfReport(result: ExportResult, generatedAt: string): Promise<Uint8Array> {
  const [{ jsPDF }, { default: autoTable }, loadedFonts] = await Promise.all([import("jspdf"), import("jspdf-autotable"), reportFonts()]);
  const doc = new jsPDF({ unit: "mm", format: "a4", orientation: "landscape", compress: true });
  loadedFonts.forEach((font, i) => { const file = i ? "ReportSans-Bold.ttf" : "ReportSans.ttf"; doc.addFileToVFS(file, font); doc.addFont(file, "ReportSans", i ? "bold" : "normal"); });
  const width = doc.internal.pageSize.getWidth();
  const height = doc.internal.pageSize.getHeight();
  const ink = [...reportPalette.ink] as [number, number, number];
  const blue = [...reportPalette.blue] as [number, number, number];
  doc.setFont("ReportSans", "bold"); doc.setTextColor(...ink); doc.setFontSize(24);
  doc.text("The Reading Frame V2", 14, 24);
  doc.setFontSize(16); doc.setTextColor(...blue); doc.text(reportTitle(result), 14, 37);
  doc.setFont("ReportSans", "normal"); doc.setFontSize(10); doc.setTextColor(...ink);
  doc.text(`Tool 1 · Generated ${generatedAt} (UTC)`, 14, 47);
  doc.text("Complete backend-derived results. No biological values have been recalculated.", 14, 56);
  doc.text("Original field names preserve scientific units and coordinate conventions. Missing values: Not reported.", 14, 63);
  doc.text("Wide datasets use numbered column groups. Long cells continue on additional rows without truncation.", 14, 70);
  autoTable(doc, {
    startY: 79, margin: { left: 14, right: 14, top: 22, bottom: 18 },
    head: [["Key results", "Backend-reported value"]],
    body: reportSummary(result).map(([key, value]) => [key, value == null ? "Not reported" : valueText(value)]),
    styles: { font: "ReportSans", fontSize: 10, cellPadding: 2, textColor: ink, overflow: "linebreak" },
    headStyles: { fillColor: blue, fontStyle: "bold" },
    alternateRowStyles: { fillColor: [...reportPalette.stripe] as [number, number, number] },
    columnStyles: { 0: { cellWidth: 76 } }, rowPageBreak: "avoid",
  });
  let y = (doc as typeof doc & { lastAutoTable?: { finalY: number } }).lastAutoTable?.finalY ?? 140;
  y += 12;
  const tables = datasetsFor(result);
  for (const [index, dataset] of tables.entries()) {
    const groups: string[][] = [];
    if (dataset.columns.length <= 5) groups.push(dataset.columns);
    else for (let i = 1; i < dataset.columns.length; i += 4) groups.push([dataset.columns[0] ?? "", ...dataset.columns.slice(i, i + 4)]);
    for (const [groupIndex, columns] of groups.entries()) {
      if (y > height - 42) { doc.addPage(); y = 22; }
      doc.setFont("ReportSans", "bold"); doc.setFontSize(12); doc.setTextColor(...blue);
      const heading = `${index + 1}. ${datasetTitle(dataset.name)}${groups.length > 1 ? ` · columns ${groupIndex + 1}/${groups.length}` : ""}`;
      const headingLines = doc.splitTextToSize(heading, width - 28) as string[];
      doc.text(headingLines, 14, y); y += headingLines.length * 5 + 3;
      const body: string[][] = [];
      for (const row of dataset.rows) {
        // Chunk by code points, preserving every character, so even exceptionally
        // long positions/sequences cannot overflow a page or force tiny fonts.
        const cells = columns.map((c) => Array.from(row[c] == null ? "Not reported" : valueText(row[c])));
        const parts = Math.max(1, ...cells.map((cell) => Math.ceil(cell.length / 420)));
        for (let part = 0; part < parts; part++) body.push(cells.map((cell) => cell.slice(part * 420, (part + 1) * 420).join("")));
      }
      autoTable(doc, {
        startY: y, margin: { left: 14, right: 14, top: 22, bottom: 18 },
        head: [columns], body,
        styles: { font: "ReportSans", fontSize: 9, cellPadding: 2.5, overflow: "linebreak", valign: "top", textColor: ink, lineColor: [...reportPalette.line] as [number, number, number], lineWidth: 0.1 },
        headStyles: { fillColor: blue, textColor: [255, 255, 255], fontStyle: "bold", fontSize: 8 },
        alternateRowStyles: { fillColor: [...reportPalette.stripe] as [number, number, number] },
        columnStyles: Object.fromEntries(columns.map((_, i) => [i, { cellWidth: columns.length === 2 ? (i === 0 ? 76 : width - 104) : (width - 28) / columns.length }])),
        rowPageBreak: "avoid", showHead: "everyPage",
        didDrawPage: () => { doc.setFont("ReportSans", "normal"); doc.setFontSize(8); doc.setTextColor(...ink); if (doc.getNumberOfPages() > 1) doc.text("The Reading Frame V2 · Tool 1 scientific report", 14, 12); },
      });
      const tableDoc = doc as typeof doc & { lastAutoTable?: { finalY: number } };
      y = (tableDoc.lastAutoTable?.finalY ?? y) + 12;
    }
  }
  const pages = doc.getNumberOfPages();
  for (let page = 1; page <= pages; page++) {
    doc.setPage(page); doc.setFont("ReportSans", "normal"); doc.setFontSize(8); doc.setTextColor(...ink);
    doc.text("From Sequence to Biological Insight · Backend evidence, warnings and provenance retained", 14, height - 9);
    doc.text(`${page} / ${pages}`, width - 14, height - 9, { align: "right" });
  }
  doc.setProperties({ title: reportTitle(result), author: "The Reading Frame V2", subject: "Tool 1 scientific results" });
  return new Uint8Array(doc.output("arraybuffer"));
}

export type ExportFormat = "json" | "html" | "pdf" | "fasta";
export type DownloadFile = { filename: string; blob: Blob };
export async function individualFile(result: ExportResult, format: ExportFormat, date = new Date().toISOString()): Promise<DownloadFile> {
  const name = result.kind === "alignment" && format === "fasta" ? "aligned_sequences" : result.kind + (["pdf", "html"].includes(format) ? "_report" : "");
  if (format === "pdf") {
    const bytes = await pdfReport(result, date);
    return { filename: `${name}.pdf`, blob: new Blob([new Uint8Array(bytes).buffer], { type: "application/pdf" }) };
  }
  if (format === "fasta") {
    const text = fastaFor(result);
    if (text == null) throw new Error("This result does not contain a suitable sequence.");
    return { filename: `${name}.fasta`, blob: new Blob([text], { type: "text/plain;charset=utf-8" }) };
  }
  // An advanced composition export retains both independent original API responses.
  // Baseline-only exports preserve the original baseline object directly.
  const json = result.kind === "sequence_analysis" && !result.payload.advanced ? result.payload.baseline : result.payload;
  return { filename: `${name}.${format}`, blob: new Blob([format === "json" ? JSON.stringify(json, null, 2) : htmlReport(result, date)], { type: format === "json" ? "application/json;charset=utf-8" : "text/html;charset=utf-8" }) };
}

export function csvFile(dataset: ReturnType<typeof datasetsFor>[number]): DownloadFile {
  return { filename: `${dataset.name}.csv`, blob: new Blob([csvText(dataset)], { type: "text/csv;charset=utf-8" }) };
}

export async function completeZip(results: ExportPackage): Promise<DownloadFile> {
  const { zipSync } = await import("fflate");
  const date = new Date().toISOString();
  const entries: Record<string, Uint8Array> = {};
  const included: string[] = [];
  for (const result of [results.sequence, results.alignment]) {
    if (!result) continue;
    included.push(result.kind);
    for (const format of ["json", "html", "pdf", ...(fastaFor(result) ? ["fasta"] : [])] as ExportFormat[]) {
      const file = await individualFile(result, format, date);
      entries[`${result.kind}/${file.filename}`] = new Uint8Array(await file.blob.arrayBuffer());
    }
    for (const dataset of datasetsFor(result)) entries[`${result.kind}/csv/${dataset.name}.csv`] = encoder.encode(csvText(dataset));
  }
  if (!included.length) throw new Error("Run an analysis before downloading results.");
  const metadata = [results.sequence, results.alignment].filter((r): r is ExportResult => !!r).map((r) => ({ type: r.kind, identifiers: r.kind === "alignment" ? { alignment_id: r.payload.alignment_id, sequence_a_id: r.payload.sequence_a_id, sequence_b_id: r.payload.sequence_b_id } : { baseline_analysis_id: r.payload.baseline?.analysis_id, advanced_analysis_id: r.payload.advanced?.analysis_id, sequence_id: r.payload.baseline?.sequence_id ?? r.payload.advanced?.sequence_id } }));
  entries["README.md"] = encoder.encode(`# The Reading Frame V2 · Tool 1 results\n\nGenerated: ${date} (UTC)\n\nIncluded: ${included.join(", ")}. Only completed, current successful analyses are included.\n\nEach included folder contains complete JSON, a paginated PDF report, a standalone HTML report, CSV datasets and FASTA when suitable sequence data exists. Advanced sequence JSON contains the original baseline and advanced response objects separately.\n\nCSV headers preserve original backend field names, units and indexing conventions. Blank cells mean missing/null. Arrays in CSV cells use valid JSON notation. Nested record datasets identify their parent record index in filenames (1-based export record numbering, not biological coordinates). No scientific results are recalculated. Long PDF cells continue on subsequent rows; wide tables repeat the first column across column groups.\n\nNot included: ${[!results.sequence && "Sequence analysis (no current successful result)", !results.alignment && "Alignment (no current successful result)"].filter(Boolean).join(", ") || "Neither workflow is missing"}.\n`);
  entries["manifest.json"] = encoder.encode(JSON.stringify({ generated_at: date, tool: "Sequence Analysis & Alignment", included_analysis_types: included, metadata, files: [...Object.keys(entries), "manifest.json"] }, null, 2));
  const bytes = zipSync(entries, { level: 6 });
  return { filename: `TheReadingFrame_Tool1_Results_${date.slice(0, 10)}.zip`, blob: new Blob([new Uint8Array(bytes).buffer], { type: "application/zip" }) };
}

export async function deliverFile(file: DownloadFile) {
  const touch = matchMedia("(pointer: coarse)").matches;
  const shareFile = new File([file.blob], file.filename, { type: file.blob.type });
  if (touch && navigator.canShare?.({ files: [shareFile] })) {
    try { await navigator.share({ files: [shareFile], title: file.filename }); return true; }
    catch (error) { if ((error as DOMException).name === "AbortError") return false; }
  }
  const url = URL.createObjectURL(file.blob);
  const anchor = document.createElement("a"); anchor.href = url; anchor.download = file.filename;
  document.body.appendChild(anchor); anchor.click(); anchor.remove();
  setTimeout(() => URL.revokeObjectURL(url), 30_000);
  return true;
}