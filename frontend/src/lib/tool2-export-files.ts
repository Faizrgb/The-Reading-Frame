import { reportDatasets, reportValue, translationDatasets, translationFasta, translationHtml, translationSummary, translationTitle, csvText } from "./tool2-export-data";
import { valueText } from "./tool1-export-data";
import { resultLabel } from "./translation-presentation";
import { deliverFile, csvFile, type DownloadFile, type ExportFormat } from "./tool1-export-files";
import type { TranslationResult } from "./translation-request";
export { deliverFile, csvFile };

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

export async function pdfReport(result: TranslationResult, generatedAt: string): Promise<Uint8Array> {
  const [{ jsPDF }, { default: autoTable }, loadedFonts] = await Promise.all([import("jspdf"), import("jspdf-autotable"), reportFonts()]);
  const doc = new jsPDF({ unit: "mm", format: "a4", orientation: "landscape", compress: true });
  loadedFonts.forEach((font, i) => { const file = i ? "ReportSans-Bold.ttf" : "ReportSans.ttf"; doc.addFileToVFS(file, font); doc.addFont(file, "ReportSans", i ? "bold" : "normal"); });
  const width = doc.internal.pageSize.getWidth();
  const height = doc.internal.pageSize.getHeight();
  const ink = [...reportPalette.ink] as [number, number, number];
  const blue = [...reportPalette.blue] as [number, number, number];
  doc.setFont("ReportSans", "bold"); doc.setTextColor(...ink); doc.setFontSize(24);
  doc.text("The Reading Frame V2", 14, 24);
  doc.setFontSize(16); doc.setTextColor(...blue); doc.text(translationTitle, 14, 37);
  doc.setFont("ReportSans", "normal"); doc.setFontSize(10); doc.setTextColor(...ink);
  doc.text(`Tool 2 · Generated ${generatedAt} (UTC)`, 14, 47);
  doc.text("Backend-reported translation results. No biological values recalculated.", 14, 56);
  doc.text("Original field names preserve scientific units and coordinate conventions. Missing values: Not reported.", 14, 63);
  doc.text("Report preview: 100 rows/table, 420 characters/cell. Complete values and records remain in JSON/CSV/ZIP.", 14, 70);
  autoTable(doc, {
    startY: 79, margin: { left: 14, right: 14, top: 22, bottom: 18 },
    head: [["Key results", "Backend-reported value"]],
    body: translationSummary(result).map(([key, value]) => [key, reportValue(value)]),
    styles: { font: "ReportSans", fontSize: 10, cellPadding: 2, textColor: ink, overflow: "linebreak" },
    headStyles: { fillColor: blue, fontStyle: "bold" },
    alternateRowStyles: { fillColor: [...reportPalette.stripe] as [number, number, number] },
    columnStyles: { 0: { cellWidth: 76 } }, rowPageBreak: "avoid",
  });
  let y = (doc as typeof doc & { lastAutoTable?: { finalY: number } }).lastAutoTable?.finalY ?? 140;
  y += 12;
  const tables = reportDatasets(result);
  const fullTables = translationDatasets(result);
  for (const [index, dataset] of tables.entries()) {
    const groups: string[][] = [];
    if (dataset.columns.length <= 5) groups.push(dataset.columns);
    else for (let i = 1; i < dataset.columns.length; i += 4) groups.push([dataset.columns[0] ?? "", ...dataset.columns.slice(i, i + 4)]);
    for (const [groupIndex, columns] of groups.entries()) {
      if (y > height - 42) { doc.addPage(); y = 22; }
      doc.setFont("ReportSans", "bold"); doc.setFontSize(12); doc.setTextColor(...blue);
      const heading = `${index + 1}. ${resultLabel(dataset.name.replace(/^translation_/, ""))} · ${dataset.rows.length} of ${fullTables[index]?.rows.length ?? 0} records${groups.length > 1 ? ` · columns ${groupIndex + 1}/${groups.length}` : ""}`;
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
        didDrawPage: () => { doc.setFont("ReportSans", "normal"); doc.setFontSize(8); doc.setTextColor(...ink); if (doc.getNumberOfPages() > 1) doc.text("The Reading Frame V2 · Tool 2 scientific report", 14, 12); },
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
  doc.setProperties({ title: translationTitle, author: "The Reading Frame V2", subject: "Tool 2 scientific results" });
  return new Uint8Array(doc.output("arraybuffer"));
}

export async function translationFile(result: TranslationResult, format: ExportFormat, date = new Date().toISOString()): Promise<DownloadFile> {
  const filename = `translation_${result.kind}${format === "pdf" || format === "html" ? "_report" : format === "fasta" ? "_proteins" : ""}.${format}`;
  if (format === "pdf") {
    const bytes = await pdfReport(result, date);
    return { filename, blob: new Blob([new Uint8Array(bytes).buffer], { type: "application/pdf" }) };
  }
  if (format === "fasta") {
    const text = translationFasta(result);
    if (!text) throw new Error("No translated protein sequences were returned.");
    return { filename, blob: new Blob([text], { type: "text/plain;charset=utf-8" }) };
  }
  return { filename, blob: new Blob([format === "json" ? JSON.stringify(result.payload, null, 2) : translationHtml(result, date)], { type: format === "json" ? "application/json;charset=utf-8" : "text/html;charset=utf-8" }) };
}

export async function translationZip(result: TranslationResult): Promise<DownloadFile> {
  const { zipSync } = await import("fflate");
  const date = new Date().toISOString();
  const encoder = new TextEncoder();
  const entries: Record<string, Uint8Array> = {};
  for (const format of ["json", "html", "pdf", ...(translationFasta(result) ? ["fasta"] : [])] as ExportFormat[]) {
    const file = await translationFile(result, format, date);
    const directory = format === "json" ? "data" : format === "fasta" ? "sequences" : "reports";
    entries[`${directory}/${file.filename}`] = new Uint8Array(await file.blob.arrayBuffer());
  }
  for (const table of translationDatasets(result)) entries[`tables/${table.name}.csv`] = encoder.encode(csvText(table));
  entries["README.md"] = encoder.encode(`# The Reading Frame V2 · Tool 2

Generated: ${date} (UTC)
Mode: ${result.kind}

Complete original response: data/. Protein sequences only: sequences/ (when returned). Full tabular datasets: tables/. Preview reports: reports/.

Reports show at most 100 rows per table and 420 characters per cell; omissions are explicitly marked. JSON and CSV retain every returned record and full value, including coordinate maps, without recalculation. Original field names preserve units, coordinates and indexing. Blank CSV cells indicate missing/null; arrays and objects remain JSON within CSV cells. Nested filenames use 1-based export record indexes, not biological coordinates. Byte-equivalent alias tables and identical duplicate ORF FASTA records are omitted from separate files; all original response fields remain in JSON. FASTA retains returned stop symbols and gaps, identifies frame/strand and ORF metadata where reported, and never uses nucleotide sequence fields.
`);
  entries["manifest.json"] = encoder.encode(JSON.stringify({ tool: "DNA → Protein Translation", mode: result.kind, generated_at: date, analysis_id: result.payload['analysis_id' as keyof typeof result.payload], translation_id: result.payload['translation_id' as keyof typeof result.payload], sequence_id: result.payload.sequence_id, report_row_limit: 100, report_cell_limit: 420, files: [...Object.keys(entries), "manifest.json"] }, null, 2));
  const bytes = zipSync(entries, { level: 6 });
  return { filename: `TheReadingFrame_Tool2_Results_${date.slice(0, 10)}.zip`, blob: new Blob([new Uint8Array(bytes).buffer], { type: "application/zip" }) };
}
