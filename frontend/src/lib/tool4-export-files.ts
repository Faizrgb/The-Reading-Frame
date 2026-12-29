import { AMR_REPORT_CELL_LIMIT, AMR_REPORT_ROW_LIMIT, tool4DatasetName, tool4Datasets, tool4Fasta, tool4Html, tool4ReportDatasets, tool4Summary, type Tool4Export } from "./tool4-export-data";
import { csvText, valueText } from "./tool1-export-data";
import { deliverFile, type DownloadFile, type ExportFormat } from "./tool1-export-files";
export { deliverFile };

export function tool4CsvFile(table: ReturnType<typeof tool4Datasets>[number]): DownloadFile {
  return { filename: `${table.name}.csv`, blob: new Blob([csvText(table)], { type: "text/csv;charset=utf-8" }) };
}

type RGB = [number, number, number];
const ink: RGB = [23, 43, 58], blue: RGB = [35, 91, 133], line: RGB = [217, 227, 234], stripe: RGB = [242, 246, 249];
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

export async function tool4Pdf(result: Tool4Export, generatedAt: string): Promise<Uint8Array> {
  const [{ jsPDF }, { default: autoTable }, loaded] = await Promise.all([import("jspdf"), import("jspdf-autotable"), reportFonts()]);
  const doc = new jsPDF({ unit: "mm", format: "a4", orientation: "landscape", compress: true });
  loaded.forEach((font, index) => { const file = index ? "ReportSans-Bold.ttf" : "ReportSans.ttf"; doc.addFileToVFS(file, font); doc.addFont(file, "ReportSans", index ? "bold" : "normal"); });
  const width = doc.internal.pageSize.getWidth(), height = doc.internal.pageSize.getHeight();
  const last = () => (doc as typeof doc & { lastAutoTable?: { finalY: number } }).lastAutoTable?.finalY ?? 0;
  doc.setFont("ReportSans", "bold"); doc.setTextColor(...ink); doc.setFontSize(24); doc.text("The Reading Frame V2", 14, 24);
  doc.setFontSize(16); doc.setTextColor(...blue); doc.text("Antimicrobial Resistance Analysis", 14, 37);
  doc.setFont("ReportSans", "normal"); doc.setFontSize(10); doc.setTextColor(...ink);
  doc.text(`Tool 4 · ${result.mode === "advanced" ? "Research Mode" : "Baseline"} · Generated ${generatedAt} (UTC)`, 14, 47);
  doc.text("Computational prediction only; not laboratory antimicrobial susceptibility testing (AST).", 14, 56);
  doc.text(`Report preview: ${AMR_REPORT_ROW_LIMIT} rows/table and ${AMR_REPORT_CELL_LIMIT} characters/cell. JSON/CSV retain complete data.`, 14, 63);
  autoTable(doc, {
    startY: 72, margin: { left: 14, right: 14, top: 22, bottom: 18 }, head: [["Summary", "Backend-reported value"]],
    body: tool4Summary(result).map(([key, value]) => [key, value == null ? "Not reported" : valueText(value)]),
    styles: { font: "ReportSans", fontSize: 10, cellPadding: 2, textColor: ink, overflow: "linebreak" },
    headStyles: { fillColor: blue, textColor: [255, 255, 255], fontStyle: "bold" }, alternateRowStyles: { fillColor: stripe }, columnStyles: { 0: { cellWidth: 76 } }, rowPageBreak: "avoid",
  });
  let y = last() + 10;
  doc.setFont("ReportSans", "bold"); doc.setFontSize(11); doc.setTextColor(...blue); doc.text("Backend disclaimers", 14, y); y += 6;
  doc.setFont("ReportSans", "normal"); doc.setFontSize(9); doc.setTextColor(...ink);
  for (const disclaimer of result.payload.disclaimers) {
    const lines = doc.splitTextToSize(`• ${disclaimer}`, width - 28) as string[];
    if (y + lines.length * 5 > height - 18) { doc.addPage(); y = 22; }
    doc.text(lines, 14, y); y += lines.length * 5 + 2;
  }
  y += 8;
  const tables = tool4ReportDatasets(result), full = tool4Datasets(result);
  for (const [index, table] of tables.entries()) {
    const groups: string[][] = [];
    if (table.columns.length <= 5) groups.push(table.columns);
    else for (let offset = 1; offset < table.columns.length; offset += 4) groups.push([table.columns[0] ?? "", ...table.columns.slice(offset, offset + 4)]);
    for (const [groupIndex, columns] of groups.entries()) {
      if (y > height - 42) { doc.addPage(); y = 22; }
      doc.setFont("ReportSans", "bold"); doc.setFontSize(12); doc.setTextColor(...blue);
      const heading = doc.splitTextToSize(`${index + 1}. ${tool4DatasetName(table.name)} · ${table.rows.length} of ${full[index]?.rows.length ?? 0} records${groups.length > 1 ? ` · columns ${groupIndex + 1}/${groups.length}` : ""}`, width - 28) as string[];
      doc.text(heading, 14, y); y += heading.length * 5 + 3;
      autoTable(doc, {
        startY: y, margin: { left: 14, right: 14, top: 22, bottom: 18 }, head: [columns], body: table.rows.map((row) => columns.map((column) => row[column] == null ? "Not reported" : valueText(row[column]))),
        styles: { font: "ReportSans", fontSize: 9, cellPadding: 2.5, overflow: "linebreak", valign: "top", textColor: ink, lineColor: line, lineWidth: 0.1 },
        headStyles: { fillColor: blue, textColor: [255, 255, 255], fontStyle: "bold", fontSize: 8 }, alternateRowStyles: { fillColor: stripe }, rowPageBreak: "avoid", showHead: "everyPage",
        columnStyles: Object.fromEntries(columns.map((_, columnIndex) => [columnIndex, { cellWidth: (width - 28) / columns.length }])),
      });
      y = last() + 12;
    }
  }
  const pages = doc.getNumberOfPages();
  for (let page = 1; page <= pages; page++) {
    doc.setPage(page); doc.setFont("ReportSans", "normal"); doc.setFontSize(8); doc.setTextColor(...ink);
    if (page > 1) doc.text("The Reading Frame V2 · Tool 4 · AMR Analysis", 14, 12);
    doc.text("Research Use Only · Computational predictions require laboratory AST verification", 14, height - 9);
    doc.text(`${page} / ${pages}`, width - 14, height - 9, { align: "right" });
  }
  doc.setProperties({ title: "AMR Analysis", author: "The Reading Frame V2", subject: "Tool 4 computational AMR results" });
  return new Uint8Array(doc.output("arraybuffer"));
}

const safeId = (value: string) => value.replace(/[^A-Za-z0-9_-]/g, "_");
export async function tool4File(result: Tool4Export, format: Exclude<ExportFormat, "fasta"> | "fasta", date = new Date().toISOString()): Promise<DownloadFile> {
  const base = `amr_${safeId(result.payload.analysis_id)}`;
  if (format === "pdf") return { filename: `${base}_report.pdf`, blob: new Blob([new Uint8Array(await tool4Pdf(result, date)).buffer], { type: "application/pdf" }) };
  if (format === "fasta") return { filename: `${base}_submitted_sequence.fasta`, blob: new Blob([tool4Fasta(result)], { type: "text/plain;charset=utf-8" }) };
  return { filename: `${base}${format === "html" ? "_report" : "_response"}.${format}`, blob: new Blob([format === "json" ? JSON.stringify(result.payload, null, 2) : tool4Html(result, date)], { type: format === "json" ? "application/json;charset=utf-8" : "text/html;charset=utf-8" }) };
}

export async function tool4Zip(result: Tool4Export): Promise<DownloadFile> {
  const { zipSync } = await import("fflate");
  const date = new Date().toISOString(), encoder = new TextEncoder();
  const entries: Record<string, Uint8Array> = {};
  for (const format of ["json", "html", "pdf", "fasta"] as const) {
    const file = await tool4File(result, format, date);
    entries[`${format === "json" ? "data" : format === "fasta" ? "sequences" : "reports"}/${file.filename}`] = new Uint8Array(await file.blob.arrayBuffer());
  }
  for (const table of tool4Datasets(result)) entries[`tables/${table.name}.csv`] = encoder.encode(csvText(table));
  entries["README.md"] = encoder.encode(`# The Reading Frame V2 · Tool 4 AMR Analysis\n\nGenerated: ${date} (UTC)\nMode: ${result.mode}\nAnalysis ID: ${result.payload.analysis_id}\n\nComputational resistance prediction only. This is not laboratory antimicrobial susceptibility testing (AST).\n\ndata/ contains the complete original analysis response. tables/ contains every returned record; nested object fields use dotted names and arrays remain JSON. sequences/ contains the submitted nucleotide FASTA. reports/ contains preview PDF/HTML reports limited to ${AMR_REPORT_ROW_LIMIT} rows per table and ${AMR_REPORT_CELL_LIMIT} characters per cell, with omissions marked. JSON and CSV retain complete values without recalculation.\n`);
  entries["manifest.json"] = encoder.encode(JSON.stringify({ tool: "AMR Analysis", tool_number: 4, mode: result.mode, generated_at: date, analysis_id: result.payload.analysis_id, report_row_limit: AMR_REPORT_ROW_LIMIT, report_cell_limit: AMR_REPORT_CELL_LIMIT, files: [...Object.keys(entries), "manifest.json"] }, null, 2));
  const bytes = zipSync(entries, { level: 6 });
  return { filename: `TheReadingFrame_Tool4_AMR_Results_${date.slice(0, 10)}.zip`, blob: new Blob([new Uint8Array(bytes).buffer], { type: "application/zip" }) };
}
