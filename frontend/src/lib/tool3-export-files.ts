import { csvText, datasetName, reportDatasets, reportValue, tool3Charts, tool3Datasets, tool3Fasta, tool3Html, tool3Prefix, tool3Summary, tool3Title, exportLabel, REPORT_CELL_LIMIT, REPORT_ROW_LIMIT, type ChartSeries, type Tool3Export } from "./tool3-export-data";
import { valueText } from "./tool1-export-data";
import { deliverFile, csvFile, type DownloadFile, type ExportFormat } from "./tool1-export-files";
export { deliverFile, csvFile };

type RGB = [number, number, number];
const ink: RGB = [23, 43, 58], blue: RGB = [35, 91, 133], line: RGB = [217, 227, 234], stripe: RGB = [242, 246, 249];
let fonts: Promise<string[]> | undefined;
async function reportFonts() {
  fonts ??= Promise.all(["ReportSans.ttf", "ReportSans-Bold.ttf"].map(async (file) => {
    const response = await fetch(`/fonts/${file}`);
    if (!response.ok) throw new Error("Report fonts could not be loaded. Please retry.");
    const bytes = new Uint8Array(await response.arrayBuffer());
    let binary = "";
    for (let o = 0; o < bytes.length; o += 8192) binary += String.fromCharCode(...bytes.subarray(o, o + 8192));
    return btoa(binary);
  })).catch((error: unknown) => { fonts = undefined; throw error; });
  return fonts;
}

type Doc = InstanceType<typeof import("jspdf").jsPDF>;
const fmt = (n: number) => Number.isInteger(n) ? String(n) : n.toPrecision(4);
function drawChart(doc: Doc, s: ChartSeries, x: number, y: number, w: number, h: number) {
  const xs = s.points.map((p) => p[0]), ys = s.points.map((p) => p[1]);
  const [x0, x1, y0, y1] = [Math.min(...xs), Math.max(...xs), Math.min(...ys), Math.max(...ys)];
  const L = x + 18, B = y + h - 10, W = w - 20, H = h - 18;
  const sx = (v: number) => L + ((v - x0) / (x1 - x0 || 1)) * W;
  const sy = (v: number) => B - ((v - y0) / (y1 - y0 || 1)) * H;
  doc.setFont("ReportSans", "bold"); doc.setFontSize(10); doc.setTextColor(...blue);
  doc.text(`${s.title} · ${s.points.length} returned points`, x, y);
  doc.setDrawColor(...line); doc.setLineWidth(0.2); doc.rect(L, B - H, W, H);
  if (y0 < 0 && y1 > 0) { doc.setLineDashPattern([1, 1], 0); doc.line(L, sy(0), L + W, sy(0)); doc.setLineDashPattern([], 0); }
  doc.setDrawColor(...blue); doc.setLineWidth(0.4);
  for (let i = 1; i < s.points.length; i++) { const a = s.points[i - 1]!, b = s.points[i]!; doc.line(sx(a[0]), sy(a[1]), sx(b[0]), sy(b[1])); }
  doc.setFont("ReportSans", "normal"); doc.setFontSize(7); doc.setTextColor(...ink);
  doc.text(fmt(y1), L - 1, B - H + 2, { align: "right" }); doc.text(fmt(y0), L - 1, B, { align: "right" });
  doc.text(fmt(x0), L, B + 4); doc.text(fmt(x1), L + W, B + 4, { align: "right" });
  doc.text(`${s.xLabel} (x) · ${s.yLabel} (y)`, L + W / 2, B + 8, { align: "center" });
}

export async function pdfReport(e: Tool3Export, generatedAt: string): Promise<Uint8Array> {
  const [{ jsPDF }, { default: autoTable }, loaded] = await Promise.all([import("jspdf"), import("jspdf-autotable"), reportFonts()]);
  const doc = new jsPDF({ unit: "mm", format: "a4", orientation: "landscape", compress: true });
  loaded.forEach((font, i) => { const f = i ? "ReportSans-Bold.ttf" : "ReportSans.ttf"; doc.addFileToVFS(f, font); doc.addFont(f, "ReportSans", i ? "bold" : "normal"); });
  const width = doc.internal.pageSize.getWidth(), height = doc.internal.pageSize.getHeight();
  const title = tool3Title(e);
  const last = () => (doc as Doc & { lastAutoTable?: { finalY: number } }).lastAutoTable?.finalY ?? 0;
  doc.setFont("ReportSans", "bold"); doc.setTextColor(...ink); doc.setFontSize(24); doc.text("The Reading Frame V2", 14, 24);
  doc.setFontSize(16); doc.setTextColor(...blue); doc.text(title, 14, 37);
  doc.setFont("ReportSans", "normal"); doc.setFontSize(10); doc.setTextColor(...ink);
  doc.text(`Tool 3 · ${e.mode === "advanced" ? "Research Mode" : "Baseline"} · Generated ${generatedAt} (UTC)`, 14, 47);
  doc.text("Backend-reported results. No scientific values recalculated. Original field names preserve units. Missing values: Not reported.", 14, 56);
  doc.text(`Report preview: ${REPORT_ROW_LIMIT} rows/table, ${REPORT_CELL_LIMIT} characters/cell. Complete values and records remain in JSON/CSV/ZIP.`, 14, 63);
  autoTable(doc, {
    startY: 72, margin: { left: 14, right: 14, top: 22, bottom: 18 }, head: [["Summary", "Backend-reported value"]],
    body: tool3Summary(e).map(([k, v]) => [k, reportValue(v)]),
    styles: { font: "ReportSans", fontSize: 10, cellPadding: 2, textColor: ink, overflow: "linebreak" },
    headStyles: { fillColor: blue, fontStyle: "bold" }, alternateRowStyles: { fillColor: stripe }, columnStyles: { 0: { cellWidth: 76 } }, rowPageBreak: "avoid",
  });
  let y = last() + 12;
  const charts = tool3Charts(e);
  if (charts.length) { doc.addPage(); y = 24; }
  for (const chart of charts) {
    if (y + 62 > height - 18) { doc.addPage(); y = 24; }
    drawChart(doc, chart, 14, y, width - 28, 58); y += 70;
  }
  const tables = reportDatasets(e), full = tool3Datasets(e);
  for (const [index, t] of tables.entries()) {
    const groups: string[][] = [];
    if (t.columns.length <= 6) groups.push(t.columns);
    else for (let i = 1; i < t.columns.length; i += 5) groups.push([t.columns[0] ?? "", ...t.columns.slice(i, i + 5)]);
    for (const [gi, columns] of groups.entries()) {
      if (y > height - 42) { doc.addPage(); y = 22; }
      doc.setFont("ReportSans", "bold"); doc.setFontSize(12); doc.setTextColor(...blue);
      const heading = doc.splitTextToSize(`${index + 1}. ${datasetName(e, t.name)} · ${t.rows.length} of ${full[index]?.rows.length ?? 0} records${groups.length > 1 ? ` · columns ${gi + 1}/${groups.length}` : ""}`, width - 28) as string[];
      doc.text(heading, 14, y); y += heading.length * 5 + 3;
      autoTable(doc, {
        startY: y, margin: { left: 14, right: 14, top: 22, bottom: 18 },
        head: [columns.map(exportLabel)], body: t.rows.map((r) => columns.map((c) => r[c] == null ? "Not reported" : valueText(r[c]))),
        styles: { font: "ReportSans", fontSize: 9, cellPadding: 2.5, overflow: "linebreak", valign: "top", textColor: ink, lineColor: line, lineWidth: 0.1 },
        headStyles: { fillColor: blue, textColor: [255, 255, 255], fontStyle: "bold", fontSize: 8 }, alternateRowStyles: { fillColor: stripe },
        rowPageBreak: "avoid", showHead: "everyPage",
      });
      y = last() + 12;
    }
  }
  const pages = doc.getNumberOfPages();
  for (let p = 1; p <= pages; p++) {
    doc.setPage(p); doc.setFont("ReportSans", "normal"); doc.setFontSize(8); doc.setTextColor(...ink);
    if (p > 1) doc.text(`The Reading Frame V2 · Tool 3 · ${title}`, 14, 12);
    doc.text("From Sequence to Biological Insight · Backend notes, warnings and disclaimers retained", 14, height - 9);
    doc.text(`${p} / ${pages}`, width - 14, height - 9, { align: "right" });
  }
  doc.setProperties({ title, author: "The Reading Frame V2", subject: "Tool 3 scientific results" });
  return new Uint8Array(doc.output("arraybuffer"));
}

export async function tool3File(e: Tool3Export, format: ExportFormat, date = new Date().toISOString()): Promise<DownloadFile> {
  const base = `${tool3Prefix(e)}_${e.mode}`;
  const filename = `${base}${format === "pdf" || format === "html" ? "_report" : format === "fasta" ? "_sequence" : ""}.${format}`;
  if (format === "pdf") return { filename, blob: new Blob([new Uint8Array(await pdfReport(e, date)).buffer], { type: "application/pdf" }) };
  if (format === "fasta") {
    const text = tool3Fasta(e);
    if (!text) throw new Error("No single submitted protein sequence is available for FASTA export.");
    return { filename, blob: new Blob([text], { type: "text/plain;charset=utf-8" }) };
  }
  return { filename, blob: new Blob([format === "json" ? JSON.stringify(e.payload, null, 2) : tool3Html(e, date)], { type: format === "json" ? "application/json;charset=utf-8" : "text/html;charset=utf-8" }) };
}

export async function tool3Zip(e: Tool3Export): Promise<DownloadFile> {
  const { zipSync } = await import("fflate");
  const date = new Date().toISOString();
  const encoder = new TextEncoder();
  const entries: Record<string, Uint8Array> = {};
  for (const format of ["json", "html", "pdf", ...(tool3Fasta(e) ? ["fasta"] : [])] as ExportFormat[]) {
    const file = await tool3File(e, format, date);
    entries[`${format === "json" ? "data" : format === "fasta" ? "sequences" : "reports"}/${file.filename}`] = new Uint8Array(await file.blob.arrayBuffer());
  }
  for (const t of tool3Datasets(e)) entries[`tables/${t.name}.csv`] = encoder.encode(csvText(t));
  entries["README.md"] = encoder.encode(`# The Reading Frame V2 · Tool 3 · ${tool3Title(e)}

Generated: ${date} (UTC)
Mode: ${e.mode}

data/ holds the complete original backend response. tables/ holds every returned table as CSV. sequences/ holds the submitted protein sequence (when a single sequence was submitted). reports/ holds preview PDF/HTML reports.

Reports show at most ${REPORT_ROW_LIMIT} rows per table and ${REPORT_CELL_LIMIT} characters per cell; omissions are marked. JSON and CSV retain every returned record and value without recalculation. Original field names preserve units and indexing. Blank CSV cells mean missing/null; nested arrays/objects stay JSON inside cells. Nested filenames use 1-based export record indexes, not residue positions. Charts plot returned points only.${e.workflow === "structure" ? "\n\nStructure files are NOT included: this export contains search records and the resource URLs they report, not downloaded coordinates." : ""}
`);
  entries["manifest.json"] = encoder.encode(JSON.stringify({ tool: tool3Title(e), workflow: e.workflow, mode: e.mode, generated_at: date, analysis_id: e.payload['analysis_id'] ?? null, protein_id: e.payload['protein_id'] ?? null, report_row_limit: REPORT_ROW_LIMIT, report_cell_limit: REPORT_CELL_LIMIT, files: [...Object.keys(entries), "manifest.json"] }, null, 2));
  const bytes = zipSync(entries, { level: 6 });
  return { filename: `TheReadingFrame_Tool3_${e.workflow === "protein" ? "Protein" : "Structure"}_Results_${date.slice(0, 10)}.zip`, blob: new Blob([new Uint8Array(bytes).buffer], { type: "application/zip" }) };
}
