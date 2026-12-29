import type { AdvancedSequenceAnalyzeResponse, PairwiseAlignmentResponse, SequenceAnalyzeResponse } from "@/lib/api";

export type SequenceExport = { baseline?: SequenceAnalyzeResponse; advanced?: AdvancedSequenceAnalyzeResponse };
export type ExportResult = { kind: "sequence_analysis"; payload: SequenceExport } | { kind: "alignment"; payload: PairwiseAlignmentResponse };
export type Dataset = { name: string; columns: string[]; rows: Record<string, unknown>[] };
export type ExportPackage = { sequence?: ExportResult; alignment?: ExportResult };

export const label = (key: string) => key.replace(/_/g, " ");
export const datasetTitle = (name: string) => label(name.replace(/^sequence_analysis_/, "").replace(/^alignment_/, "").replace(/_summary$/, "")).replace(/\b(gc|at|dna|rna|csv)\b/gi, (s) => s.toUpperCase()).replace(/\bkmer\b/g, "K-mer");
export const valueText = (value: unknown): string => value == null ? "" : typeof value === "object" ? JSON.stringify(value) : String(value);
export const escapeHtml = (value: unknown) => valueText(value).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c] ?? c);
export function csvText(dataset: Dataset): string {
  const cell = (v: unknown) => `"${valueText(v).replace(/"/g, '""')}"`;
  return [dataset.columns.map(cell).join(","), ...dataset.rows.map((row) => dataset.columns.map((col) => cell(row[col])).join(","))].join("\r\n") + "\r\n";
}

/** Visit every payload field, without deriving biological values or dropping records.
 * Parent paths retain the index of nested records (e.g. enzyme result / fragment).
 * Original backend keys retain units and coordinate conventions in CSV headers. */
export function datasetsFor(result: ExportResult): Dataset[] {
  const datasets: Dataset[] = [];
  const add = (name: string, rows: Record<string, unknown>[]) => {
    if (!rows.length) return;
    const columns = Array.from(new Set(rows.flatMap((row) => Object.keys(row))));
    datasets.push({ name, columns, rows });
  };
  const flatten = (obj: Record<string, unknown>, prefix = ""): Record<string, unknown> => {
    const row: Record<string, unknown> = {};
    for (const [key, val] of Object.entries(obj)) {
      const name = prefix ? `${prefix}.${key}` : key;
      if (val && typeof val === "object" && !Array.isArray(val)) Object.assign(row, flatten(val as Record<string, unknown>, name));
      else if (prefix || !Array.isArray(val) || !val.some((v) => v && typeof v === "object")) row[name] = val;
    }
    return row;
  };
  const visit = (value: unknown, path: string) => {
    if (Array.isArray(value)) {
      if (!value.length) return;
      if (value.every((v) => v && typeof v === "object" && !Array.isArray(v))) {
        add(path, value.map((v) => flatten(v as Record<string, unknown>)));
        value.forEach((v, i) => Object.entries(v as Record<string, unknown>).forEach(([k, nested]) => {
          if (Array.isArray(nested) && nested.some((n) => n && typeof n === "object")) visit(nested, `${path}_record_${i + 1}_${k}`);
        }));
      } else add(path, value.map((v) => ({ value: v })));
      return;
    }
    if (value && typeof value === "object") {
      const entries = Object.entries(value);
      add(`${path}_summary`, entries.filter(([, v]) => v == null || typeof v !== "object" || (Array.isArray(v) && !v.length)).map(([field, v]) => ({ field, value: v })));
      entries.forEach(([key, v]) => { if (v && typeof v === "object") visit(v, `${path}_${key}`); });
    }
  };
  visit(result.payload, result.kind);
  return datasets;
}

export function fastaFor(result: ExportResult): string | null {
  const header = (v: string) => v.replace(/[\r\n>]/g, " ").trim();
  const wrap = (sequence: string) => sequence.match(/.{1,80}/g)?.join("\n") ?? sequence;
  if (result.kind === "alignment") {
    const p = result.payload;
    if (!p.aligned_sequence_a || !p.aligned_sequence_b) return null;
    return `>${header(p.sequence_a_id ?? "sequence_A")} role=sequence_A alignment=${header(p.alignment_id)}\n${wrap(p.aligned_sequence_a)}\n>${header(p.sequence_b_id ?? "sequence_B")} role=sequence_B alignment=${header(p.alignment_id)}\n${wrap(p.aligned_sequence_b)}\n`;
  }
  const p = result.payload.baseline ?? result.payload.advanced;
  if (!p?.clean_sequence) return null;
  return `>${header(p.sequence_id)} analysis=${header(p.analysis_id)} normalized_input\n${wrap(p.clean_sequence)}\n`;
}

export const reportTitle = (result: ExportResult) => result.kind === "alignment" ? "Pairwise Sequence Alignment" : result.payload.advanced ? "Sequence Analysis · Composition and Research" : "Sequence Analysis · Composition";

/** Summary labels add units only where the response contract specifies them. */
export function reportSummary(result: ExportResult): [string, unknown][] {
  if (result.kind === "alignment") {
    const p = result.payload;
    return [["Alignment identifier", p.alignment_id], ["Sequence A identifier", p.sequence_a_id], ["Sequence B identifier", p.sequence_b_id], ["Method / orientation", [p.algorithm, p.alignment_type, p.orientation].filter(Boolean).join(" / ")], ["Identity (%)", p.identity_percent], ["Similarity (%)", p.similarity_percent], ["Gaps (%)", p.gap_percent], ["Alignment length (columns)", p.alignment_length], ["Score", p.score]];
  }
  const p = result.payload.advanced ?? result.payload.baseline;
  return [["Sequence identifier", p?.sequence_id], ["Analysis identifier", p?.analysis_id], ["Normalized length (nt)", p?.length], ["GC (%)", result.payload.advanced?.gc_percent ?? result.payload.baseline?.composition?.gc_pct], ["AT (%)", result.payload.advanced?.at_percent ?? result.payload.baseline?.composition?.at_pct]];
}

export function htmlReport(result: ExportResult, generatedAt: string): string {
  const datasets = datasetsFor(result);
  const title = reportTitle(result);
  const sections = datasets.map((d, i) => `<section id="section-${i + 1}"><h2>${i + 1}. ${escapeHtml(datasetTitle(d.name))}</h2><p class="count">${d.rows.length} exported records</p><details open><summary>Data table</summary><div class="table-wrap"><table><thead><tr>${d.columns.map((c) => `<th scope="col">${escapeHtml(label(c))}<small>${escapeHtml(c)}</small></th>`).join("")}</tr></thead><tbody>${d.rows.map((row) => `<tr>${d.columns.map((c) => `<td>${row[c] == null ? '<span class="missing">Not reported</span>' : escapeHtml(row[c])}</td>`).join("")}</tr>`).join("")}</tbody></table></div></details></section>`).join("");
  const summary = `<section aria-label="Key results"><h2>Summary</h2><table><tbody>${reportSummary(result).map(([key, value]) => `<tr><th scope="row">${escapeHtml(key)}</th><td>${value == null ? "Not reported" : escapeHtml(value)}</td></tr>`).join("")}</tbody></table></section>`;
  return `<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>${escapeHtml(title)} | The Reading Frame</title><style>
  :root{--ink:#172b3a;--blue:#235b85;--teal:#236b69;--line:#d9e3ea;--stripe:#f2f6f9}*{box-sizing:border-box}body{margin:0;background:#fff;color:var(--ink);font:15px/1.6 Arial,sans-serif}main{max-width:1100px;margin:auto;padding:40px 24px}header{border-top:5px solid var(--teal);border-bottom:1px solid var(--line);padding:22px 0}h1{font-size:30px;line-height:1.25}h2{font-size:19px;color:var(--blue);overflow-wrap:anywhere}h3{font-size:16px}section{margin:32px 0}nav{margin:24px 0;padding:16px;background:var(--stripe)}nav ol{columns:2}a{color:var(--blue)}.table-wrap{overflow:auto}table{width:100%;border-collapse:collapse;font-size:13px}th,td{padding:9px 11px;border-bottom:1px solid var(--line);text-align:left;vertical-align:top;overflow-wrap:anywhere;min-width:100px}th{background:#eaf1f6;color:var(--blue)}th small{display:block;font-size:10px;font-weight:normal}tr:nth-child(even){background:var(--stripe)}summary{cursor:pointer;color:var(--teal)}.count,.missing,footer{color:#526574}.count{font-size:12px}footer{border-top:1px solid var(--line);padding-top:18px;font-size:12px}@media(max-width:600px){nav ol{columns:1}main{padding:20px 14px}}@media print{@page{size:A4 landscape;margin:12mm}body{font-size:11px}main{max-width:none;padding:0}nav,summary{display:none}details{display:block}details>*{display:block!important}.table-wrap{overflow:visible}table{font-size:9px;table-layout:fixed}th,td{min-width:0;padding:5px}thead{display:table-header-group}tr{break-inside:avoid}h2{break-after:avoid}*{print-color-adjust:exact;-webkit-print-color-adjust:exact}}
  </style></head><body><main><header><p>THE READING FRAME V2 · Tool 1</p><h1>${escapeHtml(title)}</h1><p>Generated ${escapeHtml(generatedAt)} (UTC)</p><p>Backend-derived results. Original field names retain units and coordinate indexing; blank CSV cells mean not reported. No scientific values are recalculated.</p></header>${summary}<nav aria-label="Report contents"><h2>Contents</h2><ol>${datasets.map((d, i) => `<li><a href="#section-${i + 1}">${escapeHtml(datasetTitle(d.name))}</a></li>`).join("")}</ol></nav>${sections}<footer>The Reading Frame V2 · From Sequence to Biological Insight · Research documentation. Interpret findings with the returned warnings, parameters and provenance.</footer></main></body></html>`;
}

export function isCurrentResult(current: string, requested: unknown, pending: boolean, error: boolean): boolean {
  return current === requested && !pending && !error;
}