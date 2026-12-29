import type { AMRAnalysisResponse } from "./api";
import { csvText, escapeHtml, valueText, type Dataset } from "./tool1-export-data";

export { csvText };
export const AMR_REPORT_ROW_LIMIT = 25;
export const AMR_REPORT_CELL_LIMIT = 420;

export type Tool4Export = {
  payload: AMRAnalysisResponse;
  sequence: string;
  contig: string;
  mode: "baseline" | "advanced";
};

const isObject = (value: unknown): value is Record<string, unknown> => Boolean(value && typeof value === "object" && !Array.isArray(value));
const flatten = (value: Record<string, unknown>, prefix = ""): Record<string, unknown> => {
  const row: Record<string, unknown> = {};
  for (const [key, nested] of Object.entries(value)) {
    const path = prefix ? `${prefix}.${key}` : key;
    if (isObject(nested)) Object.assign(row, flatten(nested, path));
    else row[path] = nested;
  }
  return row;
};

/** Every returned record is retained. Nested objects use dotted field names; arrays
 * remain JSON in their original field. No scores, coverage or phenotypes are derived. */
export function tool4Datasets(result: Tool4Export): Dataset[] {
  const payload = result.payload;
  const tables: Dataset[] = [];
  const add = (name: string, records: Record<string, unknown>[]) => {
    if (!records.length) return;
    const rows = records.map((record) => flatten(record));
    tables.push({ name, rows, columns: [...new Set(rows.flatMap(Object.keys))] });
  };
  add("amr_analysis", [{ analysis_id: payload.analysis_id, manifest: payload.manifest, interpretation: payload.interpretation, disclaimers: payload.disclaimers }]);
  add("amr_reconciled_findings", payload.reconciled_findings as unknown as Record<string, unknown>[]);
  add("amr_normalized_evidence", payload.normalized_evidence as unknown as Record<string, unknown>[]);
  add("amr_raw_observations", payload.raw_observations as unknown as Record<string, unknown>[]);
  add("amr_interpretation_key_findings", payload.interpretation?.simple_mode?.key_findings as unknown as Record<string, unknown>[] ?? []);
  add("amr_interpretation_determinants", payload.interpretation?.advanced_mode?.determinants_breakdown as unknown as Record<string, unknown>[] ?? []);
  add("amr_interpretation_mutations", payload.interpretation?.advanced_mode?.mutations_breakdown ?? []);
  return tables;
}

export const tool4DatasetName = (name: string) => name.replace(/^amr_/, "").replace(/_/g, " ").replace(/\bamr\b/gi, "AMR").replace(/^./, (letter) => letter.toUpperCase());

export function tool4Summary(result: Tool4Export): [string, unknown][] {
  const { payload } = result;
  return [
    ["Analysis ID", payload.analysis_id],
    ["Final status", payload.manifest.final_status],
    ["Selected resources", payload.manifest.selected_resources],
    ["Completed resources", payload.manifest.completed_resources],
    ["Reconciled findings", payload.reconciled_findings.length],
    ["Normalized evidence records", payload.normalized_evidence.length],
    ["Raw observations", payload.raw_observations.length],
    ["Associated classes (backend interpretation)", payload.interpretation?.simple_mode?.drug_classes_associated],
    ["Started", payload.manifest.timestamp_start],
    ["Finished", payload.manifest.timestamp_end],
  ];
}

export function reportValue(value: unknown): string {
  const text = value == null ? "Not reported" : valueText(value);
  const characters = Array.from(text);
  return characters.length > AMR_REPORT_CELL_LIMIT ? `${characters.slice(0, AMR_REPORT_CELL_LIMIT).join("")} … [complete value in JSON/CSV]` : text;
}

export function tool4ReportDatasets(result: Tool4Export): Dataset[] {
  return tool4Datasets(result).map((table) => ({
    ...table,
    rows: table.rows.slice(0, AMR_REPORT_ROW_LIMIT).map((row) => Object.fromEntries(Object.entries(row).map(([key, value]) => [key, reportValue(value)]))),
  }));
}

export function tool4Fasta(result: Tool4Export): string {
  const input = result.sequence.trim();
  if (input.startsWith(">")) return `${input}\n`;
  const clean = (value: string) => value.replace(/[\r\n>]/g, " ").trim();
  const bases = input.replace(/\s+/g, "");
  return `>${clean(result.contig || "contig_1")} analysis_id=${clean(result.payload.analysis_id)} source=submitted_nucleotide_sequence\n${bases.match(/.{1,80}/g)?.join("\n") ?? bases}\n`;
}

export function tool4Html(result: Tool4Export, generatedAt: string): string {
  const full = tool4Datasets(result);
  const tables = tool4ReportDatasets(result);
  return `<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>AMR Analysis | The Reading Frame V2</title><style>
:root{--ink:#172b3a;--blue:#235b85;--teal:#236b69;--line:#d9e3ea;--stripe:#f2f6f9}*{box-sizing:border-box}body{margin:0;background:#fff;color:var(--ink);font:14px/1.6 Arial,sans-serif}main{max-width:1100px;margin:auto;padding:32px 24px}header{border-top:5px solid var(--teal);border-bottom:1px solid var(--line)}h1{font-size:28px}h2{color:var(--blue);font-size:18px;overflow-wrap:anywhere}section{margin:28px 0}.notice{border:1px solid var(--line);background:var(--stripe);padding:16px}.table-wrap{overflow:auto}table{border-collapse:collapse;width:100%;font-size:12px}th,td{text-align:left;vertical-align:top;padding:8px;border:1px solid var(--line);min-width:110px;overflow-wrap:anywhere;white-space:pre-wrap}th{color:var(--blue);background:var(--stripe)}small{display:block;font-weight:normal}tr:nth-child(even){background:var(--stripe)}footer{border-top:1px solid var(--line);padding-top:16px}@media(max-width:600px){main{padding:20px 14px}}@media print{@page{size:A4 landscape;margin:12mm}main{max-width:none;padding:0}.table-wrap{overflow:visible}table{table-layout:fixed;font-size:9px}th,td{min-width:0;padding:4px}thead{display:table-header-group}tr{break-inside:avoid}h2{break-after:avoid}*{print-color-adjust:exact;-webkit-print-color-adjust:exact}}</style></head><body><main><header><p>THE READING FRAME V2 · Tool 4 · ${result.mode === "advanced" ? "Research" : "Baseline"}</p><h1>Antimicrobial Resistance Analysis</h1><p>Generated ${escapeHtml(generatedAt)} (UTC)</p><p>Original backend-reported values and field names. No scientific values recalculated. Missing values: Not reported.</p><p>Report preview: at most ${AMR_REPORT_ROW_LIMIT} rows per table and ${AMR_REPORT_CELL_LIMIT} characters per cell. Complete data is retained in JSON, CSV and ZIP exports.</p></header><section class="notice"><h2>Prediction, not susceptibility testing</h2><p>Computational genotypic findings do not replace laboratory antimicrobial susceptibility testing (AST), establish gene expression or prove clinical resistance.</p></section><section><h2>Summary</h2><table><tbody>${tool4Summary(result).map(([key, value]) => `<tr><th>${escapeHtml(key)}</th><td>${escapeHtml(reportValue(value))}</td></tr>`).join("")}</tbody></table></section><section><h2>Backend disclaimers</h2><ul>${result.payload.disclaimers.map((item) => `<li>${escapeHtml(item)}</li>`).join("")}</ul></section>${tables.map((table, index) => `<section><h2>${escapeHtml(tool4DatasetName(table.name))}</h2><p>${table.rows.length} of ${full[index]?.rows.length ?? 0} records shown</p><div class="table-wrap"><table><thead><tr>${table.columns.map((column) => `<th>${escapeHtml(column.replace(/_/g, " "))}<small>${escapeHtml(column)}</small></th>`).join("")}</tr></thead><tbody>${table.rows.map((row) => `<tr>${table.columns.map((column) => `<td>${escapeHtml(row[column] ?? "Not reported")}</td>`).join("")}</tr>`).join("")}</tbody></table></div></section>`).join("")}<footer>The Reading Frame V2 · AMR Analysis · Research Use Only. Interpret genotypic findings with returned resource states, provenance and disclaimers.</footer></main></body></html>`;
}
