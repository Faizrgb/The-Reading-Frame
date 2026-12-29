import { csvText, escapeHtml, valueText, type Dataset } from "./tool1-export-data";
import { isResultObject, resultLabel } from "./translation-presentation";
import type { TranslationResult } from "./translation-request";

export { csvText };
export const REPORT_ROW_LIMIT = 100;
export const REPORT_CELL_LIMIT = 420;
export const translationTitle = "DNA → Protein Translation";

/** Export traversal is independent of presentation pagination. Keep original keys and values. */
export function translationDatasets(result: TranslationResult): Dataset[] {
  const tables: Dataset[] = [];
  const add = (name: string, rows: Record<string, unknown>[]) => {
    if (rows.length) tables.push({ name, rows, columns: [...new Set(rows.flatMap(Object.keys))] });
  };
  const visit = (value: unknown, path: string) => {
    if (Array.isArray(value)) {
      add(path, value.map((entry) => isResultObject(entry) ? entry : { value: entry }));
      value.forEach((entry, index) => {
        if (isResultObject(entry)) Object.entries(entry).forEach(([key, nested]) => {
          if (Array.isArray(nested) || isResultObject(nested)) visit(nested, `${path}_record_${index + 1}_${key}`);
        });
      });
    } else if (isResultObject(value)) {
      add(`${path}_metadata`, Object.entries(value).filter(([, entry]) => !Array.isArray(entry) && !isResultObject(entry)).map(([field, entry]) => ({ field, value: entry })));
      Object.entries(value).forEach(([key, entry]) => { if (Array.isArray(entry) || isResultObject(entry)) visit(entry, `${path}_${key}`); });
    }
  };
  const payload = { ...result.payload } as Record<string, unknown>;
  // Omit only byte-equivalent alias tables; full JSON retains every original field.
  for (const [primary, alias] of [["orfs", "all_orfs"], ["landscape_tracks", "six_frame_tracks"], ["gc_density_bins", "binned_gc_density"], ["codon_usage", "codon_usage_analysis"], ["multi_code_comparison", "genetic_code_comparison"]]) {
    if (primary && alias && primary in payload && alias in payload && JSON.stringify(payload[primary]) === JSON.stringify(payload[alias])) delete payload[alias];
  }
  visit(payload, "translation");
  return tables;
}

export function translationSummary(result: TranslationResult): [string, unknown][] {
  return Object.entries(result.payload).filter(([, entry]) => !Array.isArray(entry) && !isResultObject(entry)).map(([key, entry]) => [resultLabel(key), entry]);
}

export function reportValue(value: unknown): string {
  const text = value == null ? "Not reported" : valueText(value);
  return Array.from(text).length > REPORT_CELL_LIMIT ? Array.from(text).slice(0, REPORT_CELL_LIMIT).join("") + " … [complete value in JSON/CSV]" : text;
}

/** Only explicitly returned protein_sequence fields qualify, never nucleotide fields. */
export function translationFasta(result: TranslationResult): string | null {
  const payload = result.payload as Record<string, unknown>;
  const records: string[] = [];
  const seen = new Set<string>();
  const header = (value: unknown) => valueText(value).replace(/[\r\n>]/g, " ").trim();
  for (const source of ["frames", "orfs", "all_orfs"]) {
    const entries = payload[source];
    if (!Array.isArray(entries)) continue;
    entries.forEach((entry, index) => {
      if (!isResultObject(entry) || typeof entry['protein_sequence'] !== "string" || !entry['protein_sequence'].length) return;
      const metadata = ["frame", "strand", "orf_id", "status", "nt_start", "nt_end"].filter((key) => entry[key] != null).map((key) => `${key}=${header(entry[key])}`);
      const kind = source === "frames" ? "reading_frame" : "orf";
      const fingerprint = JSON.stringify([kind, metadata, entry['protein_sequence']]);
      if (seen.has(fingerprint)) return;
      seen.add(fingerprint);
      const origin = ["sequence_id", "translation_id", "analysis_id"].filter((key) => payload[key] != null).map((key) => `${key}=${header(payload[key])}`);
      records.push(`>${kind}_${index + 1} molecule=protein ${[...origin, ...metadata].join(" ")}\n${entry['protein_sequence'].match(/.{1,80}/g)?.join("\n") ?? entry['protein_sequence']}\n`);
    });
  }
  return records.length ? records.join("") : null;
}

export function reportDatasets(result: TranslationResult): Dataset[] {
  return translationDatasets(result).map((table) => ({ ...table, rows: table.rows.slice(0, REPORT_ROW_LIMIT).map((row) => Object.fromEntries(Object.entries(row).map(([key, value]) => {
    return [key, reportValue(value)];
  }))) }));
}

export function translationHtml(result: TranslationResult, generatedAt: string): string {
  const full = translationDatasets(result);
  const sections = reportDatasets(result).map((table, index) => `<section><h2>${escapeHtml(resultLabel(table.name.replace(/^translation_/, "")))}</h2><p>${table.rows.length} of ${full[index]?.rows.length ?? 0} records shown</p><div class="table-wrap"><table><thead><tr>${table.columns.map((key) => `<th>${escapeHtml(resultLabel(key))}<small>${escapeHtml(key)}</small></th>`).join("")}</tr></thead><tbody>${table.rows.map((row) => `<tr>${table.columns.map((key) => `<td>${escapeHtml(row[key] ?? "Not reported")}</td>`).join("")}</tr>`).join("")}</tbody></table></div></section>`).join("");
  return `<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>${translationTitle} | The Reading Frame V2</title><style>
  :root{--ink:#172b3a;--blue:#235b85;--teal:#236b69;--line:#d9e3ea;--stripe:#f2f6f9;--paper:#fff}*{box-sizing:border-box}body{margin:0;background:var(--paper);color:var(--ink);font:14px/1.6 Arial,sans-serif}main{max-width:1100px;margin:auto;padding:32px 24px}header{border-top:5px solid var(--teal);border-bottom:1px solid var(--line)}h1{font-size:28px}h2{color:var(--blue);font-size:18px;overflow-wrap:anywhere}section{margin:28px 0}.table-wrap{overflow:auto}table{border-collapse:collapse;width:100%;font-size:12px}th,td{text-align:left;vertical-align:top;padding:8px;border:1px solid var(--line);min-width:110px;overflow-wrap:anywhere;white-space:pre-wrap}th{color:var(--blue);background:var(--stripe)}small{display:block;font-weight:normal}tr:nth-child(even){background:var(--stripe)}footer{border-top:1px solid var(--line);padding-top:16px}@media(max-width:600px){main{padding:20px 14px}}@media print{@page{size:A4 landscape;margin:12mm}main{max-width:none;padding:0}.table-wrap{overflow:visible}table{table-layout:fixed;font-size:9px}th,td{min-width:0;padding:4px}thead{display:table-header-group}tr{break-inside:avoid}h2{break-after:avoid}*{print-color-adjust:exact;-webkit-print-color-adjust:exact}}
  </style></head><body><main><header><p>THE READING FRAME V2 · Tool 2 · ${result.kind === "advanced" ? "Research" : "Baseline"}</p><h1>${translationTitle}</h1><p>Generated ${escapeHtml(generatedAt)} (UTC)</p><p>Backend-reported values, original units and coordinates. No scientific values recalculated. Missing values: Not reported.</p><p>Report preview: at most ${REPORT_ROW_LIMIT} rows per table and ${REPORT_CELL_LIMIT} characters per cell. Complete data, including all coordinate maps, is retained in JSON and the ZIP's CSV tables.</p></header><section><h2>Translation Summary and Metadata</h2><table><tbody>${translationSummary(result).map(([key, value]) => `<tr><th>${escapeHtml(key)}</th><td>${escapeHtml(reportValue(value))}</td></tr>`).join("")}</tbody></table></section>${sections}<footer>The Reading Frame V2 · Translation analysis · Interpret results with returned warnings and provenance.</footer></main></body></html>`;
}