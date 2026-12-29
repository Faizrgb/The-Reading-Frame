import { csvText, escapeHtml, valueText, type Dataset } from "./tool1-export-data";
import { isResultObject } from "./translation-presentation";

export { csvText };
export const REPORT_ROW_LIMIT = 100;
export const REPORT_CELL_LIMIT = 420;

/** One completed, current Tool 3 result. Payload is the original backend response. */
export type Tool3Export = {
  workflow: "protein" | "structure";
  mode: "baseline" | "advanced";
  payload: Record<string, unknown>;
  /** Exactly what the user submitted (raw text or FASTA). */
  sequence: string;
  label?: string | null;
};
export type ChartSeries = { title: string; xLabel: string; yLabel: string; points: [number, number][] };

export const tool3Title = (e: Tool3Export) => e.workflow === "protein" ? "Protein Property Analysis" : "Structural Evidence Search";
export const tool3Prefix = (e: Tool3Export) => e.workflow === "protein" ? "protein" : "structure";
export const exportLabel = (key: string) => key.replace(/_/g, " ").replace(/\b(ph|pi|aa|id|url|cif|pdb)\b/gi, (s) => s.toUpperCase()).replace(/^./, (c) => c.toUpperCase());

const isFlat = (value: unknown) => isResultObject(value) && Object.values(value).every((v) => !Array.isArray(v) && !isResultObject(v));

/** Visits every returned field without recalculation; full precision and original keys are retained. */
export function tool3Datasets(e: Tool3Export): Dataset[] {
  const tables: Dataset[] = [];
  const add = (name: string, rows: Record<string, unknown>[]) => {
    if (rows.length) tables.push({ name, rows, columns: [...new Set(rows.flatMap(Object.keys))] });
  };
  const visit = (value: unknown, path: string) => {
    if (Array.isArray(value)) {
      add(path, value.map((entry) => isResultObject(entry) ? entry : { value: entry }));
      value.forEach((entry, index) => {
        if (isResultObject(entry)) Object.entries(entry).forEach(([key, nested]) => {
          if (Array.isArray(nested) ? nested.length > 0 : isResultObject(nested)) visit(nested, `${path}_record_${index + 1}_${key}`);
        });
      });
    } else if (isResultObject(value)) {
      const entries = Object.entries(value);
      // A keyed collection of flat records (e.g. residue groups) becomes one table with its key.
      if (entries.length && entries.every(([, v]) => isFlat(v))) { add(path, entries.map(([key, v]) => ({ key, ...(v as Record<string, unknown>) }))); return; }
      add(`${path}_metadata`, entries.filter(([, v]) => !Array.isArray(v) && !isResultObject(v)).map(([field, v]) => ({ field, value: v })));
      entries.forEach(([key, v]) => { if (Array.isArray(v) || isResultObject(v)) visit(v, `${path}_${key}`); });
    }
  };
  visit(e.payload, tool3Prefix(e));
  return tables;
}

export const datasetName = (e: Tool3Export, name: string) => exportLabel(name.replace(new RegExp(`^${tool3Prefix(e)}_`), "").replace(/(^|_)metadata$/, " summary").trim() || "summary");

export function reportValue(value: unknown): string {
  const text = value == null ? "Not reported" : valueText(value);
  const chars = Array.from(text);
  return chars.length > REPORT_CELL_LIMIT ? chars.slice(0, REPORT_CELL_LIMIT).join("") + " … [complete value in JSON/CSV]" : text;
}

export function reportDatasets(e: Tool3Export): Dataset[] {
  return tool3Datasets(e).map((t) => ({ ...t, rows: t.rows.slice(0, REPORT_ROW_LIMIT).map((row) => Object.fromEntries(Object.entries(row).map(([k, v]) => [k, reportValue(v)]))) }));
}

/** Top-level scalar fields only, as returned. */
export function tool3Summary(e: Tool3Export): [string, unknown][] {
  return Object.entries(e.payload).filter(([, v]) => !Array.isArray(v) && !isResultObject(v)).map(([k, v]) => [exportLabel(k), v]);
}

/** Submitted protein sequence only: header lines and whitespace removed, residues untouched. */
export function tool3Fasta(e: Tool3Export): string | null {
  const lines = e.sequence.split(/\r?\n/);
  const inputHeader = lines.find((l) => l.startsWith(">"))?.slice(1).trim();
  if (lines.filter((l) => l.startsWith(">")).length > 1) return null;
  const residues = lines.filter((l) => !l.startsWith(">")).join("").replace(/\s+/g, "");
  if (!residues) return null;
  const clean = (v: unknown) => valueText(v).replace(/[\r\n>]/g, " ").trim();
  const id = clean(e.label || inputHeader?.split(/\s+/)[0] || e.payload['protein_id'] || "submitted_protein").replace(/\s+/g, "_");
  const meta = [["analysis_id", e.payload['analysis_id']], ["protein_id", e.payload['protein_id']], ["source_orf_id", e.payload['source_orf_id']], ["input_header", inputHeader]]
    .filter(([, v]) => v != null && v !== "").map(([k, v]) => `${k}=${clean(v)}`);
  return `>${id} molecule=protein source=submitted_sequence tool=TheReadingFrame_Tool3 ${tool3Title(e).replace(/\s+/g, "_")} mode=${e.mode}${meta.length ? " " + meta.join(" ") : ""}\n${residues.match(/.{1,80}/g)?.join("\n")}\n`;
}

const pts = (value: unknown, x: string, y: string): [number, number][] =>
  Array.isArray(value) ? value.filter(isResultObject).map((p) => [p[x], p[y]]).filter((p): p is [number, number] => typeof p[0] === "number" && typeof p[1] === "number") : [];

/** Plots of returned point arrays only; no smoothing or derived values. */
export function tool3Charts(e: Tool3Export): ChartSeries[] {
  if (e.workflow !== "protein") return [];
  const p = e.payload;
  const out: ChartSeries[] = [];
  const push = (s: ChartSeries) => { if (s.points.length >= 2) out.push(s); };
  const charge = isResultObject(p['charge_vs_ph']) ? p['charge_vs_ph'] : null;
  if (charge) push({ title: "Net charge vs. pH", xLabel: "pH", yLabel: "Net charge", points: pts(charge['points'], "ph", "charge") });
  push({ title: "Kyte–Doolittle hydropathy profile (baseline)", xLabel: "Residue position", yLabel: "Windowed hydropathy", points: pts(p['hydrophobicity_profile'], "position", "value") });
  if (Array.isArray(p['multi_scale_profiles'])) for (const s of p['multi_scale_profiles'].filter(isResultObject))
    push({ title: `${valueText(s['scale_name'])} hydropathy profile`, xLabel: "Residue position", yLabel: s['unit'] ? valueText(s['unit']) : "Scale value", points: pts(s['points'], "position", "value") });
  if (Array.isArray(p['hydrophobic_moments'])) for (const m of p['hydrophobic_moments'].filter(isResultObject))
    push({ title: `Hydrophobic moment · ${valueText(m['structural_context'])} (${valueText(m['angular_periodicity_deg'])}°)`, xLabel: "Residue position", yLabel: "Moment", points: pts(m['profile'], "position", "value") });
  return out;
}

const fmt = (n: number) => Number.isInteger(n) ? String(n) : n.toPrecision(4);
function svgChart(s: ChartSeries): string {
  const W = 900, H = 220, L = 60, B = 34, T = 10, R = 10;
  const xs = s.points.map((p) => p[0]), ys = s.points.map((p) => p[1]);
  const [x0, x1, y0, y1] = [Math.min(...xs), Math.max(...xs), Math.min(...ys), Math.max(...ys)];
  const sx = (v: number) => L + ((v - x0) / (x1 - x0 || 1)) * (W - L - R);
  const sy = (v: number) => T + (1 - (v - y0) / (y1 - y0 || 1)) * (H - T - B);
  const line = s.points.map((p, i) => `${i ? "L" : "M"}${sx(p[0]).toFixed(1)},${sy(p[1]).toFixed(1)}`).join("");
  const zero = y0 < 0 && y1 > 0 ? `<line x1="${L}" x2="${W - R}" y1="${sy(0)}" y2="${sy(0)}" stroke="#9aa9b5" stroke-dasharray="4 4"/>` : "";
  return `<figure><figcaption>${escapeHtml(s.title)} · ${s.points.length} returned points</figcaption><svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${escapeHtml(s.title)}"><rect x="${L}" y="${T}" width="${W - L - R}" height="${H - T - B}" fill="none" stroke="#d9e3ea"/>${zero}<path d="${line}" fill="none" stroke="#235b85" stroke-width="2"/><text x="${L}" y="${H - 18}" font-size="11">${fmt(x0)}</text><text x="${W - R}" y="${H - 18}" font-size="11" text-anchor="end">${fmt(x1)}</text><text x="${(W + L) / 2}" y="${H - 4}" font-size="11" text-anchor="middle">${escapeHtml(s.xLabel)}</text><text x="${L - 6}" y="${T + 10}" font-size="11" text-anchor="end">${fmt(y1)}</text><text x="${L - 6}" y="${H - B}" font-size="11" text-anchor="end">${fmt(y0)}</text><text x="12" y="${(H - B) / 2}" font-size="11" transform="rotate(-90 12 ${(H - B) / 2})" text-anchor="middle">${escapeHtml(s.yLabel)}</text></svg></figure>`;
}

export function tool3Html(e: Tool3Export, generatedAt: string): string {
  const full = tool3Datasets(e);
  const title = tool3Title(e);
  const charts = tool3Charts(e);
  const sections = reportDatasets(e).map((t, i) => `<section><h2>${escapeHtml(datasetName(e, t.name))}</h2><p>${t.rows.length} of ${full[i]?.rows.length ?? 0} records shown</p><div class="table-wrap"><table><thead><tr>${t.columns.map((k) => `<th>${escapeHtml(exportLabel(k))}<small>${escapeHtml(k)}</small></th>`).join("")}</tr></thead><tbody>${t.rows.map((r) => `<tr>${t.columns.map((k) => `<td>${escapeHtml(r[k] ?? "Not reported")}</td>`).join("")}</tr>`).join("")}</tbody></table></div></section>`).join("");
  return `<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>${title} | The Reading Frame V2</title><style>
  :root{--ink:#172b3a;--blue:#235b85;--teal:#236b69;--line:#d9e3ea;--stripe:#f2f6f9}*{box-sizing:border-box}body{margin:0;background:#fff;color:var(--ink);font:14px/1.6 Arial,sans-serif}main{max-width:1100px;margin:auto;padding:32px 24px}header{border-top:5px solid var(--teal);border-bottom:1px solid var(--line)}h1{font-size:28px}h2{color:var(--blue);font-size:18px;overflow-wrap:anywhere}section{margin:28px 0}figure{margin:18px 0;break-inside:avoid}figcaption{font-weight:bold;color:var(--blue)}svg{width:100%;height:auto;font-family:Arial,sans-serif;fill:var(--ink)}path{fill:none}.table-wrap{overflow:auto}table{border-collapse:collapse;width:100%;font-size:12px}th,td{text-align:left;vertical-align:top;padding:8px;border:1px solid var(--line);min-width:110px;overflow-wrap:anywhere;white-space:pre-wrap}th{color:var(--blue);background:var(--stripe)}small{display:block;font-weight:normal}tr:nth-child(even){background:var(--stripe)}footer{border-top:1px solid var(--line);padding-top:16px}@media(max-width:600px){main{padding:20px 14px}}@media print{@page{size:A4 landscape;margin:12mm}main{max-width:none;padding:0}.table-wrap{overflow:visible}table{table-layout:fixed;font-size:9px}th,td{min-width:0;padding:4px}thead{display:table-header-group}tr{break-inside:avoid}h2{break-after:avoid}*{print-color-adjust:exact;-webkit-print-color-adjust:exact}}
  </style></head><body><main><header><p>THE READING FRAME V2 · Tool 3 · ${e.mode === "advanced" ? "Research" : "Baseline"}</p><h1>${title}</h1><p>Generated ${escapeHtml(generatedAt)} (UTC)</p><p>Backend-reported values with original field names and units. No scientific values recalculated. Missing values: Not reported.</p><p>Report preview: at most ${REPORT_ROW_LIMIT} rows per table and ${REPORT_CELL_LIMIT} characters per cell. Complete data is retained in JSON and the ZIP's CSV tables.</p></header><section><h2>Summary</h2><table><tbody>${tool3Summary(e).map(([k, v]) => `<tr><th>${escapeHtml(k)}</th><td>${escapeHtml(reportValue(v))}</td></tr>`).join("")}</tbody></table></section>${charts.length ? `<section><h2>Charts</h2>${charts.map(svgChart).join("")}</section>` : ""}${sections}<footer>The Reading Frame V2 · ${title} · Interpret results with returned notes, warnings and disclaimers.</footer></main></body></html>`;
}
