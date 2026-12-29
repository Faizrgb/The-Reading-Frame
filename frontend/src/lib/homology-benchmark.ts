/** Pure helpers for the structural accuracy benchmark on a completed V2
 * modelling job. Nothing here computes a scientific value: every number shown
 * by the UI is taken verbatim from the backend response. */

import type {
  HomologyV2BenchmarkRequest,
  HomologyV2BenchmarkResult,
  HomologyV2JobStatusResponse,
  HomologyV2Report,
  ResidueQualityAndAccuracyPoint,
  StructuralAccuracyBenchmarkReport,
} from "./homology-v2-types";

export interface BenchmarkInputs {
  referencePdbId: string;
  referenceChainId: string;
  allowTemplateAsReference: boolean;
  runQmean: boolean;
  qmeanConsent: boolean;
  qmeanEmail: string;
  qmeanMethod: string;
}

const PDB_ID = /^[1-9][A-Z0-9]{3}$/;
const EMAIL = /^[^\s@]+@[^\s@]+\.[^\s@]+$/;

/** Build the benchmark request from user input, rejecting incomplete or
 * inconsistent selections instead of silently dropping them. */
export function benchmarkRequest(inputs: BenchmarkInputs): HomologyV2BenchmarkRequest {
  const pdb = inputs.referencePdbId.trim().toUpperCase();
  if (!PDB_ID.test(pdb)) throw new Error("Enter the experimental reference as a valid four-character PDB ID.");
  const chain = inputs.referenceChainId.trim().toUpperCase();
  if (!chain || /\s/.test(chain)) throw new Error("Enter the reference chain ID (for example A).");

  const body: HomologyV2BenchmarkRequest = {
    reference_pdb_id: pdb,
    reference_chain_id: chain,
    allow_template_as_reference: inputs.allowTemplateAsReference,
  };

  if (inputs.runQmean) {
    if (!inputs.qmeanConsent) {
      throw new Error("QMEAN requires your explicit consent: the model coordinates are uploaded to the external SWISS-MODEL service.");
    }
    const email = inputs.qmeanEmail.trim();
    if (!email) throw new Error("The SWISS-MODEL QMEAN service requires an email address before it will accept a submission.");
    if (!EMAIL.test(email)) throw new Error("Enter a valid email address for the SWISS-MODEL QMEAN submission.");
    body.run_qmean = true;
    body.qmean_user_consent = true;
    body.qmean_email = email;
    body.qmean_method = inputs.qmeanMethod;
  } else {
    body.run_qmean = false;
  }
  return body;
}

/** A benchmark answer belongs to one job and one generated structure only. */
export function benchmarkBelongsToJob(
  result: HomologyV2BenchmarkResult,
  job: Pick<HomologyV2JobStatusResponse, "job_id" | "generated_structure_id">,
): boolean {
  return result.job_id === job.job_id
    && !!result.generated_structure_id
    && result.generated_structure_id === job.generated_structure_id;
}

export interface BenchmarkCoverage {
  /** Share of the target supported by the template alignment (report field
   * sequence_coverage_percent). */
  templateSupportedCoveragePercent: number | null;
  /** Share of the target actually present in the model coordinates
   * (structural_validation.modelled_coverage_of_target_percent). */
  modelCompletenessPercent: number | null;
}

/** Template-supported coverage and model completeness are different quantities
 * and must never be merged into one number. */
export function benchmarkCoverage(report: HomologyV2Report | HomologyV2BenchmarkResult): BenchmarkCoverage {
  const validation = report.structural_validation;
  const modelled = validation && typeof validation.modelled_coverage_of_target_percent === "number"
    ? validation.modelled_coverage_of_target_percent
    : null;
  return {
    templateSupportedCoveragePercent: typeof report.sequence_coverage_percent === "number" ? report.sequence_coverage_percent : null,
    modelCompletenessPercent: modelled,
  };
}

/** Residue-level rows come from the accuracy benchmark when present, otherwise
 * from the independent-quality profile. */
export function benchmarkResiduePoints(result: HomologyV2BenchmarkResult): ResidueQualityAndAccuracyPoint[] {
  const fromBenchmark = result.accuracy_benchmark?.per_residue_comparison;
  if (Array.isArray(fromBenchmark) && fromBenchmark.length) return fromBenchmark;
  const fromQuality = result.independent_quality?.per_residue_profile;
  return Array.isArray(fromQuality) ? fromQuality : [];
}

/** Which experimental reference the benchmark actually compared against. */
export function benchmarkReference(benchmark: StructuralAccuracyBenchmarkReport): string {
  const pdb = benchmark.reference_pdb_id ?? "—";
  const auth = benchmark.reference_resolved_auth_chain_id ?? benchmark.reference_requested_chain_id ?? "—";
  const label = benchmark.reference_resolved_label_chain_id;
  return `${pdb} · author chain ${auth}${label ? ` · label ${label}` : ""}`;
}

/* ------------------------- residue quality colouring ------------------------ */

/** A local quality score (0–1) mapped to a colour. Returns null when the value
 * is missing so the viewer never paints an unmeasured residue. */
export function qualityColor(value: number | null | undefined): string | null {
  if (typeof value !== "number" || !Number.isFinite(value)) return null;
  const v = Math.min(Math.max(value, 0), 1);
  if (v >= 0.8) return "#166534";
  if (v >= 0.6) return "#65a30d";
  if (v >= 0.4) return "#ca8a04";
  if (v >= 0.2) return "#c2410c";
  return "#991b1b";
}

export const QUALITY_BANDS = [
  { color: "#166534", label: "0.80–1.00" },
  { color: "#65a30d", label: "0.60–0.79" },
  { color: "#ca8a04", label: "0.40–0.59" },
  { color: "#c2410c", label: "0.20–0.39" },
  { color: "#991b1b", label: "0.00–0.19" },
] as const;

/** Residue-level quality values handed to the shared 3D viewer. `values` is
 * keyed by model residue number as returned by the backend. */
export interface ResidueQuality {
  label: string;
  values: Record<string, number>;
  jobId: string;
  structureId: string;
}

/** Read a returned number without assuming the field exists or is numeric. */
export const numField = (source: Record<string, unknown> | null | undefined, key: string): number | null => {
  const value = source?.[key];
  return typeof value === "number" && Number.isFinite(value) ? value : null;
};

/** Read a returned string without assuming the field exists. */
export const strField = (source: Record<string, unknown> | null | undefined, key: string): string | null => {
  const value = source?.[key];
  return typeof value === "string" && value.trim() ? value : null;
};

/** Map model residue number -> local quality value, keeping only real numbers. */
export function qualityByResidue(points: ResidueQualityAndAccuracyPoint[], field: "actual_local_lddt" | "qmeandisco_local_score"): Record<string, number> {
  const map: Record<string, number> = {};
  for (const point of points) {
    const value = point[field];
    if (typeof value === "number" && Number.isFinite(value)) map[String(point.residue_number)] = value;
  }
  return map;
}

/** A short fingerprint of the inputs a benchmark was run with, so results can
 * be hidden as soon as the selection changes. */
export function benchmarkFingerprint(inputs: BenchmarkInputs): string {
  return JSON.stringify({
    referencePdbId: inputs.referencePdbId.trim().toUpperCase(),
    referenceChainId: inputs.referenceChainId.trim().toUpperCase(),
    allowTemplateAsReference: inputs.allowTemplateAsReference,
    runQmean: inputs.runQmean,
    qmeanConsent: inputs.qmeanConsent,
    qmeanEmail: inputs.qmeanEmail.trim(),
    qmeanMethod: inputs.qmeanMethod,
  });
}

/** Protein title of the template the job actually used, read from the job's
 * own evaluated candidates when the backend returned them. */
export function jobTemplateTitle(job: HomologyV2JobStatusResponse): string | null {
  const list = (job as unknown as { evaluated_candidates?: unknown }).evaluated_candidates;
  if (!Array.isArray(list)) return null;
  const rows = list.filter((row): row is Record<string, unknown> => !!row && typeof row === "object");
  const picked = rows.find((row) => row["selected"] === true) ?? rows[0];
  const title = picked?.["title"];
  return typeof title === "string" && title.trim() ? title.trim() : null;
}

/** Human-readable job label: protein, template, length, identity, date, short ID. */
export function jobLabel(job: HomologyV2JobStatusResponse): string {
  const parts = [
    jobTemplateTitle(job) ?? "Untitled template",
    `${job.template_pdb_id}_${job.template_chain_id}`,
    `${job.target_length} aa`,
  ];
  if (typeof job.sequence_identity_percent === "number") parts.push(`${job.sequence_identity_percent}% identity`);
  if (job.created_at) parts.push(job.created_at.slice(0, 16).replace("T", " "));
  parts.push(job.job_id.slice(0, 8));
  return parts.join(" · ");
}

/** Case-insensitive match across every term against label, IDs and structure ID. */
export function jobMatches(job: HomologyV2JobStatusResponse, query: string): boolean {
  const terms = query.toLowerCase().split(/\s+/).filter(Boolean);
  if (!terms.length) return true;
  const hay = [jobLabel(job), job.job_id, job.generated_structure_id ?? "", job.selected_template].join(" ").toLowerCase();
  return terms.every((term) => hay.includes(term));
}
