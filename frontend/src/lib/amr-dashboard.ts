import type {
  AMRAnalysisResponse,
  AMRDetection,
  AMRGenomicContext,
  NormalizedSourceEvidence,
  ReconciledFinding,
} from "./api";
import { amrText } from "./amr-presentation";

export const AMR_RESOURCE_LABELS: Record<string, string> = {
  amrfinderplus: "NCBI AMRFinderPlus",
  card_rgi: "CARD / RGI",
  resfinder: "ResFinder / PointFinder",
  megares: "MEGARes",
};

const RESOURCE_ALIASES: Record<string, string> = {
  amrfinder: "amrfinderplus",
  ncbi_amrfinderplus: "amrfinderplus",
  card: "card_rgi",
  rgi: "card_rgi",
  pointfinder: "resfinder",
  resfinder_pointfinder: "resfinder",
};

export function amrResourceId(value: string | null | undefined): string {
  const id = (value ?? "").trim().toLowerCase();
  return RESOURCE_ALIASES[id] ?? id;
}

export function amrResourceLabel(id: string): string {
  return AMR_RESOURCE_LABELS[amrResourceId(id)] ?? id;
}

export function evidenceResourceId(evidence: NormalizedSourceEvidence): string {
  return amrResourceId(evidence.provenance.source_resource ?? evidence.provenance.resource);
}

export type FindingSupport = {
  finding: ReconciledFinding;
  evidence: NormalizedSourceEvidence[];
  resourceIds: string[];
  backendResourceIds: string[];
};

/** Uses only explicit backend reconciliation links and backend interpretation.
 * No gene-name, coordinate or reference-record matching is performed here. */
export function findingSupport(data: AMRAnalysisResponse, finding: ReconciledFinding): FindingSupport {
  const ids = new Set(finding.normalized_evidence_ids ?? []);
  const evidence = data.normalized_evidence.filter((item) => ids.has(item.evidence_id));
  const evidenceResources = [...new Set(evidence.map(evidenceResourceId).filter(Boolean))];
  const breakdown = data.interpretation?.advanced_mode?.determinants_breakdown?.find((item) => item.finding_id === finding.finding_id);
  const interpretedResources = (finding.supporting_resources ?? breakdown?.contributing_resources ?? []).map(amrResourceId).filter(Boolean);
  const relationshipResources = Object.keys(finding.relationships ?? {}).map(amrResourceId).filter(Boolean);
  const backendResourceIds = [...new Set(interpretedResources.length
    ? interpretedResources
    : relationshipResources.length ? relationshipResources : evidenceResources)];
  return { finding, evidence, resourceIds: [...new Set([...backendResourceIds, ...evidenceResources])], backendResourceIds };
}

export function supportInterpretation(support: FindingSupport): string {
  const names = support.backendResourceIds.map(amrResourceLabel);
  if (!names.length) return "Cross-resource support was not reported; linked source evidence may be incomplete.";
  if (names.length === 1) {
    return `Single-resource support: ${names[0]}. Multiple reference matches from this resource are not independent database confirmation.`;
  }
  return `Support from ${names.length} resources: ${names.join(", ")}. Backend concordance: ${amrText(support.finding.concordance).replace(/_/g, " ").toLowerCase()}.`;
}

export function locusKey(locus: AMRGenomicContext | null | undefined): string | null {
  if (!locus) return null;
  const contig = locus.contig?.trim();
  const feature = locus.feature_id?.trim();
  if (!contig && !feature && locus.start == null && locus.end == null) return null;
  return [contig ?? "", feature ?? "", locus.start ?? "", locus.end ?? "", locus.strand ?? ""].join(":");
}

export function locusText(locus: AMRGenomicContext | null | undefined): string {
  if (!locus) return "Not reported";
  const range = locus.start != null && locus.end != null ? `${locus.start}–${locus.end}` : "range not reported";
  return [locus.contig, range, locus.strand ? `strand ${locus.strand}` : null].filter(Boolean).join(" · ") || "Not reported";
}

export type AmrOverview = {
  sequenceId: string;
  contig: string | null;
  selected: number | null;
  completed: number | null;
  withDetections: number | null;
  completedWithoutDetections: number | null;
  uniqueDeterminants: number | null;
  uniqueLoci: number | null;
  reconciledFindings: number;
  rawReferenceMatches: number | null;
  positiveNormalizedEvidence: number | null;
};

export function amrOverview(data: AMRAnalysisResponse, resources: AmrResourceComparison[]): AmrOverview {
  const findings = data.reconciled_findings;
  const summary = data.manifest.authoritative_summary;
  const comparison = data.database_comparison ?? data.manifest.database_comparison;
  const input = data.normalized_evidence.find((item) => item.input)?.input;
  return {
    sequenceId: input?.sequence_id ?? data.manifest.input_id ?? "Not reported",
    contig: input?.contig ?? null,
    selected: data.manifest.selected_resources?.length ?? null,
    completed: data.manifest.completed_resources?.length ?? null,
    withDetections: comparison ? resources.filter((r) => r.execution === "COMPLETED_WITH_HITS").length : null,
    completedWithoutDetections: comparison ? resources.filter((r) => r.execution === "COMPLETED_NO_HITS").length : null,
    uniqueDeterminants: summary?.total_unique_candidate_determinants ?? null,
    uniqueLoci: summary?.total_deduplicated_loci ?? null,
    reconciledFindings: findings.length,
    rawReferenceMatches: summary?.total_raw_observations ?? data.manifest.raw_observation_count ?? null,
    positiveNormalizedEvidence: summary?.total_normalized_positive_evidence ?? null,
  };
}

export function submittedSequenceLength(sequence: string): number {
  return sequence.replace(/\r/g, "").split("\n")
    .filter((line) => !line.trimStart().startsWith(">"))
    .join("").replace(/\s+/g, "").length;
}

export type MetricSummary = {
  text: string;
  title: string;
  values: number[];
};

/** A display range, not a new scientific score. No coverage is inferred from lengths. */
export function metricSummary(values: (number | null | undefined)[], digits = 2): MetricSummary {
  const present = values.filter((value): value is number => typeof value === "number" && Number.isFinite(value));
  if (!present.length) return { text: "Not calculated", title: "The resource did not return this metric.", values: [] };
  const unique = [...new Set(present)];
  const first = unique[0];
  if (unique.length === 1 && first !== undefined) return { text: `${first}%`, title: "Returned value.", values: present };
  const minimum = Math.min(...unique);
  const maximum = Math.max(...unique);
  return {
    text: `${minimum.toFixed(digits)}–${maximum.toFixed(digits)}%`,
    title: `${present.length.toLocaleString()} returned records; minimum–maximum display range, not an aggregate score.`,
    values: present,
  };
}

export function detectionMetric(evidence: NormalizedSourceEvidence[], field: "identity" | "query_coverage" | "reference_coverage"): MetricSummary {
  return metricSummary(evidence.filter((item) => item.status === "REPORTED").map((item) => item.detection[field]));
}

export type AmrExecution = "COMPLETED_WITH_HITS" | "COMPLETED_NO_HITS" | "COMPLETED" | "FAILED" | "UNAVAILABLE" | "NOT_SELECTED" | "NOT_APPLICABLE" | "NOT_EXECUTED";

export type AmrResourceComparison = {
  id: string;
  label: string;
  execution: AmrExecution;
  outcome: string;
  engineVersion: string | null;
  databaseVersion: string | null;
  rawMatches: number | null;
  positiveHits: number | null;
  uniqueLoci: number | null;
  uniqueDeterminants: number | null;
  mainDeterminants: string[];
  identity: MetricSummary;
  queryCoverage: MetricSummary;
  referenceCoverage: MetricSummary;
  contributions: { findingId: string; determinant: string; relationship: string | null }[];
  evidence: NormalizedSourceEvidence[];
};

function resourceExecution(data: AMRAnalysisResponse, id: string): AmrExecution {
  const manifest = data.manifest;
  const selected = manifest.selected_resources ?? [];
  const applicable = manifest.applicable_resources ?? [];
  if (manifest.failed_resources?.includes(id)) return "FAILED";
  if (manifest.unavailable_resources?.includes(id)) return "UNAVAILABLE";
  if (manifest.completed_resources?.includes(id)) return "COMPLETED";
  if (!selected.includes(id)) return "NOT_SELECTED";
  if (selected.includes(id) && applicable.length > 0 && !applicable.includes(id)) return "NOT_APPLICABLE";
  return "NOT_EXECUTED";
}

export function executionText(state: AmrExecution): string {
  return state.replace(/_/g, " ").toLowerCase();
}

export function resourceOutcome(resource: AmrResourceComparison): string {
  if (resource.execution === "COMPLETED_NO_HITS") return "Completed — no qualifying AMR determinant reported.";
  if (resource.execution === "COMPLETED" && resource.evidence.some((item) => item.status === "NOT_REPORTED") && !resource.evidence.some((item) => item.status === "REPORTED")) return "Completed — no qualifying AMR determinant reported.";
  if (resource.execution === "FAILED") return "Failed — no evidence available from this resource.";
  if (resource.execution === "UNAVAILABLE") return "Unavailable — this resource did not evaluate the sequence.";
  if (resource.execution === "NOT_SELECTED") return "Not selected for this analysis.";
  if (resource.execution === "NOT_APPLICABLE") return "Not applicable to this input.";
  if (resource.execution === "NOT_EXECUTED") return "Not executed; no completion was reported.";
  return resource.evidence.some((item) => item.status === "REPORTED") ? "Completed with qualifying evidence." : "Completed — detection outcome not reported.";
}

export function amrDatabaseComparison(data: AMRAnalysisResponse): AmrResourceComparison[] {
  const manifest = data.manifest;
  const comparison = data.database_comparison ?? manifest.database_comparison;
  const ids = [...new Set([
    ...Object.keys(AMR_RESOURCE_LABELS),
    ...(comparison ?? []).map((record) => record.resource),
    ...(manifest.selected_resources ?? []),
    ...(manifest.completed_resources ?? []),
    ...(manifest.failed_resources ?? []),
    ...(manifest.unavailable_resources ?? []),
  ].map(amrResourceId).filter(Boolean))];
  const supports = data.reconciled_findings.map((finding) => findingSupport(data, finding));
  return ids.map((id) => {
    const evidence = data.normalized_evidence.filter((item) => evidenceResourceId(item) === id);
    const reported = evidence.filter((item) => item.status === "REPORTED");
    const contributing = supports.filter((support) => support.resourceIds.includes(id));
    const record = comparison?.find((item) => amrResourceId(item.resource) === id);
    const execution = record?.execution_status ?? resourceExecution(data, id);
    const provenance = evidence.find((item) => item.provenance)?.provenance;
    const linked = record?.supporting_finding_ids;
    const contributions = (linked ? supports.filter((support) => linked.includes(support.finding.finding_id)) : contributing).map((support) => ({
      findingId: support.finding.finding_id,
      determinant: support.finding.primary_determinant,
      relationship: support.finding.relationships?.[id]
        ?? Object.entries(support.finding.relationships ?? {}).find(([key]) => amrResourceId(key) === id)?.[1]
        ?? null,
    }));
    const row: AmrResourceComparison = {
      id,
      label: amrResourceLabel(id),
      execution,
      outcome: "",
      engineVersion: record?.software_version ?? manifest.engine_versions?.[id] ?? provenance?.engine_version ?? null,
      databaseVersion: record?.database_version ?? manifest.resource_versions?.[id] ?? provenance?.database_version ?? null,
      rawMatches: record?.raw_observation_count ?? null,
      positiveHits: record?.positive_hit_count ?? null,
      uniqueLoci: record?.deduplicated_locus_count ?? null,
      uniqueDeterminants: record?.unique_determinant_count ?? null,
      mainDeterminants: [...new Set([...(record?.reported_gene_families ?? []), ...reported.map((item) => item.detection.gene).filter((gene): gene is string => Boolean(gene))])],
      identity: record ? metricSummary([record.identity_percent]) : detectionMetric(evidence, "identity"),
      queryCoverage: record ? metricSummary([record.query_coverage_percent]) : detectionMetric(evidence, "query_coverage"),
      referenceCoverage: record ? metricSummary([record.reference_coverage_percent]) : detectionMetric(evidence, "reference_coverage"),
      contributions,
      evidence,
    };
    row.outcome = execution === "COMPLETED_NO_HITS" ? resourceOutcome(row) : record?.status_reason || resourceOutcome(row);
    return row;
  });
}

export function findingRelationship(finding: ReconciledFinding, resourceId: string): string | null {
  return finding.relationships?.[resourceId]
    ?? Object.entries(finding.relationships ?? {}).find(([key]) => amrResourceId(key) === resourceId)?.[1]
    ?? null;
}

export function uniqueDetectionText(evidence: NormalizedSourceEvidence[], field: keyof AMRDetection): string {
  const values = [...new Set(evidence.map((item) => item.detection[field]).filter((value): value is string => typeof value === "string" && amrText(value) !== "—"))];
  if (!values.length) return "Not reported";
  if (values.length <= 3) return values.join(", ");
  return `${values.slice(0, 3).join(", ")} +${values.length - 3} more`;
}
