import { describe, it } from "node:test";
import assert from "node:assert/strict";
import type { AMRAnalysisResponse, NormalizedSourceEvidence, ReconciledFinding } from "./api";
import {
  amrDatabaseComparison,
  amrOverview,
  detectionMetric,
  findingSupport,
  metricSummary,
  submittedSequenceLength,
  supportInterpretation,
} from "./amr-dashboard";

function evidence(id: string, resource: string, status = "REPORTED"): NormalizedSourceEvidence {
  return {
    evidence_id: id,
    raw_observation_id: `raw-${id}`,
    input: { sequence_id: "seq-real", sequence_hash: "hash", contig: "contig_1", input_type: "nucleotide_fasta" },
    detection: status === "REPORTED" ? {
      determinant_type: "GENE", gene: "TEM", family: "TEM", allele: "TEM-1", reference_id: `ref-${id}`,
      identity: id.endsWith("1") ? 100 : 98.25, coverage: null, query_coverage: null, reference_coverage: null, coordinates: "1..376",
    } : { determinant_type: "NOT_REPORTED", identity: null, coverage: null },
    resistance: status === "REPORTED" ? { mechanism: "Class_A_betalactamases", antimicrobial_class: ["betalactams"] } : {},
    provenance: { source_resource: resource, engine_version: `${resource}-engine`, database_version: `${resource}-db` },
    status,
  };
}

function finding(ids: string[], relationships: Record<string, string>): ReconciledFinding {
  return {
    finding_id: "finding-tem",
    primary_determinant: "TEM",
    concordance: "MODERATE_CONCORDANCE",
    normalized_evidence_ids: ids,
    relationships,
    reconciled_resistance: { mechanism: "Class_A_betalactamases", antimicrobial_class: ["betalactams"] },
    genomic_locus: { contig: "contig_1", start: 1, end: 376, strand: "+" },
  };
}

function response(overrides: Partial<AMRAnalysisResponse> = {}): AMRAnalysisResponse {
  return {
    analysis_id: "analysis-current",
    manifest: {
      analysis_id: "analysis-current", input_id: "seq-real", selected_resources: ["megares", "card_rgi", "resfinder", "amrfinderplus"],
      applicable_resources: ["megares", "card_rgi", "resfinder", "amrfinderplus"], completed_resources: ["megares", "card_rgi", "resfinder", "amrfinderplus"],
      unavailable_resources: [], failed_resources: [], final_status: "COMPLETED", engine_versions: {}, resource_versions: {},
    },
    raw_observations: [],
    normalized_evidence: [evidence("mega-1", "megares"), evidence("mega-2", "megares"), evidence("mega-3", "megares"), evidence("card-negative", "card_rgi", "NOT_REPORTED")],
    reconciled_findings: [finding(["mega-1", "mega-2", "mega-3"], { megares: "SAME_ALLELE" })],
    interpretation: { advanced_mode: { determinants_breakdown: [{ finding_id: "finding-tem", determinant: "TEM", contributing_resources: ["megares"], evidence_count: 3 }] } },
    disclaimers: [],
    ...overrides,
  };
}

function firstFinding(data: AMRAnalysisResponse): ReconciledFinding {
  const first = data.reconciled_findings[0];
  assert.ok(first);
  return first;
}

describe("AMR scientific dashboard presentation", () => {
  it("uses authoritative locus counters rather than hundreds of raw references", () => {
    const data = response();
    data.manifest.authoritative_summary = { total_raw_observations: 324, total_normalized_positive_evidence: 324, total_deduplicated_loci: 2, total_unique_candidate_determinants: 2 };
    const overview = amrOverview(data, amrDatabaseComparison(data));
    assert.equal(overview.rawReferenceMatches, 324);
    assert.equal(overview.positiveNormalizedEvidence, 324);
    assert.equal(overview.uniqueLoci, 2);
    assert.equal(overview.uniqueDeterminants, 2);
  });

  it("preserves backend comparison counts, unavailable CARD, null coverage and explicit finding links", () => {
    const data = response();
    data.database_comparison = [
      { resource: "megares", execution_status: "COMPLETED_WITH_HITS", raw_observation_count: 320, positive_hit_count: 320, deduplicated_locus_count: 2, unique_determinant_count: 2, query_coverage_percent: 28, reference_coverage_percent: 86.84, reported_gene_families: ["TEM", "TETC"], supporting_finding_ids: ["finding-tem"] },
      { resource: "card_rgi", execution_status: "UNAVAILABLE", query_coverage_percent: null },
      { resource: "resfinder", execution_status: "COMPLETED_NO_HITS", positive_hit_count: 0 },
    ];
    const rows = amrDatabaseComparison(data);
    const mega = rows.find((row) => row.id === "megares");
    assert.equal(mega?.rawMatches, 320);
    assert.equal(mega?.uniqueLoci, 2);
    assert.equal(mega?.positiveHits, 320);
    assert.equal(mega?.referenceCoverage.text, "86.84%");
    assert.equal(mega?.contributions[0]?.findingId, "finding-tem");
    assert.equal(rows.find((row) => row.id === "card_rgi")?.execution, "UNAVAILABLE");
    assert.equal(rows.find((row) => row.id === "card_rgi")?.queryCoverage.text, "Not calculated");
    assert.equal(rows.find((row) => row.id === "resfinder")?.outcome, "Completed — no qualifying AMR determinant reported.");
    assert.equal(amrOverview(data, rows).withDetections, 1);
    assert.equal(amrOverview(data, rows).completedWithoutDetections, 1);
  });

  it("prefers explicit locus supporting resources over older interpretation", () => {
    const data = response();
    const locus = firstFinding(data);
    locus.supporting_resources = ["amrfinderplus", "megares", "resfinder"];
    locus.supporting_resource_count = 3;
    locus.locus_summary = { exact_gene_agreement: false, database_annotations: { megares: { gene_symbol: "TETC" }, resfinder: { gene_symbol: "tet(C)" } } };
    assert.deepEqual(findingSupport(data, locus).backendResourceIds, ["amrfinderplus", "megares", "resfinder"]);
    assert.equal(locus.locus_summary.exact_gene_agreement, false);
    assert.equal(locus.locus_summary.database_annotations?.['megares']?.['gene_symbol'], "TETC");
  });

  it("preserves authoritative manifest counts even when arrays differ without inventing unique counters", () => {
    const data = response();
    data.manifest.raw_observation_count = 812;
    const overview = amrOverview(data, amrDatabaseComparison(data));
    assert.equal(overview.rawReferenceMatches, 812);
    assert.equal(overview.positiveNormalizedEvidence, null);
    assert.equal(overview.uniqueLoci, null);
    assert.equal(overview.uniqueDeterminants, null);
  });

  it("retains database-specific TETC and tet(C) annotations without merging findings", () => {
    const mega = evidence("mega-1", "megares");
    mega.detection.gene = "TETC";
    const card = evidence("card-1", "card_rgi");
    card.detection.gene = "tet(C)";
    const data = response({ normalized_evidence: [mega, card] });
    const rows = amrDatabaseComparison(data);
    assert.deepEqual(rows.find((row) => row.id === "megares")?.mainDeterminants, ["TETC"]);
    assert.deepEqual(rows.find((row) => row.id === "card_rgi")?.mainDeterminants, ["tet(C)"]);
    assert.equal(data.reconciled_findings.length, 1);
  });
  it("keeps many reference matches separate from one backend-reconciled determinant and locus", () => {
    const data = response();
    const resources = amrDatabaseComparison(data);
    const overview = amrOverview(data, resources);
    const megares = resources.find((resource) => resource.id === "megares");
    assert.ok(megares);
    assert.equal(overview.rawReferenceMatches, null);
    assert.equal(overview.uniqueDeterminants, null);
    assert.equal(overview.uniqueLoci, null);
    assert.equal(overview.reconciledFindings, 1);
    assert.equal(megares.rawMatches, null);
    assert.equal(megares.uniqueDeterminants, null);
    assert.equal(megares.uniqueLoci, null);
    assert.match(supportInterpretation(findingSupport(data, firstFinding(data))), /Single-resource support: MEGARes/);
    assert.match(supportInterpretation(findingSupport(data, firstFinding(data))), /not independent database confirmation/);
  });

  it("uses backend contributing resources for a multiple-resource finding", () => {
    const data = response({
      normalized_evidence: [evidence("mega-1", "megares"), evidence("card-1", "card_rgi")],
      reconciled_findings: [finding(["mega-1", "card-1"], { megares: "SAME_ALLELE", card_rgi: "SAME_GENE_FAMILY" })],
      interpretation: { advanced_mode: { determinants_breakdown: [{ finding_id: "finding-tem", contributing_resources: ["megares", "card_rgi"] }] } },
    });
    const support = findingSupport(data, firstFinding(data));
    assert.deepEqual(support.backendResourceIds, ["megares", "card_rgi"]);
    assert.match(supportInterpretation(support), /Support from 2 resources/);
    assert.match(supportInterpretation(support), /moderate concordance/);
  });

  it("distinguishes completed no-hit, failed, unavailable, not selected and not applicable", () => {
    const base = response();
    const states = (data: AMRAnalysisResponse) => Object.fromEntries(amrDatabaseComparison(data).map((resource) => [resource.id, resource.outcome]));
    const noHit = states(response({ reconciled_findings: [], normalized_evidence: [evidence("card-negative", "card_rgi", "NOT_REPORTED")], interpretation: null }));
    assert.equal(noHit['card_rgi'], "Completed — no qualifying AMR determinant reported.");
    const failed = states(response({ manifest: { ...base.manifest, completed_resources: ["megares"], failed_resources: ["card_rgi"] } }));
    assert.match(failed['card_rgi'] ?? '', /^Failed/);
    const unavailable = states(response({ manifest: { ...base.manifest, completed_resources: ["megares"], unavailable_resources: ["card_rgi"] } }));
    assert.match(unavailable['card_rgi'] ?? '', /^Unavailable/);
    const notSelected = states(response({ manifest: { ...base.manifest, selected_resources: ["megares"], completed_resources: ["megares"] }, normalized_evidence: [evidence("mega-1", "megares")], reconciled_findings: [finding(["mega-1"], { megares: "SAME_ALLELE" })] }));
    assert.equal(notSelected['card_rgi'], "Not selected for this analysis.");
    const notApplicable = states(response({ manifest: { ...base.manifest, applicable_resources: ["megares"], completed_resources: ["megares"] } }));
    assert.match(notApplicable['card_rgi'] ?? '', /^Not applicable/);
  });

  it("does not turn missing identity or coverage into zero or derive coverage", () => {
    const negative = evidence("negative", "card_rgi", "NOT_REPORTED");
    assert.equal(detectionMetric([negative], "identity").text, "Not calculated");
    assert.equal(detectionMetric([negative], "query_coverage").text, "Not calculated");
    assert.equal(detectionMetric([negative], "reference_coverage").text, "Not calculated");
    assert.equal(metricSummary([null, undefined]).text, "Not calculated");
    assert.equal(metricSummary([98.251, 100]).text, "98.25–100.00%");
  });

  it("does not invent detection counters for PARTIAL responses", () => {
    const base = response();
    const data = response({
      manifest: { ...base.manifest, final_status: "PARTIAL", completed_resources: ["card_rgi"], failed_resources: ["megares"] },
      normalized_evidence: [evidence("negative", "card_rgi", "NOT_REPORTED")], reconciled_findings: [], interpretation: null,
    });
    const resources = amrDatabaseComparison(data);
    const overview = amrOverview(data, resources);
    assert.equal(overview.completed, 1);
    assert.equal(overview.withDetections, null);
    assert.equal(overview.completedWithoutDetections, null);
    assert.equal(resources.find((resource) => resource.id === "megares")?.rawMatches, null);
  });

  it("uses backend finding links rather than independently matching genes or loci", () => {
    const unlinked = evidence("unlinked", "card_rgi");
    const data = response({ normalized_evidence: [evidence("mega-1", "megares"), unlinked], reconciled_findings: [finding(["mega-1"], { megares: "SAME_ALLELE" })] });
    const card = amrDatabaseComparison(data).find((resource) => resource.id === "card_rgi");
    assert.ok(card);
    assert.equal(card.rawMatches, null);
    assert.equal(card.uniqueDeterminants, null);
    assert.equal(card.contributions.length, 0);
  });

  it("does not turn missing manifest resource lists into zero counts", () => {
    const base = response();
    const manifest = { ...base.manifest };
    delete manifest.selected_resources;
    delete manifest.completed_resources;
    const overview = amrOverview(response({ manifest }), []);
    assert.equal(overview.selected, null);
    assert.equal(overview.completed, null);
  });

  it("counts submitted bases while excluding FASTA headers and whitespace", () => {
    assert.equal(submittedSequenceLength(">contig_1\nACGT\nN N\n"), 6);
  });
});
