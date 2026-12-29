import { test } from "node:test";
import assert from "node:assert/strict";
import realReport from "./fixtures/homology-v2-report.json";
import type { HomologyV2Report } from "./homology-v2-types";
import { homologySequenceDiscrepancies } from "./homology-report-integrity";

const report: HomologyV2Report = realReport;

test("real ProMod3 fixture retains measured geometry, counts and versions", () => {
  assert.equal(report.sequence_identity_percent, 96.05);
  assert.equal(report.sequence_coverage_percent, 100);
  assert.equal(report.promod3_version, "3.7.1");
  assert.equal(report.execution_duration_seconds, 2.71);
  assert.equal(report.structural_validation?.residue_count, 76);
  assert.equal(report.structural_validation?.atom_count, 601);
  assert.equal(report.structural_validation?.peptide_cn_distance_mean_angstrom, 1.346);
  assert.equal(report.structural_validation?.ca_ca_distance_mean_angstrom, 3.827);
});

test("real report preserves null pLDDT, QMEAN and resolution rather than fabricating zero", () => {
  assert.equal(report.quality_metrics?.mean_plddt, null);
  assert.equal(report.quality_metrics?.qmean_score, null);
  assert.equal(report.template_resolution_angstrom, null);
  assert.equal(report.quality_metrics?.quality_rating, "high");
});

test("real report flags residue 28 A/S mismatch in main alignment and model, not candidate", () => {
  const snapshot = JSON.stringify(report);
  const warnings = homologySequenceDiscrepancies(report);
  assert.equal(warnings.length, 2);
  assert.ok(warnings.some((warning) => warning.includes("Main alignment target") && warning.includes("residue 28: target A, returned S")));
  assert.ok(warnings.some((warning) => warning.includes("Generated model sequence") && warning.includes("residue 28: target A, returned S")));
  assert.ok(warnings.every((warning) => !warning.includes("Candidate alignment target")));
  assert.equal(report.structural_validation?.sequence_correspondence_valid, true);
  assert.equal(JSON.stringify(report), snapshot);
});

test("consistent sequences produce no warning and unknown or partial report fields are safe", () => {
  assert.deepEqual(homologySequenceDiscrepancies({}), []);
  assert.deepEqual(homologySequenceDiscrepancies({ target_sequence: "MAT", alignment_evaluation: { aligned_target_sequence: "MA-T" }, structural_validation: { modelled_sequence: "MAT" } }), []);
  assert.deepEqual(homologySequenceDiscrepancies({ target_sequence: "MATLAE", alignment_evaluation: { aligned_target_sequence: "T-LA", target_start: 3, target_end: 5 } }), []);
});