import { afterEach, test } from "node:test";
import assert from "node:assert/strict";
import { api, ApiError } from "./api";
import {
  jobLabel,
  jobMatches,
  benchmarkBelongsToJob, benchmarkCoverage, benchmarkFingerprint, benchmarkReference, benchmarkRequest,
  benchmarkResiduePoints, qualityByResidue, qualityColor,
} from "./homology-benchmark";

const originalFetch = globalThis.fetch;
afterEach(() => { globalThis.fetch = originalFetch; });

const inputs = {
  referencePdbId: "2c95", referenceChainId: "a", allowTemplateAsReference: false,
  runQmean: false, qmeanConsent: false, qmeanEmail: "", qmeanMethod: "qmeandisco",
};

test("benchmark request sends only the reference selection when QMEAN is off", () => {
  assert.deepEqual(benchmarkRequest(inputs), {
    reference_pdb_id: "2C95", reference_chain_id: "A", allow_template_as_reference: false, run_qmean: false,
  });
});

test("external QMEAN is refused without explicit consent", () => {
  assert.throws(
    () => benchmarkRequest({ ...inputs, runQmean: true, qmeanConsent: false }),
    /explicit consent/,
  );
});

test("QMEAN consent without an email address is refused", () => {
  assert.throws(
    () => benchmarkRequest({ ...inputs, runQmean: true, qmeanConsent: true, qmeanEmail: "  " }),
    /email address/,
  );
  assert.throws(
    () => benchmarkRequest({ ...inputs, runQmean: true, qmeanConsent: true, qmeanEmail: "not-an-email" }),
    /valid email/,
  );
});

test("consented QMEAN submission carries consent, email and method", () => {
  assert.deepEqual(
    benchmarkRequest({ ...inputs, runQmean: true, qmeanConsent: true, qmeanEmail: " a.gulfam@example.org ", qmeanMethod: "qmean" }),
    {
      reference_pdb_id: "2C95", reference_chain_id: "A", allow_template_as_reference: false,
      run_qmean: true, qmean_user_consent: true, qmean_email: "a.gulfam@example.org", qmean_method: "qmean",
    },
  );
});

test("invalid reference PDB ID or chain is rejected before any request", () => {
  assert.throws(() => benchmarkRequest({ ...inputs, referencePdbId: "2C9" }), /four-character PDB ID/);
  assert.throws(() => benchmarkRequest({ ...inputs, referencePdbId: "" }), /four-character PDB ID/);
  assert.throws(() => benchmarkRequest({ ...inputs, referenceChainId: " " }), /reference chain ID/);
});

test("a benchmark answer is accepted only for the job and structure it was run on", () => {
  const job = { job_id: "db91836f", generated_structure_id: "PM3-2C9Y-A-DB91836F" };
  assert.equal(benchmarkBelongsToJob({ job_id: "db91836f", generated_structure_id: "PM3-2C9Y-A-DB91836F" }, job), true);
  assert.equal(benchmarkBelongsToJob({ job_id: "db91836f", generated_structure_id: "PM3-2C9Y-A-OLD12345" }, job), false);
  assert.equal(benchmarkBelongsToJob({ job_id: "other-job", generated_structure_id: "PM3-2C9Y-A-DB91836F" }, job), false);
  assert.equal(benchmarkBelongsToJob({ job_id: "db91836f", generated_structure_id: null }, job), false);
});

test("template-supported coverage and model completeness stay separate values", () => {
  const coverage = benchmarkCoverage({
    sequence_coverage_percent: 93.3,
    structural_validation: { modelled_coverage_of_target_percent: 100.0 },
  });
  assert.deepEqual(coverage, { templateSupportedCoveragePercent: 93.3, modelCompletenessPercent: 100.0 });
  assert.deepEqual(benchmarkCoverage({}), { templateSupportedCoveragePercent: null, modelCompletenessPercent: null });
});

test("residue rows prefer the accuracy benchmark and fall back to the quality profile", () => {
  const point = { residue_number: 1, amino_acid: "M", actual_local_lddt: 0.155 };
  assert.deepEqual(benchmarkResiduePoints({ accuracy_benchmark: { status: "completed", status_message: "", per_residue_comparison: [point] } }), [point]);
  assert.deepEqual(
    benchmarkResiduePoints({ independent_quality: { per_residue_profile: [point] } }),
    [point],
  );
  assert.deepEqual(benchmarkResiduePoints({}), []);
});

test("residue quality map keeps measured values and drops unmeasured residues", () => {
  const map = qualityByResidue([
    { residue_number: 1, amino_acid: "M", actual_local_lddt: 0.155 },
    { residue_number: 2, amino_acid: "A", actual_local_lddt: null },
    { residue_number: 3, amino_acid: "S" },
    { residue_number: 4, amino_acid: "K", actual_local_lddt: 0.9 },
  ], "actual_local_lddt");
  assert.deepEqual(map, { "1": 0.155, "4": 0.9 });
});

test("unmeasured residues get no colour instead of a default paint", () => {
  assert.equal(qualityColor(null), null);
  assert.equal(qualityColor(undefined), null);
  assert.equal(qualityColor(Number.NaN), null);
  assert.equal(qualityColor(0.9), "#166534");
  assert.equal(qualityColor(0.05), "#991b1b");
});

test("benchmark reference names the resolved author and label chain", () => {
  assert.equal(
    benchmarkReference({ status: "completed", status_message: "", reference_pdb_id: "2C95", reference_requested_chain_id: "A", reference_resolved_auth_chain_id: "A" }),
    "2C95 · author chain A",
  );
});

test("changing the reference selection changes the fingerprint", () => {
  assert.equal(benchmarkFingerprint(inputs), benchmarkFingerprint({ ...inputs, referencePdbId: " 2C95 " }));
  assert.notEqual(benchmarkFingerprint(inputs), benchmarkFingerprint({ ...inputs, referenceChainId: "B" }));
});

test("benchmark posts to the canonical V2 job endpoint and returns the extended report", async () => {
  const payload = { job_id: "db91836f", generated_structure_id: "PM3-2C9Y-A-DB91836F", accuracy_benchmark: { status: "completed", status_message: "done", tm_score: 0.648 } };
  globalThis.fetch = (async (input: RequestInfo | URL, init?: RequestInit) => {
    assert.equal(new URL(String(input)).pathname, "/api/v1/structures/homology/v2/jobs/db91836f/benchmark");
    assert.equal(init?.method, "POST");
    assert.deepEqual(JSON.parse(String(init?.body)), { reference_pdb_id: "2C95", reference_chain_id: "A", allow_template_as_reference: false, run_qmean: false });
    return new Response(JSON.stringify(payload), { status: 200 });
  }) as typeof fetch;
  const result = await api.benchmarkHomologyJob("db91836f", benchmarkRequest(inputs));
  assert.equal(result.accuracy_benchmark?.tm_score, 0.648);
});

test("job list retrieval uses the canonical V2 jobs endpoint", async () => {
  globalThis.fetch = (async (input: RequestInfo | URL, init?: RequestInit) => {
    assert.equal(new URL(String(input)).pathname, "/api/v1/structures/homology/v2/jobs");
    assert.equal(init?.method, "GET");
    return new Response(JSON.stringify([{ job_id: "db91836f", lifecycle_status: "completed" }]), { status: 200 });
  }) as typeof fetch;
  const jobs = await api.listHomologyJobs();
  assert.equal(jobs[0]?.job_id, "db91836f");
});

test("benchmark failures surface as API errors, never as a silent empty result", async () => {
  globalThis.fetch = (async () => new Response(JSON.stringify({ detail: "Job is not completed" }), { status: 409 })) as typeof fetch;
  await assert.rejects(
    api.benchmarkHomologyJob("db91836f", benchmarkRequest(inputs)),
    (error: unknown) => error instanceof ApiError && error.status === 409 && /not completed/.test(error.message),
  );
});

{
  const job = {
    job_id: "1f7e21b3-0000-4000-8000-000000000000", template_pdb_id: "2C9Y", template_chain_id: "A",
    target_length: 194, sequence_identity_percent: 93.3, created_at: "2026-11-23T19:21:36Z",
    generated_structure_id: "PM3-2C9Y-A-1F7E21B3", selected_template: "2C9Y_A",
    evaluated_candidates: [{ title: "Other", selected: false }, { title: "Structure of human adenylate kinase 2", selected: true }],
  } as unknown as Parameters<typeof jobLabel>[0];
test("labels jobs with the selected template's protein title", () => {
    assert.equal(jobLabel(job), "Structure of human adenylate kinase 2 · 2C9Y_A · 194 aa · 93.3% identity · 2026-11-23 19:21 · 1f7e21b3");
  });
test("matches all search terms across protein, template and structure ID", () => {
    assert.equal(jobMatches(job, "kinase 194"), true);
    assert.equal(jobMatches(job, "pm3-2c9y"), true);
    assert.equal(jobMatches(job, "ubiquitin"), false);
  });
}
