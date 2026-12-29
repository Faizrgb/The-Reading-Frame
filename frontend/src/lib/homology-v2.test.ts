import { afterEach, test } from "node:test";
import assert from "node:assert/strict";
import { api, ApiError, type HomologyV2JobStatusResponse } from "./api";
import { alignmentKind, hasHomologyModel, homologyModelSource, homologyPollInterval, homologyRequest, isCurrentHomology, isTerminalHomology } from "./homology-v2";

const originalFetch = globalThis.fetch;
afterEach(() => { globalThis.fetch = originalFetch; });
const job: HomologyV2JobStatusResponse = {
  job_id: "test-job", lifecycle_status: "modeling", progress_percent: 50, status_message: "Modelling",
  target_length: 6, selected_template: "11SY", selected_template_id: null,
  template_pdb_id: "11SY", template_chain_id: "H", label_chain_id: "B",
  template_resolution_angstrom: null, template_experimental_method: null,
  sequence_identity_percent: null, sequence_coverage_percent: null,
  engine_name: "ProMod3", engine_available: true, promod3_version: "test", openstructure_version: "test",
  model_available: false, generated_structure_id: null, model_structure_id: null, model_pdb_text: null,
  quality_metrics: { mean_plddt: null }, structure_reference: null, warnings: [], error_message: null,
  disclaimer: "Computational model", created_at: "2026-11-22T00:00:00Z", completed_at: null, execution_duration_seconds: null,
};

test("submission uses only the canonical V2 endpoint and accepts HTTP 202", async () => {
  globalThis.fetch = (async (input: RequestInfo | URL, init?: RequestInit) => {
    assert.equal(new URL(String(input)).pathname, "/api/v1/structures/homology/v2/jobs");
    assert.equal(init?.method, "POST");
    assert.deepEqual(JSON.parse(String(init?.body)), { target_sequence: "MATLAE", template_pdb_id: "11SY", template_chain_id: "H" });
    return new Response(JSON.stringify(job), { status: 202 });
  }) as typeof fetch;
  const result = await api.createHomologyJob(homologyRequest("MATLAE", "11sy", "H"));
  assert.equal(result.job_id, "test-job");
  assert.equal(result.lifecycle_status, "modeling");
  assert.equal(result.progress_percent, 50);
});

test("normal submission contains exactly target_sequence, template_pdb_id and template_chain_id", () => {
  assert.deepEqual(homologyRequest(">protein\nmatlae", " 11sy ", " H "), { target_sequence: "MATLAE", template_pdb_id: "11SY", template_chain_id: "H" });
});
test("custom PDB request sends real template text, not a fabricated PDB identifier", () => {
  const text = "ATOM      1  CA  ALA A   1       0.000   0.000   0.000\nEND";
  assert.deepEqual(homologyRequest("MATLAE", "", "A", text), { target_sequence: "MATLAE", template_chain_id: "A", template_pdb_text: text });
});
test("invalid template selection and missing author chain are rejected", () => {
  assert.throws(() => homologyRequest("MATLAE", "", "H"), /PDB ID/);
  assert.throws(() => homologyRequest("MATLAE", "BAD", "H"), /PDB ID/);
  assert.throws(() => homologyRequest("MATLAE", "11SY", ""), /author chain/);
});
test("invalid target and non-PDB local text are rejected", () => {
  assert.throws(() => homologyRequest("MAT?", "11SY", "H"), /amino acid/);
  assert.throws(() => homologyRequest("MATLAE", "", "A", "not coordinates"), /ATOM/);
});
test("polling continues every 2500ms while modelling including initial 50 percent response", () => {
  for (const state of ["not_started", "searching", "templates_found", "ready_for_model", "modeling"]) {
    assert.equal(homologyPollInterval(state), 2500);
  }
});
test("polling stops at completed", () => {
  assert.equal(homologyPollInterval("completed"), false);
  assert.equal(isTerminalHomology("completed"), true);
});
test("failed, unavailable and no-template jobs stop polling and cannot supply a viewer model", () => {
  for (const state of ["failed", "unavailable", "no_suitable_template"]) {
    assert.equal(homologyPollInterval(state), false);
    assert.equal(isTerminalHomology(state), true);
    assert.equal(hasHomologyModel({ ...job, lifecycle_status: state, model_available: true }), false);
    assert.throws(() => homologyModelSource({ ...job, lifecycle_status: state }, "blob:test"), /completed model/);
  }
});
test("status retrieval uses the canonical job URL with cancellation signal", async () => {
  const controller = new AbortController();
  globalThis.fetch = (async (input: RequestInfo | URL, init?: RequestInit) => {
    assert.equal(new URL(String(input)).pathname, "/api/v1/structures/homology/v2/jobs/test-job");
    assert.equal(init?.signal, controller.signal);
    return new Response(JSON.stringify(job));
  }) as typeof fetch;
  assert.equal((await api.getHomologyJob("test-job", controller.signal)).template_chain_id, "H");
});
test("generated PDB download preserves actual response bytes and MIME type", async () => {
  const pdb = "ATOM      1  CA  ALA A   1\nEND\n";
  globalThis.fetch = (async (input: RequestInfo | URL, init?: RequestInit) => {
    assert.equal(new URL(String(input)).pathname, "/api/v1/structures/homology/v2/jobs/test-job/structure");
    assert.equal((init?.headers as Record<string, string>)['Accept'], "chemical/x-pdb");
    return new Response(pdb, { headers: { "Content-Type": "chemical/x-pdb", "Content-Disposition": "attachment; filename=model.pdb" } });
  }) as typeof fetch;
  const blob = await api.getHomologyStructure("test-job");
  assert.equal(blob.type, "chemical/x-pdb");
  assert.equal(await blob.text(), pdb);
});
test("report retrieval retains nested alignment, validation and null confidence unchanged", async () => {
  const report = { alignment_evaluation: { aligned_target_sequence: "MA-T", aligned_template_sequence: "MAT-", coordinate_correspondence_verified: false }, validation: { steric_clash_count: 0 }, quality_metrics: { mean_plddt: null } };
  globalThis.fetch = (async (input: RequestInfo | URL) => {
    assert.equal(new URL(String(input)).pathname, "/api/v1/structures/homology/v2/jobs/test-job/report");
    return new Response(JSON.stringify(report));
  }) as typeof fetch;
  assert.deepEqual(await api.getHomologyReport("test-job"), report);
});
test("network or HTTP errors never become successful status or PDB responses", async () => {
  globalThis.fetch = (async () => new Response(JSON.stringify({ detail: "No model" }), { status: 409 })) as typeof fetch;
  await assert.rejects(api.getHomologyStructure("test-job"), (error: unknown) => error instanceof ApiError && error.status === 409);
  globalThis.fetch = (async () => { throw new Error("offline"); }) as typeof fetch;
  await assert.rejects(api.getHomologyJob("test-job"), (error: unknown) => error instanceof ApiError && error.status === 0);
});
test("modelling result belongs only to its submitted sequence", () => {
  assert.equal(isCurrentHomology("MATLAE", "MATLAE"), true);
  assert.equal(isCurrentHomology("MATLAEG", "MATLAE"), false);
  assert.equal(isCurrentHomology("", "MATLAE"), false);
});
test("completed model is Tier 4 PDB, unverified, with no inherited template chain", () => {
  const source = homologyModelSource({ ...job, lifecycle_status: "completed", model_available: true, generated_structure_id: "generated-1" }, "blob:generated");
  assert.equal(source.format, "pdb");
  assert.equal(source.tier, "Tier 4 — On-demand Homology Model");
  assert.equal(source.verified, false);
  assert.equal(source.url, "blob:generated");
  assert.equal(source.id, "generated-1");
  assert.equal(source.chains, undefined);
});
test("alignment classes distinguish identical, similar, mismatch, insertion and deletion", () => {
  assert.equal(alignmentKind("A", "A", "|"), "identical");
  assert.equal(alignmentKind("D", "E", ":"), "similar");
  assert.equal(alignmentKind("A", "W", " "), "mismatch");
  assert.equal(alignmentKind("A", "-", " "), "insertion");
  assert.equal(alignmentKind("-", "A", " "), "deletion");
});

test("the structure loaded into the viewer exactly matches the current report generated_structure_id", () => {
  const completed = { ...job, lifecycle_status: "completed", model_available: true, generated_structure_id: "PM3-1UBQ-A-9A7ADEFA" };
  const report = { job_id: completed.job_id, generated_structure_id: "PM3-1UBQ-A-9A7ADEFA" };
  const source = homologyModelSource(completed, "blob:current-job", report);
  assert.equal(source.id, report.generated_structure_id);
  assert.equal(source.key, `homology:${report.job_id}`);
});
test("the screenshot's older viewer ID cannot be loaded with the current report", () => {
  const completed = { ...job, lifecycle_status: "completed", model_available: true, generated_structure_id: "PM3-1UBQ-A-2AF9F5E4" };
  assert.throws(() => homologyModelSource(completed, "blob:old-job", { job_id: job.job_id, generated_structure_id: "PM3-1UBQ-A-9A7ADEFA" }), /does not match/);
});
test("a report from a different job cannot supply viewer metadata even if its model ID matches", () => {
  const completed = { ...job, lifecycle_status: "completed", model_available: true, generated_structure_id: "generated-current" };
  assert.throws(() => homologyModelSource(completed, "blob:current", { job_id: "previous-job", generated_structure_id: "generated-current" }), /different job/);
});
test("missing report identity cannot silently fall back to a job or legacy model ID", () => {
  const completed = { ...job, lifecycle_status: "completed", model_available: true, generated_structure_id: "generated-current" };
  assert.throws(() => homologyModelSource(completed, "blob:current", { job_id: job.job_id, generated_structure_id: null }), /does not match/);
});