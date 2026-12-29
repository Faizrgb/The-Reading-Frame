import { test } from "node:test";
import assert from "node:assert/strict";
import { unzipSync } from "fflate";

// Opt-in, read-only checks against an existing analysis. No app imports or analysis POSTs.
const base = process.env['AMR_TEST_API_BASE_URL']?.replace(/\/+$/, "");
const id = process.env['AMR_TEST_ANALYSIS_ID'];
const partialId = process.env['AMR_TEST_PARTIAL_ANALYSIS_ID'];
const completeId = process.env['AMR_TEST_COMPLETE_ANALYSIS_ID'];
const origin = process.env['AMR_TEST_ORIGIN'] ?? "http://localhost:5173";
const enabled = Boolean(base && id);

async function read(path: string): Promise<Response> {
  assert.ok(base, "Set AMR_TEST_API_BASE_URL");
  const response = await fetch(`${base}${path}`, { headers: { Origin: origin }, cache: "no-store" });
  assert.equal(response.status, 200, `${path}: HTTP ${response.status}`);
  return response;
}

test("live OpenAPI documents analysis and canonical stored ZIP", { skip: !enabled }, async () => {
  const schema = await (await read("/api/openapi.json")).json();
  assert.ok(schema.paths['/api/v1/amr/analyze']?.post);
  assert.ok(schema.paths['/api/v1/amr/analysis/{analysis_id}/export/zip']?.get);
});

test("live stored pBR322 returns exactly the two expected reconciled determinants", { skip: !enabled }, async () => {
  assert.ok(id);
  const data = await (await read(`/api/v1/amr/analysis/${encodeURIComponent(id)}`)).json();
  assert.equal(data.analysis_id, id);
  assert.deepEqual(data.reconciled_findings.map((finding: { primary_determinant: string }) => finding.primary_determinant).sort(), ['blaTEM-1', 'tet(C)'].sort());
});

test("live stored result exposes authoritative database_comparison", { skip: !enabled }, async () => {
  assert.ok(id);
  const data = await (await read(`/api/v1/amr/analysis/${encodeURIComponent(id)}`)).json();
  assert.ok(data.database_comparison, "Missing database_comparison in GET /api/v1/amr/analysis/{analysis_id}");
  assert.deepEqual(data.database_comparison.map((record: { resource: string }) => record.resource).sort(), ['amrfinderplus', 'card_rgi', 'resfinder', 'megares'].sort());
  assert.equal(data.manifest.authoritative_summary.total_deduplicated_loci, 2);
  assert.equal(data.manifest.authoritative_summary.total_reconciled_findings, 2);
});

test("live preview-origin POST preflight is accepted", { skip: !enabled }, async () => {
  assert.ok(base);
  const response = await fetch(`${base}/api/v1/amr/analyze`, { method: "OPTIONS", headers: { Origin: origin, 'Access-Control-Request-Method': 'POST', 'Access-Control-Request-Headers': 'content-type' } });
  assert.equal(response.status, 200);
  assert.equal(response.headers.get('access-control-allow-origin'), origin);
});

async function verifyFiles(analysisId: string, expectedStatus: string) {
  const encoded = encodeURIComponent(analysisId);
  const data = await (await read(`/api/v1/amr/analysis/${encoded}`)).json();
  assert.equal(data.manifest.final_status, expectedStatus);
  for (const format of ['zip', 'pdf']) {
    const path = `/api/v1/amr/analysis/${encoded}/export${format === 'zip' ? '/zip' : '?format=pdf'}`;
    const response = await read(path);
    assert.match(response.headers.get('content-type') ?? '', new RegExp(`application/${format}`));
    assert.ok(response.headers.get('content-disposition')?.includes(analysisId), "Backend filename must identify the selected analysis");
    assert.equal(response.headers.get('access-control-allow-origin'), origin);
    assert.match(response.headers.get('access-control-expose-headers') ?? '', /content-disposition/i);
    const bytes = new Uint8Array(await response.arrayBuffer());
    if (format === 'pdf') assert.equal(new TextDecoder().decode(bytes.subarray(0, 5)), '%PDF-');
    else {
      const entries = unzipSync(bytes);
      const manifest = Object.entries(entries).find(([name]) => name.endsWith('/manifest.json'))?.[1];
      assert.ok(manifest, 'ZIP must retain the backend analysis manifest');
      assert.equal(JSON.parse(new TextDecoder().decode(manifest)).analysis_id, analysisId);
    }
  }
}

test("live COMPLETED files preserve identity, CORS, server filename and binary content", { skip: !(enabled && completeId) }, async () => {
  assert.ok(completeId);
  await verifyFiles(completeId, 'COMPLETED');
});

test("live PARTIAL files retain the existing partial analysis", { skip: !(enabled && partialId) }, async () => {
  assert.ok(partialId);
  await verifyFiles(partialId, 'PARTIAL');
});