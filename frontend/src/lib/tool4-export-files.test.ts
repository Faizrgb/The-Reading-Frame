import { test } from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { tool4Pdf } from "./tool4-export-files";
import type { Tool4Export } from "./tool4-export-data";

test("AMR report completes with long reference identifiers without recursive pagination failure", async () => {
  const originalFetch = globalThis.fetch;
  globalThis.fetch = (async (input) => {
    const filename = String(input).endsWith('ReportSans-Bold.ttf') ? 'ReportSans-Bold.ttf' : 'ReportSans.ttf';
    return new Response(readFileSync(new URL(`../../public/fonts/${filename}`, import.meta.url)));
  }) as typeof fetch;
  const result: Tool4Export = {
    mode: 'advanced', sequence: 'ACGT', contig: 'test-contig',
    payload: {
      analysis_id: 'report-pagination-test', manifest: { analysis_id: 'report-pagination-test', final_status: 'COMPLETED' },
      raw_observations: [], reconciled_findings: [], disclaimers: [],
      normalized_evidence: [{
        evidence_id: 'evidence-long-reference', raw_observation_id: 'raw-long-reference', status: 'REPORTED',
        detection: { reference_id: 'LONG_REFERENCE_IDENTIFIER_'.repeat(25), gene: 'test-gene', identity: 99.5 },
        provenance: { source_resource: 'megares' }, resistance: {},
      }],
    },
  };
  try {
    const bytes = await tool4Pdf(result, '2026-11-26T00:00:00Z');
    assert.equal(new TextDecoder().decode(bytes.subarray(0, 5)), '%PDF-');
    assert.ok(bytes.length > 1000);
  } finally {
    globalThis.fetch = originalFetch;
  }
});