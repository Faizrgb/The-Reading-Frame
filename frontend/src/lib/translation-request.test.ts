import { test } from "node:test";
import assert from "node:assert/strict";
import { isCurrentTranslation, requestTranslation, type TranslationSubmission } from "./translation-request";
import { ApiError, api, type TranslateResponse } from "./api";

const submission: TranslationSubmission = {
  research: false, body: { sequence_text: "ATGAAATAA", genetic_code_id: 1, min_orf_length_aa: 30 },
};

test("Research Mode OFF calls baseline with the unchanged verified payload", async () => {
  const baseline = {} as TranslateResponse;
  const result = await requestTranslation(submission, {
    translate: async (body) => { assert.deepEqual(body, submission.body); return baseline; },
    translateAdvanced: async () => { throw new Error("Wrong endpoint"); },
  });
  assert.equal(result.kind, "baseline");
  assert.equal(result.payload, baseline);
});

test("Research Mode ON calls advanced and retains the entire nested response", async () => {
  const advanced = { analysis_id: "example", frames: [{ protein_sequence: "MK*" }], nested: { rows: [1, null, 3] } };
  const result = await requestTranslation({ ...submission, research: true }, {
    translate: async () => { throw new Error("Wrong endpoint"); },
    translateAdvanced: async (body) => { assert.deepEqual(body, submission.body); return advanced; },
  });
  assert.equal(result.kind, "advanced");
  assert.equal(result.payload, advanced);
});

test("Input, genetic code, ORF threshold and mode changes invalidate previous results", () => {
  assert.equal(isCurrentTranslation(submission, undefined), false);
  assert.equal(isCurrentTranslation(submission, submission), true);
  for (const body of [{ ...submission.body, sequence_text: "ATGTAA" },
    { ...submission.body, genetic_code_id: 2 }, { ...submission.body, min_orf_length_aa: 1 }]) {
    assert.equal(isCurrentTranslation({ ...submission, body }, submission), false);
  }
  assert.equal(isCurrentTranslation({ ...submission, research: true }, submission), false);
});

test("Client methods use /api/v1 translation endpoints and preserve errors", async () => {
  const original = globalThis.fetch;
  const urls: string[] = [];
  globalThis.fetch = async (input, init) => {
    urls.push(String(input));
    assert.equal(init?.method, "POST");
    assert.deepEqual(JSON.parse(String(init?.body)), submission.body);
    return new Response(JSON.stringify({ detail: "Invalid sequence" }), { status: 422 });
  };
  try {
    await assert.rejects(api.translate(submission.body), (e: unknown) => e instanceof ApiError && e.status === 422);
    await assert.rejects(api.translateAdvanced(submission.body), (e: unknown) => e instanceof ApiError && e.message === "Invalid sequence");
    assert.ok(urls[0]?.endsWith("/api/v1/translate"));
    assert.ok(urls[1]?.endsWith("/api/v1/translate/advanced"));
  } finally { globalThis.fetch = original; }
});