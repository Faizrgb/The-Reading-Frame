import { test } from "node:test";
import assert from "node:assert/strict";
import type { AdvancedProteinResponse, ProteinAnalyzeResponse } from "./api";
import { isCurrentProtein, proteinFingerprint, requestProtein, type ProteinSubmission } from "./protein-request";

const submission: ProteinSubmission = {
  research: false,
  body: { sequence: "MATLAE", label: "demo", hydrophobicity_window: 9, orf_candidate_id: null },
};

function mockClient(calls: string[]) {
  return {
    analyzeProtein: async (_body: unknown) => {
      calls.push("baseline");
      return { analysis_id: "b" } as ProteinAnalyzeResponse;
    },
    analyzeProteinAdvanced: async (_body: unknown) => {
      calls.push("advanced");
      return { analysis_id: "a" } as AdvancedProteinResponse;
    },
  };
}

test("Research Mode OFF calls the baseline endpoint", async () => {
  const calls: string[] = [];
  const result = await requestProtein({ ...submission, research: false }, mockClient(calls));
  assert.deepEqual(calls, ["baseline"]);
  assert.equal(result.kind, "baseline");
});

test("Research Mode ON calls the advanced endpoint", async () => {
  const calls: string[] = [];
  const result = await requestProtein({ ...submission, research: true }, mockClient(calls));
  assert.deepEqual(calls, ["advanced"]);
  assert.equal(result.kind, "advanced");
});

test("fingerprint changes when the sequence changes", () => {
  const edited: ProteinSubmission = { ...submission, body: { ...submission.body, sequence: "MATLAEG" } };
  assert.equal(isCurrentProtein(edited, submission), false);
  assert.notEqual(proteinFingerprint(edited), proteinFingerprint(submission));
});

test("fingerprint changes when Research Mode is toggled", () => {
  assert.equal(isCurrentProtein({ ...submission, research: true }, submission), false);
});

test("identical submission is recognized as current", () => {
  assert.equal(isCurrentProtein(submission, { ...submission, body: { ...submission.body } }), true);
});
