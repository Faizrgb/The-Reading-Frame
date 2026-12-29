import { describe, it } from "node:test";
import assert from "node:assert/strict";
import type { AMRAnalysisResponse, ResourceCapability } from "./api";
import { amrDetectionResources, amrFingerprint, currentAmrResult, validateAmrSequence, type AmrSubmission } from "./amr-request";

const submission: AmrSubmission = { sequence: ">contig_1\nACGTN", contig: "contig_1", requestedResources: ["card_rgi", "resfinder"] };
const result = { analysis_id: "run-1" } as AMRAnalysisResponse;
const capability = (resource_id: string, role: string, inputs: string[]): ResourceCapability => ({ resource_id, display_name: resource_id, role, state: "AVAILABLE", supported_input_types: inputs });

describe("AMR input validation", () => {
  it("accepts raw and FASTA nucleotide sequences with IUPAC ambiguity codes", () => {
    assert.equal(validateAmrSequence("ACGTRYSWKMBDHVN\nacgt"), null);
    assert.equal(validateAmrSequence(">sample\nACGTN"), null);
  });
  it("rejects empty input, non-DNA text, and text before a FASTA header", () => {
    assert.match(validateAmrSequence(" ")!, /Enter a nucleotide sequence/);
    assert.match(validateAmrSequence("NOT-DNA")!, /Unsupported nucleotide characters/);
    assert.match(validateAmrSequence("ACGT\n>sample\nACGT")!, /before its first FASTA header|header must precede/);
  });
});

describe("AMR result identity and resources", () => {
  it("shows only the result matching the immutable submitted sequence, contig and resources", () => {
    assert.equal(currentAmrResult(result, submission, submission, false, false), true);
    assert.equal(currentAmrResult(result, submission, { ...submission, sequence: "ACGT" }, false, false), false);
    assert.equal(currentAmrResult(result, submission, submission, true, false), false);
    assert.equal(currentAmrResult(result, submission, submission, false, true), false);
  });
  it("resource ordering does not change a submission fingerprint", () => {
    assert.equal(amrFingerprint(submission), amrFingerprint({ ...submission, requestedResources: [...submission.requestedResources].reverse() }));
  });
  it("excludes structural resources and incompatible input modes from AMR selection", () => {
    const resources = amrDetectionResources([
      capability("card_rgi", "AMR_DETECTION_RESOURCE", ["nucleotide_fasta"]),
      capability("rcsb_pdb", "STRUCTURAL_RESOURCE", ["nucleotide_fasta"]),
      capability("protein_only", "AMR_DETECTION_RESOURCE", ["protein_sequence"]),
    ]);
    assert.deepEqual(resources.map((resource) => resource.resource_id), ["card_rgi"]);
  });
});
