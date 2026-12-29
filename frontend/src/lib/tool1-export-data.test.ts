import { describe, it as test } from "node:test";
import assert from "node:assert/strict";
import { csvText, datasetsFor, escapeHtml, fastaFor, htmlReport, isCurrentResult, type ExportResult } from "./tool1-export-data";
import type { PairwiseAlignmentResponse } from "./api";

const alignment = {
  alignment_id: "alignment-test", sequence_a_id: "a", sequence_b_id: "b", aligned_sequence_a: "AC-G", aligned_sequence_b: "ACTG",
  score: 1.234567890123, position_map: Array.from({ length: 101 }, (_, i) => ({ column_index_0based: i, alignment_position_1based: i + 1, seq_a_pos_1based: i === 2 ? null : i + 1, base_a: i === 2 ? "-" : "A", base_b: "A" })),
  conserved_regions: [{ start: 1, end: 2, sequence: "AC" }], variable_regions: [{ variation_type: "insertion", sequence_a: "-", sequence_b: "T" }],
  differences_a_to_b: [{ event_type: "INSERTION_IN_B", context_5p: 'A,"C\nG', pos_a_1based: null }],
  reverse_complement_comparison: { forward_score: 1.1, reverse_score: 2.2, best_orientation: "reverse" },
} as unknown as PairwiseAlignmentResponse;
const result: ExportResult = { kind: "alignment", payload: alignment };
const expect = (actual: unknown) => ({
  toBe: (expected: unknown) => assert.equal(actual, expected),
  toBeNull: () => assert.equal(actual, null),
  toHaveLength: (length: number) => assert.equal((actual as { length: number } | undefined)?.length, length),
  toContain: (text: string) => assert.ok(String(actual).includes(text)),
  not: { toContain: (text: string) => assert.ok(!String(actual).includes(text)) },
});

describe("Tool 1 scientific export integrity", () => {
  test("exports every mapping record, including row 101 and original coordinate conventions", () => {
    const table = datasetsFor(result).find((d) => d.name === "alignment_position_map");
    expect(table?.rows).toHaveLength(101);
    expect(table?.rows[100]?.['column_index_0based']).toBe(100);
    expect(table?.rows[100]?.['alignment_position_1based']).toBe(101);
    expect(table?.rows[2]?.['seq_a_pos_1based']).toBeNull();
  });
  test("FASTA retains original gaps and distinct sequence headers", () => {
    expect(fastaFor(result)).toBe(">a role=sequence_A alignment=alignment-test\nAC-G\n>b role=sequence_B alignment=alignment-test\nACTG\n");
  });
  test("CSV escapes commas quotes and newlines without losing precision", () => {
    expect(csvText({ name: "test", columns: ["context", "score", "missing"], rows: [{ context: 'A,"C\nG', score: alignment.score, missing: null }] })).toBe('"context","score","missing"\r\n"A,""C\nG","1.234567890123",""\r\n');
  });
  test("nested restriction fragments and long k-mer positions are retained", () => {
    const payload = { advanced: { restriction_digestion_analysis: { results: [{ enzyme_name: "EcoRI", fragments: [{ sequence: "ACGT", start_1based: 1 }] }] }, low_complexity_analysis: { repeated_kmers: [{ kmer: "AC", positions_1based: Array.from({ length: 1000 }, (_, i) => i + 1) }] } } };
    const tables = datasetsFor({ kind: "sequence_analysis", payload } as unknown as ExportResult);
    expect(tables.find((d) => d.name.endsWith("record_1_fragments"))?.rows[0]?.['sequence']).toBe("ACGT");
    expect(tables.find((d) => d.name.endsWith("repeated_kmers"))?.rows[0]?.['positions_1based']).toHaveLength(1000);
  });
  test("standalone HTML escapes untrusted data and includes complete hidden evidence", () => {
    expect(escapeHtml('<script>"&')).toBe("&lt;script&gt;&quot;&amp;");
    const html = htmlReport(result, "2026-10-17T23:30:00.000Z");
    expect(html).toContain("reverse complement comparison");
    expect(html).toContain("INSERTION_IN_B");
    expect(html).toContain("@media print");
    expect(html).not.toContain('<script');
  });
  test("changed inputs or settings exclude stale results", () => { expect(isCurrentResult("new-input", "old-input", false, false)).toBe(false); });
  test("pending reruns exclude previous results", () => { expect(isCurrentResult("input", "input", true, false)).toBe(false); });
  test("failed reruns exclude previous results", () => { expect(isCurrentResult("input", "input", false, true)).toBe(false); });
  test("matching successful results remain exportable", () => { expect(isCurrentResult("input", "input", false, false)).toBe(true); });
  test("no suitable sequence means no FASTA file", () => { expect(fastaFor({ kind: "sequence_analysis", payload: {} })).toBeNull(); });
  test("nested array evidence inside record objects remains structured and complete", () => {
    const nested = { ...alignment, conserved_regions: [{ provenance: { evidence: [{ position_1based: 42, source: "backend" }] } }] };
    const table = datasetsFor({ kind: "alignment", payload: nested } as unknown as ExportResult).find((d) => d.name === "alignment_conserved_regions");
    assert.deepEqual(table?.rows[0]?.['provenance.evidence'], [{ position_1based: 42, source: "backend" }]);
  });
});