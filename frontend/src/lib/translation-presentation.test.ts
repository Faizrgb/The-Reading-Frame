import { test } from "node:test";
import assert from "node:assert/strict";
import { hasComparison, resultColumns, resultRows, searchCodons } from "./translation-presentation";

test("Presentation preserves all returned rows, precision, zero, false and null", () => {
  const rows = Array.from({ length: 2001 }, (_, i) => ({ codon_index: i, gc_percent: 11.12345678, has_stop: false, pi: null }));
  assert.deepEqual(resultRows(rows), rows);
  assert.equal(resultRows(rows).length, 2001);
  assert.deepEqual(resultRows([0, false, null]), [{ value: 0 }, { value: false }, { value: null }]);
});

test("Table columns include conditional metrics from later records", () => {
  assert.deepEqual(resultColumns([{ codon: "AAA" }, { codon: "ATG", rscu: 1, quality_metric: 0 }]), ["codon", "rscu", "quality_metric"]);
});

test("Codon search matches returned codon and amino acid without changing rows", () => {
  const rows = [{ codon: "ATG", amino_acid: "M", rscu: 1 }, { codon: "AAA", amino_acid: "K", rscu: 2 }];
  assert.deepEqual(searchCodons(rows, " atg "), [rows[0]]);
  assert.deepEqual(searchCodons(rows, "k"), [rows[1]]);
  assert.deepEqual(searchCodons(rows, "TGG"), []);
  assert.equal(searchCodons(rows, ""), rows);
});

test("Genetic comparison appears only for nonempty returned comparison results", () => {
  for (const value of [undefined, null, [], {}, { results: [] }]) assert.equal(hasComparison(value), false);
  assert.equal(hasComparison({ results: [{ genetic_code_id: 1, orf_count: 0 }] }), true);
});