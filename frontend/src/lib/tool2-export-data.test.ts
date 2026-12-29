import { describe, it } from "node:test";
import assert from "node:assert/strict";
import { csvText, reportDatasets, reportValue, translationDatasets, translationFasta, translationHtml } from "./tool2-export-data";
import type { TranslationResult } from "./translation-request";

const orf = { orf_id: "orf_A", frame: -1, strand: "-", status: "COMPLETE", nt_start: 9, nt_end: 1, protein_sequence: "MK-*", molecular_weight_da: 123.4567890123 };
const result: TranslationResult = { kind: "advanced", payload: { analysis_id: "real-id", clean_sequence: "ATGAAATAA", orfs: [orf], all_orfs: [orf], coordinate_maps: { "-1": Array.from({ length: 2001 }, (_, i) => ({ aa_pos_0based: i, nt_start_1based: 6003 - i * 3 })) }, extension: { nested: [{ value: 'A,"B\nC', provenance: { source: "backend" } }] } } };
describe("Tool 2 scientific exports", () => {
  it("retains all 2001 map records and original coordinates beyond report pagination", () => {
    const table = translationDatasets(result).find((t) => t.name === "translation_coordinate_maps_-1");
    assert.equal(table?.rows.length, 2001);
    assert.equal(table?.rows[2000]?.['aa_pos_0based'], 2000);
    assert.equal(table?.rows[2000]?.['nt_start_1based'], 3);
    assert.equal(reportDatasets(result).find((t) => t.name === table?.name)?.rows.length, 100);
  });
  it("FASTA uses returned proteins, strand/frame/ORF status and retains gaps/stops without duplicate aliases", () => {
    const fasta = translationFasta(result);
    assert.ok(fasta?.includes("frame=-1 strand=- orf_id=orf_A status=COMPLETE nt_start=9 nt_end=1"));
    assert.ok(fasta?.includes("\nMK-*\n"));
    assert.equal(fasta?.split(">").length, 2);
    assert.ok(!fasta?.includes("ATGAAATAA"));
  });
  it("never uses nucleotide fields as protein FASTA", () => {
    assert.equal(translationFasta({ kind: "advanced", payload: { clean_sequence: "ATG", frames: [{ nucleotide_sequence: "ATG" }] } }), null);
  });
  it("limits report cells to 420 original characters with an explicit full-data notice", () => {
    const text = "A".repeat(421);
    assert.equal(reportValue(text), "A".repeat(420) + " … [complete value in JSON/CSV]");
    const data: TranslationResult = { kind: "advanced", payload: { warning: text } };
    assert.equal(translationDatasets(data)[0]?.rows[0]?.['value'], text);
  });
  it("CSV retains precision and escapes nested values", () => {
    const table = translationDatasets(result).find((t) => t.name === "translation_orfs");
    assert.ok(table);
    assert.ok(csvText(table).includes('"123.4567890123"'));
    const nested = translationDatasets(result).find((t) => t.name === "translation_extension_nested");
    assert.deepEqual(nested?.rows[0]?.['provenance'], { source: "backend" });
  });
  it("only removes byte-equivalent CSV alias tables", () => {
    assert.equal(translationDatasets(result).some((t) => t.name === "translation_all_orfs"), false);
    const different: TranslationResult = { kind: "advanced", payload: { ...result.payload, all_orfs: [{ ...orf, status: "PARTIAL" }] } };
    assert.equal(translationDatasets(different).some((t) => t.name === "translation_all_orfs"), true);
  });
  it("report generation preserves the original response and escapes untrusted data", () => {
    const before = JSON.stringify(result.payload);
    const html = translationHtml({ kind: "advanced", payload: { ...result.payload, warning: '<script>alert("x")</script>' } }, "2026-10-18T02:01:00Z");
    assert.ok(html.includes("&lt;script&gt;"));
    assert.ok(!html.includes("<script>"));
    assert.equal(JSON.stringify(result.payload), before);
  });
});