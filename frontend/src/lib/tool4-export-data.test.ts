import { describe, it } from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { unzipSync, strFromU8 } from "fflate";
import type { AMRAnalysisResponse } from "./api";
import { AMR_REPORT_CELL_LIMIT, AMR_REPORT_ROW_LIMIT, tool4Datasets, tool4Fasta, tool4Html, type Tool4Export } from "./tool4-export-data";
import { tool4File, tool4Zip } from "./tool4-export-files";

const long = "A".repeat(AMR_REPORT_CELL_LIMIT + 50);
const payload = {
  analysis_id: "amr_test_1",
  reconciled_findings: [{ finding_id: "finding-1", resistance: { antimicrobial_class: ["betalactams"] } }],
  normalized_evidence: Array.from({ length: AMR_REPORT_ROW_LIMIT + 2 }, (_, index) => ({ evidence_id: `evidence-${index}`, provenance: { source_resource: "megares" }, detection: { allele: index === 0 ? long : "TEM-1" }, raw: ["kept", "as", "JSON"] })),
  raw_observations: [{ observation_id: "observation-1", resource: "megares", status: "OBSERVED", raw_data: { markup: "<script>alert(1)</script>" } }],
  manifest: { input_id: "input-1", final_status: "COMPLETED", selected_resources: ["megares"], completed_resources: ["megares"] },
  interpretation: { simple_mode: { headline: "One predicted determinant", drug_classes_associated: ["betalactams"] } },
  disclaimers: ["Computational prediction only."],
} as unknown as AMRAnalysisResponse;
const result: Tool4Export = { payload, sequence: ">sample\nACGTN", contig: "sample", mode: "baseline" };

describe("Tool 4 complete and honest exports", () => {
  it("CSV datasets retain every returned evidence record and nested values", () => {
    const tables = tool4Datasets(result);
    const evidence = tables.find((table) => table.name === "amr_normalized_evidence");
    assert.equal(evidence?.rows.length, AMR_REPORT_ROW_LIMIT + 2);
    assert.equal(evidence?.rows[0]?.["provenance.source_resource"], "megares");
    assert.equal(evidence?.rows[0]?.["detection.allele"], long);
    assert.deepEqual(evidence?.rows[0]?.["raw"], ["kept", "as", "JSON"]);
  });
  it("HTML explicitly limits report previews and escapes untrusted raw values", () => {
    const html = tool4Html(result, "2026-01-01T00:00:00Z");
    assert.match(html, new RegExp(`${AMR_REPORT_ROW_LIMIT} rows per table`));
    assert.equal(html.includes("<script>alert(1)</script>"), false);
    assert.match(html, /&lt;script&gt;alert\(1\)&lt;\/script&gt;/);
    assert.match(html, /\[complete value in JSON\/CSV\]/);
  });
  it("JSON retains the original complete payload and FASTA retains the submitted sequence", async () => {
    const json = await tool4File(result, "json", "2026-01-01T00:00:00Z");
    assert.deepEqual(JSON.parse(await json.blob.text()), payload);
    assert.equal(tool4Fasta(result), ">sample\nACGTN\n");
  });
  it("ZIP contains complete JSON, all CSV records, FASTA and real report files", async () => {
    const originalFetch = globalThis.fetch;
    globalThis.fetch = async (input, init) => {
      const url = String(input);
      if (url.startsWith("/fonts/")) return new Response(await readFile(new URL(`../../public${url}`, import.meta.url)));
      return originalFetch(input, init);
    };
    try {
      const file = await tool4Zip(result);
      const files = unzipSync(new Uint8Array(await file.blob.arrayBuffer()));
      const evidenceCsv = files["tables/amr_normalized_evidence.csv"];
      assert.ok(evidenceCsv);
      assert.equal(strFromU8(evidenceCsv).trim().split("\n").length, AMR_REPORT_ROW_LIMIT + 3);
      assert.deepEqual(JSON.parse(strFromU8(files["data/amr_amr_test_1_response.json"]!)), payload);
      assert.match(strFromU8(files["sequences/amr_amr_test_1_submitted_sequence.fasta"]!), /ACGTN/);
      assert.ok(files["reports/amr_amr_test_1_report.html"]);
      const pdf = files["reports/amr_amr_test_1_report.pdf"];
      assert.ok(pdf);
      assert.equal(strFromU8(pdf.subarray(0, 5)), "%PDF-");
    } finally {
      globalThis.fetch = originalFetch;
    }
  });
});
