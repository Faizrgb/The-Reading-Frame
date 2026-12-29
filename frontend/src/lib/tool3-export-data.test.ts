import { describe, it } from "node:test";
import assert from "node:assert/strict";
import { tool3Charts, tool3Datasets, tool3Fasta, tool3Html, reportDatasets, type Tool3Export } from "./tool3-export-data";

const points = Array.from({ length: 150 }, (_, i) => ({ position: i + 1, value: i / 7 }));
const advanced: Tool3Export = {
  workflow: "protein", mode: "advanced", sequence: ">sp|P1 test protein\nMATL AELL\nKQ*", label: null,
  payload: {
    analysis_id: "a1", protein_id: "p1", molecular_weight: 1234.567891,
    amino_acid_percentages: { A: 25.123456, L: 12.5 },
    charge_vs_ph: { points: [{ ph: 2, charge: 3.1 }, { ph: 7, charge: -0.4 }], isoelectric_point: 5.35, note: "n" },
    grouped_composition: { groups: { acidic: { count: 2, percent: 10 }, basic: { count: 1, percent: 5 } }, note: "g" },
    multi_scale_profiles: [{ scale_name: "Hopp-Woods", unit: "kcal/mol", points }],
  },
};
describe("Tool 3 exports", () => {
  it("FASTA contains the submitted residues only, with an informative header", () => {
    const fasta = tool3Fasta(advanced)!;
    assert.match(fasta, /^>sp\|P1 molecule=protein .*analysis_id=a1 protein_id=p1/);
    assert.equal(fasta.split("\n")[1], "MATLAELLKQ*");
  });
  it("keyed residue groups become one table with original fields", () => {
    const t = tool3Datasets(advanced).find((d) => d.name === "protein_grouped_composition_groups");
    assert.deepEqual(t?.rows, [{ key: "acidic", count: 2, percent: 10 }, { key: "basic", count: 1, percent: 5 }]);
  });
  it("CSV datasets keep all profile points and full precision; reports preview 100 rows", () => {
    const name = "protein_multi_scale_profiles_record_1_points";
    assert.equal(tool3Datasets(advanced).find((d) => d.name === name)?.rows.length, 150);
    assert.equal(reportDatasets(advanced).find((d) => d.name === name)?.rows.length, 100);
    assert.ok(tool3Datasets(advanced).some((d) => d.rows.some((r) => r["value"] === 25.123456)));
  });
  it("charts use returned points only", () => {
    const charts = tool3Charts(advanced);
    assert.deepEqual(charts[0]?.points, [[2, 3.1], [7, -0.4]]);
    assert.equal(charts[1]?.points.length, 150);
  });
  it("HTML escapes untrusted text and does not mutate the payload", () => {
    const before = JSON.stringify(advanced.payload);
    const html = tool3Html({ ...advanced, payload: { ...advanced.payload, label: "<script>x</script>" } }, "2026-10-23");
    assert.ok(html.includes("&lt;script&gt;") && !html.includes("<script>"));
    assert.equal(JSON.stringify(advanced.payload), before);
  });
});
