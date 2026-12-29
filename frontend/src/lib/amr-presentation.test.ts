import { describe, it } from "node:test";
import assert from "node:assert/strict";
import type { AMRMutation, AMRProvenance, ReconciledFinding } from "./api";
import { amrMutationLabel, amrResourceName, amrText, resistomeClassCounts } from "./amr-presentation";

const provenance: AMRProvenance = { source_resource: "megares" };
const mutation: AMRMutation = { target: "gyrA", genomic_position: 123, mutation_notation: "S83L", amino_acid_ref: "S", amino_acid_alt: "L" };

describe("AMR backend field presentation", () => {
  it("uses source_resource and the backend mutation notation", () => {
    assert.equal(amrResourceName(provenance), "megares");
    assert.equal(amrMutationLabel(mutation), "S83L");
    assert.equal(amrResourceName({ source_resource: "card_rgi", resource: "wrong" }), "card_rgi");
  });
  it("omits backend missing-value sentinels without inventing values", () => {
    assert.equal(amrText("NOT_PROVIDED"), "—");
    assert.equal(amrText("not_applicable"), "—");
    assert.equal(amrText("beta-lactamase"), "beta-lactamase");
  });
  it("counts returned determinant-class associations, not reads or resistance prevalence", () => {
    const finding = (id: string, classes: string[]) => ({ finding_id: id, reconciled_resistance: { antimicrobial_class: classes } }) as unknown as ReconciledFinding;
    assert.deepEqual(resistomeClassCounts([finding("a", ["betalactams", "betalactams"]), finding("b", ["betalactams", "aminoglycosides"])]), [
      { name: "betalactams", count: 2 }, { name: "aminoglycosides", count: 1 },
    ]);
  });
});
