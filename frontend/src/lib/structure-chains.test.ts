import { test } from "node:test";
import assert from "node:assert/strict";
import { chainMapping } from "./structure-chains";
import type { StructureHit } from "./api";

const base: StructureHit = { structure_id: "11SY", evidence_tier: "tier_1_experimental", resource: "rcsb_pdb", is_experimental: true, disclaimer: "" };

test("11SY ubiquitin defaults to author chain H and keeps all four copies", () => {
  const m = chainMapping({
    ...base,
    chain_id: "H",
    auth_chain_id: "H",
    label_chain_id: "B",
    entity_id: "2",
    entity_description: "Ubiquitin",
    matched_chains: [
      { label_asym_id: "B", auth_asym_id: "H", entity_id: "2", unobserved_residue_count: 0 },
      { label_asym_id: "C", auth_asym_id: "I", entity_id: "2", unobserved_residue_count: 1 },
      { label_asym_id: "D", auth_asym_id: "J", entity_id: "2", unobserved_residue_count: 2 },
      { label_asym_id: "E", auth_asym_id: "K", entity_id: "2", unobserved_residue_count: 3 },
    ],
  });
  assert.equal(m.status, "mapped");
  assert.equal(m.defaultAuth, "H");
  assert.deepEqual(m.copies.map((c) => `${c.label}->${c.auth}`), ["B->H", "C->I", "D->J", "E->K"]);
  assert.deepEqual(m.copies.map((c) => c.unobserved), [0, 1, 2, 3]);
});

test("a legacy chain_id alone is unmapped, never claimed as the match", () => {
  const m = chainMapping({ ...base, chain_id: "A" });
  assert.equal(m.status, "unmapped");
  assert.equal(m.defaultAuth, null);
});

test("matched_chains is read by asym field names only", () => {
  const m = chainMapping({
    ...base,
    chain_id: "A",
    matched_chains: [{ label_chain_id: "B", auth_chain_id: "H", entity_id: "2" }],
  });
  assert.equal(m.status, "unmapped");
  assert.equal(m.defaultAuth, null);
  assert.deepEqual(m.copies, []);
});

test("nested-only metadata supplies the default author chain", () => {
  const m = chainMapping({
    ...base,
    chain_id: "A",
    matched_chains: [
      { label_asym_id: "B", auth_asym_id: "H", unobserved_residue_count: 4 },
      { label_asym_id: "C", auth_asym_id: "I" },
    ],
  });
  assert.equal(m.status, "mapped");
  assert.equal(m.defaultAuth, "H");
  assert.deepEqual(m.copies.map((c) => `${c.label}->${c.auth}`), ["B->H", "C->I"]);
  assert.deepEqual(m.copies.map((c) => c.unobserved), [4, null]);
});

test("unobserved residue counts are never invented", () => {
  const m = chainMapping({
    ...base,
    chain_id: "H",
    auth_chain_id: "H",
    label_chain_id: "B",
    entity_id: "2",
    matched_chains: [{ label_asym_id: "B", auth_asym_id: "H", entity_id: "2" }],
  });
  assert.equal(m.copies.length, 1);
  assert.equal(m.copies[0]?.unobserved, null);
});
