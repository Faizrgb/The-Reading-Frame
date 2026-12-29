import type { StructureHit } from "@/lib/api";

/**
 * One matching copy of the query entity inside a structure.
 *
 * `auth` and `label` are the backend's author/label asymmetric identifiers: top-level
 * `auth_chain_id`/`label_chain_id` on a hit, and `auth_asym_id`/`label_asym_id` inside
 * `matched_chains`. `unobserved` is the backend-reported count of residues that are absent
 * from the coordinates; it stays null when the backend does not report it.
 */
export type ChainCopy = { auth: string | null; label: string | null; entity: string | null; unobserved: number | null };

export type ChainMapping = {
  /** "mapped" only when the backend reported an author chain we can select in the viewer. */
  status: "mapped" | "unmapped";
  copies: ChainCopy[];
  /** Author chain ID to focus by default (3Dmol reads author chain IDs from both PDB and mmCIF). */
  defaultAuth: string | null;
  entityDescription: string | null;
};

const str = (v: unknown): string | null => (typeof v === "string" && v.trim() ? v.trim() : typeof v === "number" ? String(v) : null);

const num = (v: unknown): number | null =>
  typeof v === "number" ? (Number.isFinite(v) ? v : null) : typeof v === "string" && v.trim() && Number.isFinite(Number(v)) ? Number(v) : null;

/**
 * Builds the chain mapping purely from backend-returned fields. A legacy `chain_id` alone is
 * treated as ambiguous: it is not known whether it is an author or label identifier.
 */
export function chainMapping(hit: StructureHit): ChainMapping {
  const copies: ChainCopy[] = [];
  const byKey = new Map<string, ChainCopy>();
  const push = (c: ChainCopy) => {
    if (!c.auth && !c.label) return;
    const k = `${c.auth ?? ""}|${c.label ?? ""}`;
    const prev = byKey.get(k);
    if (!prev) {
      byKey.set(k, c);
      copies.push(c);
      return;
    }
    // Same copy reported twice: keep the first entry, fill in fields it did not carry.
    prev.auth ??= c.auth;
    prev.label ??= c.label;
    prev.entity ??= c.entity;
    prev.unobserved ??= c.unobserved;
  };

  const primary: ChainCopy = { auth: str(hit.auth_chain_id), label: str(hit.label_chain_id), entity: str(hit.entity_id), unobserved: null };
  push(primary);
  for (const m of Array.isArray(hit.matched_chains) ? hit.matched_chains : []) {
    if (!m || typeof m !== "object") continue;
    const r = m as { auth_asym_id?: unknown; label_asym_id?: unknown; entity_id?: unknown; unobserved_residue_count?: unknown };
    push({
      auth: str(r.auth_asym_id),
      label: str(r.label_asym_id),
      entity: str(r.entity_id) ?? primary.entity,
      unobserved: num(r.unobserved_residue_count),
    });
  }

  const defaultAuth = primary.auth ?? copies.find((c) => c.auth)?.auth ?? null;
  return {
    status: defaultAuth ? "mapped" : "unmapped",
    copies,
    defaultAuth,
    entityDescription: str(hit.entity_description),
  };
}
