import { shown, type AMRMutation, type AMRProvenance, type ReconciledFinding } from "./api";

const visibleText = (value?: string | null) => {
  const text = shown(value);
  if (!text || ["NOT_APPLICABLE", "NOT_DETECTED", "NOT_ASSESSED", "UNKNOWN"].includes(text.toUpperCase())) return undefined;
  return text;
};
export const amrText = (value?: string | null) => visibleText(value) ?? "—";
export const amrList = (values?: string[] | null) => {
  const visible = (values ?? []).filter((value) => visibleText(value));
  return visible.length ? visible.join(", ") : "—";
};
export const amrWords = (state?: string | null) => amrText(state).replace(/_/g, " ").toLowerCase();
export const amrResourceName = (provenance: AMRProvenance) =>
  amrText(provenance.source_resource ?? provenance.resource);

export function amrMutationLabel(mutation: AMRMutation): string {
  const notation = shown(mutation.mutation_notation);
  if (notation) return notation;
  const ref = shown(mutation.amino_acid_ref);
  const alt = shown(mutation.amino_acid_alt);
  if (ref && mutation.protein_position != null) return `${ref}${mutation.protein_position}${alt ?? ""}`;
  const nucleotideRef = shown(mutation.nucleotide_ref);
  const nucleotideAlt = shown(mutation.nucleotide_alt);
  if (nucleotideRef && mutation.genomic_position != null) return `${nucleotideRef}${mutation.genomic_position}${nucleotideAlt ?? ""}`;
  return "—";
}

/** Presentation counts only: one association per reconciled determinant per returned class.
 * These are not read counts, prevalence estimates, susceptibility predictions or MDR calls. */
export function resistomeClassCounts(findings: ReconciledFinding[]) {
  const counts = new Map<string, number>();
  for (const finding of findings) {
    for (const name of new Set((finding.reconciled_resistance.antimicrobial_class ?? []).filter((value) => shown(value)))) {
      counts.set(name, (counts.get(name) ?? 0) + 1);
    }
  }
  return [...counts].map(([name, count]) => ({ name, count })).sort((a, b) => b.count - a.count || a.name.localeCompare(b.name));
}
