import type { HomologyV2JobStatusResponse, HomologyV2JobSubmitRequest, HomologyV2Report } from "./homology-v2-types";
import type { StructureSource } from "@/components/workspace/structure-viewer";

export const HOMOLOGY_TIER = { label: "Tier 4 — On-demand Homology Model", nature: "ProMod3 computational homology model" } as const;
export const HOMOLOGY_POLL_MS = 2500;
const ACTIVE = new Set(["not_started", "searching", "templates_found", "ready_for_model", "modeling"]);
const TERMINAL = new Set(["completed", "failed", "no_suitable_template", "unavailable"]);
export const isTerminalHomology = (status: string) => TERMINAL.has(status);
export const homologyPollInterval = (status?: string) => status && ACTIVE.has(status) ? HOMOLOGY_POLL_MS : false;
export const homologySequence = (sequence: string) => sequence.replace(/^>.*$/gm, "").replace(/\s+/g, "").toUpperCase();
export const isCurrentHomology = (sequence: string, submitted: string | undefined) => submitted !== undefined && homologySequence(sequence) === submitted;
export const hasHomologyModel = (job: Pick<HomologyV2JobStatusResponse, "lifecycle_status" | "model_available">) => job.lifecycle_status === "completed" && job.model_available === true;

export function homologyRequest(sequence: string, pdbId: string, chain: string, customPdb?: string): HomologyV2JobSubmitRequest {
  const target = homologySequence(sequence);
  if (!target || !/^[ACDEFGHIKLMNPQRSTVWY]+$/.test(target)) throw new Error("Enter a target sequence containing standard amino acid letters (raw sequence or FASTA).");
  const author = chain.trim();
  if (!author || /\s/.test(author)) throw new Error("Select or enter an author chain ID for the template.");
  if (customPdb !== undefined) {
    if (!/^ATOM  /m.test(customPdb)) throw new Error("Choose a local PDB template containing ATOM records.");
    return { target_sequence: target, template_chain_id: author, template_pdb_text: customPdb };
  }
  const pdb = pdbId.trim().toUpperCase();
  if (!/^[1-9][A-Z0-9]{3}$/.test(pdb)) throw new Error("Select an experimental template or enter a valid four-character PDB ID.");
  return { target_sequence: target, template_pdb_id: pdb, template_chain_id: author };
}

/** Generated coordinates do not inherit the TEMPLATE's chain mapping. */
export function homologyModelSource(job: Pick<HomologyV2JobStatusResponse, "lifecycle_status" | "model_available" | "job_id" | "generated_structure_id" | "model_structure_id">, url: string, report?: HomologyV2Report): StructureSource {
  if (!hasHomologyModel(job)) throw new Error("This job has not returned an available completed model.");
  if (report) {
    if (report.job_id !== job.job_id) throw new Error("The modelling report belongs to a different job. The model has not been loaded.");
    if (!report.generated_structure_id || report.generated_structure_id !== job.generated_structure_id) {
      throw new Error("The generated structure ID in the report does not match the current job. The model has not been loaded.");
    }
  }
  return { id: report?.generated_structure_id ?? job.generated_structure_id ?? job.model_structure_id ?? job.job_id, url, format: "pdb", tier: HOMOLOGY_TIER.label, provenance: HOMOLOGY_TIER.nature, verified: false, key: `homology:${job.job_id}` };
}

export type AlignmentKind = "identical" | "similar" | "mismatch" | "insertion" | "deletion";
export function alignmentKind(target: string, template: string, match: string): AlignmentKind {
  if (target === "-") return "deletion";
  if (template === "-") return "insertion";
  if (target === template) return "identical";
  if (["+", ":", "."].includes(match)) return "similar";
  return "mismatch";
}

export function reportObject(value: unknown): Record<string, unknown> | null {
  return value !== null && typeof value === "object" && !Array.isArray(value) ? value as Record<string, unknown> : null;
}
export const reportValue = (value: unknown): string => value == null ? "—" : typeof value === "string" ? value : typeof value === "object" ? JSON.stringify(value, null, 2) : String(value);
export const reportLabel = (key: string) => key.replace(/_/g, " ").replace(/^./, (letter) => letter.toUpperCase());