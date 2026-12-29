import type { AMRAnalysisResponse, ResourceCapability } from "./api";

export type AmrSubmission = {
  sequence: string;
  contig: string;
  requestedResources: string[];
};

/** The AMR endpoint accepts one nucleotide FASTA/raw input. Validation is deliberately
 * limited to input integrity: it does not predict whether a sequence contains AMR. */
export function validateAmrSequence(input: string): string | null {
  if (!input.trim()) return "Enter a nucleotide sequence or FASTA record before running AMR analysis.";
  const lines = input.replace(/\r/g, "").split("\n");
  const firstContent = lines.find((line) => line.trim())?.trim() ?? "";
  const hasHeader = lines.some((line) => line.trimStart().startsWith(">"));
  if (hasHeader && !firstContent.startsWith(">")) return "A FASTA header must precede all sequence lines.";

  const records: string[] = [];
  let current = "";
  let sawHeader = false;
  for (const line of lines) {
    const trimmed = line.trim();
    if (trimmed.startsWith(">")) {
      if (sawHeader) {
        if (!current) return "Every FASTA record must contain a nucleotide sequence.";
        records.push(current);
        current = "";
      }
      if (!trimmed.slice(1).trim()) return "Each FASTA header needs an identifier.";
      sawHeader = true;
    } else if (!/^\s*$/.test(line)) {
      current += line.replace(/\s+/g, "");
    }
  }
  if (sawHeader && !current) return "Every FASTA record must contain a nucleotide sequence.";
  records.push(current);
  if (records.some((record) => !record)) return "Enter sequence bases after the FASTA header.";

  const invalid = [...new Set(records.join("").toUpperCase().match(/[^ACGTRYSWKMBDHVN]/g) ?? [])];
  if (invalid.length) return `Unsupported nucleotide character${invalid.length === 1 ? "" : "s"}: ${invalid.join(", ")}. Use A, C, G, T or IUPAC ambiguity codes.`;
  return null;
}

export function amrFingerprint(submission: AmrSubmission): string {
  return JSON.stringify({
    sequence: submission.sequence,
    contig: submission.contig.trim() || "contig_1",
    requestedResources: [...submission.requestedResources].sort(),
  });
}

export function currentAmrResult(
  result: AMRAnalysisResponse | undefined,
  submitted: AmrSubmission | undefined,
  current: AmrSubmission,
  pending: boolean,
  error: boolean,
): result is AMRAnalysisResponse {
  return Boolean(result && submitted && !pending && !error && amrFingerprint(submitted) === amrFingerprint(current));
}

/** Structural repositories also appear in /amr/status, but are not sequence-to-AMR
 * detection databases and must not be submitted as resistance-analysis resources. */
export function amrDetectionResources(capabilities: ResourceCapability[]): ResourceCapability[] {
  return capabilities.filter((resource) =>
    resource.role !== "STRUCTURAL_RESOURCE" && resource.supported_input_types.includes("nucleotide_fasta"));
}
