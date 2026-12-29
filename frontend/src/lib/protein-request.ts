import {
  api, type AdvancedProteinRequest, type AdvancedProteinResponse, type ProteinAnalyzeResponse,
} from "./api";

/**
 * Immutable record of one submitted protein analysis. Results are gated by
 * this fingerprint so changed inputs or a Research Mode switch never surface
 * a stale response.
 */
export type ProteinSubmission = { body: AdvancedProteinRequest; research: boolean };
export type ProteinResult =
  | { kind: "baseline"; payload: ProteinAnalyzeResponse }
  | { kind: "advanced"; payload: AdvancedProteinResponse };

export function proteinFingerprint(submission: ProteinSubmission): string {
  return JSON.stringify([
    submission.research,
    submission.body.sequence,
    submission.body.label ?? null,
    submission.body.hydrophobicity_window ?? null,
    submission.body.orf_candidate_id ?? null,
  ]);
}

export function isCurrentProtein(current: ProteinSubmission, submitted: ProteinSubmission | undefined): boolean {
  return submitted !== undefined && proteinFingerprint(current) === proteinFingerprint(submitted);
}

/** Research Mode OFF → baseline /proteins/analyze; ON → /proteins/analyze/advanced. */
export async function requestProtein(
  submission: ProteinSubmission,
  client: Pick<typeof api, "analyzeProtein" | "analyzeProteinAdvanced"> = api,
): Promise<ProteinResult> {
  if (submission.research) return { kind: "advanced", payload: await client.analyzeProteinAdvanced(submission.body) };
  return {
    kind: "baseline",
    payload: await client.analyzeProtein({
      sequence: submission.body.sequence,
      label: submission.body.label ?? null,
      ...(submission.body.hydrophobicity_window !== undefined ? { hydrophobicity_window: submission.body.hydrophobicity_window } : {}),
      orf_candidate_id: submission.body.orf_candidate_id ?? null,
    }),
  };
}
