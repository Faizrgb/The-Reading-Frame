import { api, type TranslateRequest, type TranslateResponse, type AdvancedTranslateResponse } from "./api";

export type TranslationSubmission = { body: TranslateRequest; research: boolean };
export type TranslationResult =
  | { kind: "baseline"; payload: TranslateResponse }
  | { kind: "advanced"; payload: AdvancedTranslateResponse };

export function translationFingerprint(submission: TranslationSubmission): string {
  return JSON.stringify([submission.research, submission.body.sequence_text, submission.body.sequence_id,
    submission.body.genetic_code_id, submission.body.min_orf_length_aa]);
}

export function isCurrentTranslation(current: TranslationSubmission, submitted: TranslationSubmission | undefined): boolean {
  return submitted !== undefined && translationFingerprint(current) === translationFingerprint(submitted);
}

export async function requestTranslation(submission: TranslationSubmission,
  client: Pick<typeof api, "translate" | "translateAdvanced"> = api): Promise<TranslationResult> {
  if (submission.research) return { kind: "advanced", payload: await client.translateAdvanced(submission.body) };
  return { kind: "baseline", payload: await client.translate(submission.body) };
}