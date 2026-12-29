import type { HomologyV2Report } from "./homology-v2-types";
import { reportObject } from "./homology-v2";

/** String-level integrity checks only: no re-alignment, geometry or confidence
 * calculation. Returned sequences/metrics and complete JSON remain unchanged. */
export function homologySequenceDiscrepancies(report: HomologyV2Report): string[] {
  const target = report.target_sequence;
  if (typeof target !== "string" || !target) return [];
  const alignment = reportObject(report.alignment_evaluation);
  const candidate = reportObject(alignment?.['candidate']);
  const validation = reportObject(report.structural_validation);
  const sources = [
    { name: "Main alignment target", value: alignment?.['aligned_target_sequence'], start: alignment?.['target_start'], end: alignment?.['target_end'] },
    { name: "Candidate alignment target", value: candidate?.['aligned_target_sequence'], start: candidate?.['target_start'], end: candidate?.['target_end'] },
    { name: "Generated model sequence", value: validation?.['modelled_sequence'], start: 1, end: target.length },
  ];
  const warnings: string[] = [];
  for (const source of sources) {
    if (typeof source.value !== "string") continue;
    const sequence = source.value.replace(/-/g, "");
    const start = typeof source.start === "number" ? source.start : 1;
    const end = typeof source.end === "number" ? source.end : target.length;
    const expected = target.slice(start - 1, end);
    if (sequence.length !== expected.length) {
      warnings.push(`${source.name} has ${sequence.length} residues, while the reported target interval has ${expected.length}. Direct position correspondence cannot be confirmed.`);
      continue;
    }
    const differences: string[] = [];
    for (let index = 0; index < sequence.length; index++) {
      if (sequence[index] !== expected[index]) differences.push(`residue ${start + index}: target ${expected[index]}, returned ${sequence[index]}`);
    }
    if (differences.length) warnings.push(`${source.name} differs from top-level target_sequence (${differences.join("; ")}).`);
  }
  return warnings;
}