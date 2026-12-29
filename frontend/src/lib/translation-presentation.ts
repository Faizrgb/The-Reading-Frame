/** Presentation guards only: no translation, unit conversion or scientific calculations. */
export function isResultObject(value: unknown): value is Record<string, unknown> {
  return value !== null && typeof value === "object" && !Array.isArray(value);
}

export function resultRows(value: unknown): Record<string, unknown>[] {
  if (!Array.isArray(value)) return [];
  return value.map((entry) => isResultObject(entry) ? entry : { value: entry });
}

export function resultColumns(rows: Record<string, unknown>[]): string[] {
  return [...new Set(rows.flatMap((row) => Object.keys(row)))];
}

export function searchCodons(rows: Record<string, unknown>[], query: string): Record<string, unknown>[] {
  const needle = query.trim().toLowerCase();
  return needle ? rows.filter((row) => [row['codon'], row['amino_acid']].some((v) =>
    typeof v === "string" && v.toLowerCase().includes(needle))) : rows;
}

export function hasComparison(value: unknown): boolean {
  if (Array.isArray(value)) return value.length > 0;
  if (isResultObject(value)) return Object.values(value).some(hasComparison);
  return value !== null && value !== undefined && value !== "";
}

const LABELS: Record<string, string> = {
  orf_count: "ORF count", complete_orf_count: "Complete ORF count", longest_orf_aa: "Longest ORF (aa)",
  mean_orf_aa_length: "Mean ORF length (aa)", sequence_length: "Sequence length (nt)",
  orf_id: "ORF ID", nt_start: "Start (nt, returned)", nt_end: "End (nt, returned)",
  nt_length: "Length (nt)", aa_length: "Length (aa)", molecular_weight_da: "Molecular weight (Da)",
  isoelectric_point_pi: "Isoelectric point (pI)", gc_percent: "GC (%)", gc_content_percent: "GC content (%)",
  gc1_percent: "GC1 (%)", gc2_percent: "GC2 (%)", gc3_percent: "GC3 (%)", gc3s_percent: "GC3s (%)",
  relationship_type: "Relationship type", overlap_nt_start: "Overlap start (nt, returned)",
  overlap_nt_end: "Overlap end (nt, returned)", overlap_nt_length: "Overlap length (nt)",
  overlap_bp: "Overlap (bp)", rscu: "RSCU", per_thousand: "Per 1,000", cai_status: "CAI status",
  cai_notes: "CAI notes", cai_value: "CAI value", aa_pos_1based: "AA position (1-based)",
  aa_pos_0based: "AA position (0-based)", nt_start_1based: "NT start (1-based)",
  nt_end_1based: "NT end (1-based)", orig_nt_start_0based: "Original NT start (0-based)",
  orig_nt_end_0based: "Original NT end (0-based)", strand_nt_start_0based: "Strand NT start (0-based)",
  strand_nt_end_0based: "Strand NT end (0-based)", bin_start_1based: "Bin start (1-based)",
  bin_end_1based: "Bin end (1-based)",
};

export function resultLabel(key: string): string {
  return LABELS[key] ?? key.replaceAll('_', ' ').replace(/^./, (letter) => letter.toUpperCase());
}