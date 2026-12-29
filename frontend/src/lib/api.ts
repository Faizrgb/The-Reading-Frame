/**
 * Thin typed client for the existing Reading Frame FastAPI backend.
 * Contracts mirror the backend OpenAPI document (The Reading Frame v2.0.0).
 * No scientific logic lives here — requests in, verified responses out.
 */

import type { HomologyV2BenchmarkRequest, HomologyV2BenchmarkResult, HomologyV2JobSubmitRequest, HomologyV2JobStatusResponse, HomologyV2Report } from "./homology-v2-types";
import { readAmrPdf, readAmrZip } from "./amr-download";
import type { DownloadFile } from "./tool1-export-files";
export type {
  HomologyV2AlignmentEvaluation, HomologyV2BenchmarkRequest, HomologyV2BenchmarkResult,
  HomologyV2JobStatusResponse, HomologyV2JobSubmitRequest, HomologyV2Report,
  IndependentModelQualityReport, MolProbityAndStereochemistryReport, QMEANAssessmentReport,
  ResidueQualityAndAccuracyPoint, StructuralAccuracyBenchmarkReport,
} from "./homology-v2-types";

const RAW_BASE = (import.meta.env['VITE_API_BASE_URL'] as string | undefined) ?? "http://localhost:8000";
export const API_BASE = RAW_BASE.replace(/\/+$/, "");
const V1 = `${API_BASE}/api/v1`;

export class ApiError extends Error {
  status: number;
  detail: unknown;
  constructor(message: string, status: number, detail?: unknown) {
    super(message);
    this.name = "ApiError";
    this.status = status;
    this.detail = detail;
  }
}

function describe(detail: unknown, status: number): string {
  if (typeof detail === "string" && detail.trim()) return detail;
  if (Array.isArray(detail)) {
    const parts = detail
      .map((d) => {
        if (d && typeof d === "object" && "msg" in d) {
          const loc = Array.isArray((d as Record<string, unknown>)['loc'])
            ? ((d as Record<string, unknown>)['loc'] as unknown[]).slice(-1).join("")
            : "";
          return loc ? `${loc}: ${(d as Record<string, unknown>)['msg']}` : String((d as Record<string, unknown>)['msg']);
        }
        return String(d);
      })
      .filter(Boolean);
    if (parts.length) return parts.join(" · ");
  }
  return `Request failed (${status})`;
}

async function request<T>(path: string, init?: RequestInit, responseType: "json" | "blob" | "amrZip" | "amrPdf" = "json"): Promise<T> {
  let response: Response;
  try {
    response = await fetch(`${V1}${path}`, {
      ...init,
      headers: { Accept: "application/json", ...(init?.body ? { "Content-Type": "application/json" } : {}), ...(init?.headers ?? {}) },
    });
  } catch {
    throw new ApiError(
      `Could not reach the analysis service at ${API_BASE}. Confirm the backend is running and reachable from this browser.`,
      0,
    );
  }

  if (response.ok && responseType === "amrZip") return await readAmrZip(response) as T;
  if (response.ok && responseType === "amrPdf") return await readAmrPdf(response) as T;
  if (response.ok && responseType === "blob") return await response.blob() as T;
  const text = await response.text();
  let payload: unknown = undefined;
  if (text) {
    try {
      payload = JSON.parse(text);
    } catch {
      payload = text;
    }
  }

  if (!response.ok) {
    const detail = payload && typeof payload === "object" && "detail" in payload ? (payload as Record<string, unknown>)['detail'] : payload;
    throw new ApiError(describe(detail, response.status), response.status, detail);
  }
  return payload as T;
}

const post = <T,>(path: string, body: unknown) => request<T>(path, { method: "POST", body: JSON.stringify(body) });
const get = <T,>(path: string) => request<T>(path, { method: "GET" });

/* ---------------------------------- types --------------------------------- */

export type NucleotideComposition = {
  a: number; t: number; g: number; c: number;
  a_pct: number; t_pct: number; g_pct: number; c_pct: number;
  gc_pct: number; at_pct: number; gc_count: number; at_count: number;
};

export type SequenceAnalyzeResponse = {
  analysis_id: string;
  sequence_id: string;
  is_valid: boolean;
  errors: string[];
  warnings: string[];
  normalization_notes: string[];
  invalid_characters: Record<string, number>;
  ambiguous_bases: Record<string, number>;
  fasta_header: string | null;
  fasta_id: string | null;
  input_type: string;
  length: number | null;
  composition: NucleotideComposition | null;
  ambiguous_count: number | null;
  ambiguous_breakdown: Record<string, number> | null;
  has_ambiguous: boolean | null;
  composition_warning: string | null;
  sequence_hash: string | null;
  clean_sequence: string | null;
};

/* Advanced sequence analysis. The OpenAPI contract types each section as a free-form
 * object, so every nested field below is optional and taken from observed backend output. */
export type SlidingWindow = {
  window_index?: number; start_1based?: number; end_1based?: number; window_length?: number;
  gc_percent?: number | null; at_percent?: number | null; gc_skew?: number | null; at_skew?: number | null;
  shannon_entropy?: number | null; ambiguous_count?: number | null;
};
export type SlidingWindowAnalysis = {
  window_size?: number; step_size?: number; total_windows?: number; windows?: SlidingWindow[];
  mean_gc_percent?: number | null; mean_at_percent?: number | null; mean_gc_skew?: number | null;
  mean_at_skew?: number | null; mean_entropy?: number | null; min_gc_percent?: number | null;
  max_gc_percent?: number | null; min_gc_skew?: number | null; max_gc_skew?: number | null;
};
export type KmerEntry = {
  kmer: string; observed_count?: number; frequency?: number; expected_count?: number | null; observed_expected_ratio?: number | null;
};
export type KmerProfile = {
  k?: number; total_valid_kmers?: number; unique_kmers_observed?: number; possible_kmers_count?: number;
  kmers?: KmerEntry[]; cpg_observed_expected_ratio?: number | null;
};
export type KmerAnalysis = { k_values?: number[]; exclude_ambiguous?: boolean; profiles?: Record<string, KmerProfile> };
export type EntropyProfile = {
  whole_sequence_entropy_bits?: number | null; max_possible_entropy_bits?: number | null; normalized_entropy?: number | null;
  alphabet_size?: number | null; unique_symbols_observed?: number | null; symbol_probabilities?: Record<string, number> | null;
  sliding_window_entropy_mean?: number | null;
};
export type LowComplexityAnalysis = {
  homopolymers?: { base?: string; start_1based?: number; end_1based?: number; length?: number; sequence?: string }[];
  short_tandem_repeats?: { unit?: string; unit_length?: number; repeat_count?: number; start_1based?: number; end_1based?: number; full_sequence?: string }[];
  repeated_kmers?: { kmer?: string; length?: number; occurrences_count?: number; positions_1based?: number[] }[];
  total_low_complexity_bases?: number | null; low_complexity_percent?: number | null;
};
export type ThermodynamicAnalysis = {
  sequence_length?: number; gc_percent?: number | null; salt_na_mm?: number | null; primer_concentration_nm?: number | null;
  wallace_rule_tm?: number | null; marmur_doty_tm?: number | null; santalucia_nn_tm?: number | null; schildkraut_tm?: number | null;
  delta_h_kcal_mol?: number | null; delta_s_cal_mol_k?: number | null; delta_g_kcal_mol_37c?: number | null;
  primary_recommended_tm?: number | null; recommendation_rationale?: string | null;
};
export type MolecularWeightAnalysis = {
  sequence_length?: number; ss_dna_daltons?: number | null; ss_dna_kda?: number | null; ds_dna_daltons?: number | null;
  ds_dna_kda?: number | null; ss_rna_daltons?: number | null; ss_rna_kda?: number | null;
  terminal_group_assumption?: string | null; formula_disclosures?: Record<string, string> | null;
};
export type MotifMatch = {
  motif?: string; strand?: string; start_1based?: number; end_1based?: number; matched_sequence?: string; flanking_5p?: string; flanking_3p?: string;
};
export type MotifScanResult = { motifs_queried?: string[]; total_matches?: number; matches?: MotifMatch[] };
export type ReverseComplementAnalysis = {
  original_sequence_hash?: string; reverse_complement_sequence?: string; reverse_complement_hash?: string;
  length?: number; gc_percent?: number | null; at_percent?: number | null;
};
export type RestrictionDigestionAnalysis = {
  enzymes_evaluated?: number;
  results?: {
    enzyme_name?: string; recognition_site?: string; cut_count?: number; cut_positions_1based?: number[]; fragment_sizes?: number[];
    fragments?: { fragment_index?: number; start_1based?: number; end_1based?: number; length?: number; sequence?: string }[];
  }[];
};

export type AdvancedSequenceAnalyzeResponse = {
  analysis_id: string; sequence_id: string; sequence_hash: string; is_valid: boolean;
  errors: string[]; warnings: string[]; normalization_notes: string[];
  clean_sequence: string | null; length: number | null;
  gc_percent: number | null; at_percent: number | null; gc_skew: number | null; at_skew: number | null;
  sliding_window_analysis: SlidingWindowAnalysis | null;
  kmer_analysis: KmerAnalysis | null;
  entropy_profile: EntropyProfile | null;
  low_complexity_analysis: LowComplexityAnalysis | null;
  thermodynamic_analysis: ThermodynamicAnalysis | null;
  molecular_weight_analysis: MolecularWeightAnalysis | null;
  motif_scan_result: MotifScanResult | null;
  reverse_complement_analysis: ReverseComplementAnalysis | null;
  restriction_digestion_analysis: RestrictionDigestionAnalysis | null;
  software_version: string; biopython_version: string | null; created_at: string;
};

export type AlignmentDifference = {
  event_type?: string; pos_a_1based?: number | null; pos_b_1based?: number | null;
  ref_base_a?: string | null; alt_base_b?: string | null; mutation_notation?: string | null;
  length?: number | null; context_5p?: string | null; context_3p?: string | null;
};
export type AlignmentPositionRow = {
  column_index_0based?: number; alignment_position_1based?: number;
  seq_a_pos_1based?: number | null; seq_b_pos_1based?: number | null;
  seq_a_pos_0based?: number | null; seq_b_pos_0based?: number | null;
  base_a?: string; base_b?: string; column_type?: string;
};

export type PairwiseAlignmentResponse = {
  alignment_id: string;
  alignment_type: string;
  algorithm: string;
  orientation: string;
  score: number;
  alignment_length: number;
  identity_percent: number;
  similarity_percent: number;
  gap_percent: number;
  matches: number;
  mismatches: number;
  gaps: number;
  gap_openings: number;
  gap_extensions: number;
  coverage_a_percent: number;
  coverage_b_percent: number;
  aligned_sequence_a: string;
  aligned_sequence_b: string;
  sequence_a_start: number;
  sequence_a_end: number;
  sequence_b_start: number;
  sequence_b_end: number;
  scoring_parameters: Record<string, unknown>;
  conserved_regions: Record<string, unknown>[];
  variable_regions: Record<string, unknown>[];
  sequence_a_id?: string;
  sequence_b_id?: string;
  sequence_a_hash?: string;
  sequence_b_hash?: string;
  position_map?: AlignmentPositionRow[] | null;
  differences_a_to_b?: AlignmentDifference[] | null;
  differences_b_to_a?: AlignmentDifference[] | null;
  reverse_complement_comparison?: Record<string, unknown> | null;
  software_version: string;
  created_at: string;
};

export type FrameResult = {
  frame: number;
  strand: string;
  frame_offset: number;
  protein_sequence: string;
  length_nt: number;
  length_aa: number;
  stop_codon_count: number;
};

export type ORFResult = {
  orf_id: string;
  frame: number;
  strand: string;
  nt_start: number;
  nt_end: number;
  nt_length: number;
  aa_length: number;
  start_codon: string | null;
  stop_codon: string | null;
  has_stop: boolean;
  protein_sequence: string;
};

export type TranslateRequest = {
  sequence_text?: string | null;
  sequence_id?: string | null;
  genetic_code_id?: number;
  min_orf_length_aa?: number;
};

/** AdvancedTranslateRequest from the uploaded backend OpenAPI v2.0.0.
 * Additional options are left to backend defaults by the current workspace. */
export type AdvancedTranslateRequest = TranslateRequest & {
  ranking_metric?: string;
  allow_alternative_starts?: boolean;
  is_circular?: boolean;
  compare_genetic_codes?: number[] | null;
  bin_size?: number;
};

/** OpenAPI declares a free-form object, not a baseline TranslateResponse.
 * Retain every field without guessing a nested scientific schema. */
export type AdvancedTranslateResponse = Record<string, unknown>;

export type TranslateResponse = {
  translation_id: string;
  sequence_id: string;
  genetic_code_id: number;
  genetic_code_name: string;
  sequence_length: number;
  min_orf_length_aa: number;
  reverse_complement: string;
  frames: FrameResult[];
  orfs: ORFResult[];
  orf_count: number;
};

export type GeneticCode = Record<string, unknown> & { id?: number; name?: string };

/* Advanced protein analysis. Field names and units below are taken from the
 * backend OpenAPI v2.0.0 (AdvancedProteinResponse and its nested schemas),
 * confirmed against a live response. */
export type AdvancedProteinRequest = {
  sequence: string;
  orf_candidate_id?: string | null;
  label?: string | null;
  hydrophobicity_window?: number;
  ph_min?: number;
  ph_max?: number;
  ph_step?: number;
  segment_threshold?: number;
  min_segment_length?: number;
  moment_window?: number;
};

export type ChargeAtPH = { ph: number; charge: number };
export type ChargeVsPH = { points: ChargeAtPH[]; isoelectric_point: number; note: string };
export type GroupedComposition = { groups: Record<string, Record<string, unknown>>; note: string };
export type SequenceComplexity = {
  shannon_entropy: number; normalized_entropy: number;
  residue_diversity: number; max_possible_diversity: number;
  dominant_residue: string; dominant_fraction: number; note: string;
};
export type MultiScaleProfile = {
  scale_name: string; scale_property?: string | null; direction?: string | null;
  unit?: string | null; citation?: string | null; points: HydrophobicityPoint[];
};
export type HydrophobicityStats = {
  scale_name: string; scale_property?: string | null; direction?: string | null;
  unit?: string | null; citation?: string | null;
  mean: number; minimum: number; maximum: number; std_dev: number; hydrophobic_fraction: number;
  high_hydrophobicity_segments: Record<string, unknown>[]; note: string;
};
export type HydrophobicMoment = {
  window_size: number; angular_periodicity_deg: number; structural_context: string;
  mean_moment: number; max_moment: number; max_moment_position: number;
  profile: HydrophobicityPoint[]; note: string;
};

export type AdvancedProteinResponse = ProteinAnalyzeResponse & {
  charge_vs_ph?: ChargeVsPH | null;
  grouped_composition?: GroupedComposition | null;
  sequence_complexity?: SequenceComplexity | null;
  multi_scale_profiles?: MultiScaleProfile[] | null;
  hydrophobicity_stats?: HydrophobicityStats[] | null;
  hydrophobic_moments?: HydrophobicMoment[] | null;
};

export type SecondaryStructure = { helix: number; sheet: number; coil: number; note: string };
export type HydrophobicityPoint = { position: number; value: number };

export type ProteinAnalyzeResponse = {
  analysis_id: string;
  protein_id: string;
  is_valid: boolean;
  warnings: string[];
  errors: string[];
  length: number | null;
  molecular_weight: number | null;
  molecular_weight_note: string | null;
  theoretical_pi: number | null;
  pi_note: string | null;
  instability_index: number | null;
  instability_index_note: string | null;
  instability_class: string | null;
  gravy: number | null;
  gravy_note: string | null;
  aliphatic_index: number | null;
  aliphatic_index_note: string | null;
  aromaticity: number | null;
  extinction_coefficient_reduced: number | null;
  extinction_coefficient_oxidized: number | null;
  extinction_coefficient_note: string | null;
  charge_at_ph7: number | null;
  charge_note: string | null;
  amino_acid_counts: Record<string, number> | null;
  amino_acid_percentages: Record<string, number> | null;
  secondary_structure: SecondaryStructure | null;
  hydrophobicity_profile: HydrophobicityPoint[] | null;
  source_orf_id: string | null;
  label: string | null;
};

export type StructureQualityMetrics = {
  resolution_angstrom?: number | null;
  experimental_method?: string | null;
  mean_plddt?: number | null;
  qmean_score?: number | null;
  gmean_score?: number | null;
  z_score?: number | null;
  clash_score?: number | null;
  quality_rating?: string | null;
  [key: string]: unknown;
};

/** One matching copy of the query entity; the backend reports asym identifiers, not chain IDs. */
export type MatchedChain = {
  label_asym_id?: string | null;
  auth_asym_id?: string | null;
  entity_id?: string | null;
  unobserved_residue_count?: number | null;
  [key: string]: unknown;
};

export type StructureHit = {
  structure_id: string;
  evidence_tier: string;
  resource: string;
  is_experimental: boolean;
  title?: string | null;
  chain_id?: string | null;
  label_chain_id?: string | null;
  auth_chain_id?: string | null;
  entity_id?: string | null;
  entity_description?: string | null;
  matched_chains?: MatchedChain[] | null;
  organism?: string | null;
  sequence_identity_percent?: number | null;
  sequence_coverage_percent?: number | null;
  query_length?: number | null;
  entity_sequence_length?: number | null;
  alignment_length?: number | null;
  entity_coverage_percent?: number | null;
  resolved_coverage_percent?: number | null;
  coverage_definition?: string | null;
  target_range?: string | null;
  template_range?: string | null;
  quality_metrics?: StructureQualityMetrics;
  structure_file_url?: string | null;
  cif_file_url?: string | null;
  pae_image_url?: string | null;
  pae_doc_url?: string | null;
  disclaimer: string;
};

export type StructureSearchResult = {
  query_length: number;
  status: string;
  primary_evidence_tier: string;
  best_match?: StructureHit | null;
  tier_1_experimental: StructureHit[];
  tier_2_predicted: StructureHit[];
  tier_3_homology: StructureHit[];
  errors: string[];
  warnings: string[];
  disclaimers: string[];
};

export type ResourceCapability = {
  resource_id: string;
  display_name: string;
  role: string;
  supported_input_types: string[];
  state: string;
  version_engine?: string;
  version_database?: string;
  capabilities?: string[];
  description?: string;
  is_live_verified?: boolean;
};

export type AMRStatusResponse = {
  capabilities: ResourceCapability[];
  environment: Record<string, unknown>;
  timestamp?: string;
};

export type AMRResistance = {
  mechanism?: string;
  antimicrobial_class?: string[];
  antimicrobial_compound?: string[];
  ontology_ids?: string[];
};

export type AMRDetection = {
  determinant_type?: string;
  gene?: string;
  family?: string;
  allele?: string;
  reference_id?: string;
  protein?: string;
  query_length?: number | null;
  reference_length?: number | null;
  identity?: number | null;
  coverage?: number | null;
  query_coverage?: number | null;
  reference_coverage?: number | null;
  alignment_length?: number | null;
  mismatches?: number | null;
  gaps?: number | null;
  score?: number | null;
  e_value?: number | null;
  orientation?: string;
  partial_full_state?: string;
  coordinates?: string | null;
  [key: string]: unknown;
};

export type AMRMutation = {
  target?: string;
  genomic_position?: number | null;
  nucleotide_ref?: string | null;
  nucleotide_alt?: string | null;
  codon_ref?: string | null;
  codon_alt?: string | null;
  protein_position?: number | null;
  amino_acid_ref?: string | null;
  amino_acid_alt?: string | null;
  mutation_notation?: string | null;
  mutation_type?: string;
  amr_association?: string;
  screening_state?: string;
  disclaimer?: string;
  [key: string]: unknown;
};

export type AMRGenomicContext = {
  contig?: string | null;
  start?: number | null;
  end?: number | null;
  strand?: string | null;
  feature_id?: string | null;
  neighboring_features?: string[];
  distances?: Record<string, number>;
  orientation?: string;
  nearby_amr_determinants?: string[];
  supported_plasmid_context?: boolean;
  supported_mobile_element_context?: boolean;
  integrity_notice?: string;
};

export type AMRStructural = {
  structure_id?: string | null;
  source?: string;
  state?: string;
  chain?: string | null;
  mapping?: string | null;
  coverage?: number | null;
  identity?: number | null;
  resolution?: number | null;
  experimental_method?: string | null;
  template?: string | null;
  quality_metrics?: Record<string, unknown>;
  mutation_mapping?: Record<string, unknown>;
};

export type AMRProvenance = Record<string, unknown> & {
  source_resource?: string;
  resource?: string;
  engine?: string;
  engine_version?: string;
  database?: string;
  database_version?: string;
  release_date?: string;
  execution_mode?: string;
  command_or_endpoint?: string | null;
  parameters?: Record<string, unknown>;
  timestamp?: string;
};

export type NormalizedSourceEvidence = {
  evidence_id: string;
  raw_observation_id: string;
  input?: {
    sample_id?: string | null;
    sequence_id: string;
    sequence_hash: string;
    contig?: string | null;
    input_type: string;
  };
  detection: AMRDetection;
  resistance: AMRResistance;
  mutation?: AMRMutation | null;
  context?: AMRGenomicContext | null;
  structure?: AMRStructural | null;
  provenance: AMRProvenance;
  status: string;
};

/** Verified against the current FastAPI OpenAPI and persisted response. */
export type AMRDatabaseComparisonRecord = {
  resource: string;
  execution_status: "COMPLETED_WITH_HITS" | "COMPLETED_NO_HITS" | "FAILED" | "UNAVAILABLE" | "NOT_SELECTED" | "NOT_APPLICABLE";
  software_version?: string;
  database_version?: string;
  raw_observation_count?: number;
  positive_hit_count?: number;
  deduplicated_locus_count?: number;
  unique_determinant_count?: number;
  reported_gene_families?: string[];
  identity_percent?: number | null;
  query_coverage_percent?: number | null;
  reference_coverage_percent?: number | null;
  supporting_finding_ids?: string[];
  status_reason?: string;
  best_relevant_alignment?: Record<string, unknown> | null;
  [key: string]: unknown;
};

export type AMRLocusSummary = {
  raw_reference_match_count?: number;
  unique_reference_entry_count?: number;
  gene_family?: string | null;
  resolved_allele?: string | null;
  best_identity?: number | null;
  best_query_coverage?: number | null;
  best_reference_coverage?: number | null;
  resource_evidence_counts?: Record<string, number>;
  database_annotations?: Record<string, Record<string, unknown>>;
  exact_gene_agreement?: boolean | null;
  [key: string]: unknown;
};

export type ReconciledFinding = {
  finding_id: string;
  primary_determinant: string;
  concordance: string;
  evidence_support?: string | null;
  supporting_resources?: string[];
  supporting_resource_count?: number;
  locus_summary?: AMRLocusSummary | null;
  normalized_evidence_ids?: string[];
  relationships?: Record<string, string>;
  reconciled_resistance: AMRResistance;
  reconciled_mutations?: AMRMutation[];
  structural?: AMRStructural | null;
  genomic_locus?: AMRGenomicContext | null;
};

export type AnalysisManifest = {
  analysis_id: string;
  input_id?: string;
  input_hash?: string;
  input_sequence_length?: number | null;
  input_contigs?: string[];
  fasta_retained?: boolean;
  authoritative_summary?: {
    total_raw_observations?: number;
    total_positive_raw_hits?: number;
    total_normalized_positive_evidence?: number;
    total_non_detection_resource_outcomes?: number;
    total_deduplicated_loci?: number;
    total_unique_candidate_determinants?: number;
    total_reconciled_findings?: number;
    supporting_databases_per_finding?: Record<string, number>;
  } | null;
  database_comparison?: AMRDatabaseComparisonRecord[];
  selected_resources?: string[];
  applicable_resources?: string[];
  completed_resources?: string[];
  unavailable_resources?: string[];
  failed_resources?: string[];
  active_resources?: string[];
  resource_versions?: Record<string, string>;
  engine_versions?: Record<string, string>;
  parameters?: Record<string, unknown>;
  final_status?: string;
  raw_observation_count?: number;
  normalized_evidence_count?: number;
  reconciled_finding_count?: number;
  timestamp_start?: string;
  timestamp_end?: string | null;
};

export type AMRSimpleInterpretation = {
  headline_summary?: string;
  drug_classes_associated?: string[];
  total_determinants?: number;
  mdr_potential_note?: string | null;
  key_findings?: { determinant?: string; drug_classes?: string[]; mechanism?: string; concordance?: string }[];
  narrative?: string;
};

export type AMRAdvancedInterpretation = {
  determinants_breakdown?: {
    finding_id?: string;
    determinant?: string;
    gene_family?: string | null;
    concordance?: string;
    contributing_resources?: string[];
    evidence_count?: number;
    relationships?: Record<string, string>;
    metrics?: { mean_identity?: number | null; max_identity?: number | null; min_evalue?: number | null; [key: string]: unknown };
    coordinates?: string;
  }[];
  mutations_breakdown?: Record<string, unknown>[];
  genomic_context_summary?: Record<string, unknown>[];
  structural_summary?: Record<string, unknown>[];
  discrepancy_analysis?: Record<string, unknown>[];
  provenance_summary?: Record<string, unknown>;
  [key: string]: unknown;
};

export type AMRInterpretation = {
  simple_mode?: AMRSimpleInterpretation;
  advanced_mode?: AMRAdvancedInterpretation;
  disclaimers?: string[];
  timestamp?: string;
  [key: string]: unknown;
};

export type AMRRawObservation = {
  observation_id: string;
  resource: string;
  status: string;
  provenance: AMRProvenance;
  raw_data: Record<string, unknown>;
  raw_payload?: string | null;
};

export type AMRAnalysisResponse = {
  analysis_id: string;
  manifest: AnalysisManifest;
  database_comparison?: AMRDatabaseComparisonRecord[];
  raw_observations: AMRRawObservation[];
  normalized_evidence: NormalizedSourceEvidence[];
  reconciled_findings: ReconciledFinding[];
  interpretation?: AMRInterpretation | null;
  disclaimers: string[];
};

export type SystemHealth = Record<string, unknown>;

/* NCBI accession retrieval. The platform fetches the record and returns the
 * retrieved sequence plus record metadata. Fields are optional so the UI
 * degrades gracefully if the backend omits any of them. */
export type NCBIRetrievalResponse = {
  accession: string;
  fasta_header?: string | null;
  description?: string | null;
  sequence_length?: number | null;
  gc_percent?: number | null;
  at_percent?: number | null;
  source_database?: string | null;
  clean_sequence?: string | null;
  provenance?: Record<string, unknown> | null;
  validation_messages?: string[];
  warnings?: string[];
  errors?: string[];
};

/* --------------------------------- endpoints ------------------------------- */

export const api = {
  health: () => get<SystemHealth>("/system/health"),

  analyzeSequence: (body: { sequence_text: string; input_type?: string | null }) =>
    post<SequenceAnalyzeResponse>("/sequences/analyze", body),

  /** Retrieve a nucleotide record from NCBI by accession. The accession is
   *  encoded as a single path parameter; retrieval is separate from analysis. */
  fetchNcbiAccession: (accession: string) =>
    get<NCBIRetrievalResponse>(`/sequences/ncbi/${encodeURIComponent(accession)}`),

  analyzeSequenceAdvanced: (body: {
    sequence_text: string;
    input_type?: string | null;
    window_size?: number | null;
    step_size?: number | null;
    k_values?: number[] | null;
    salt_na_mm?: number | null;
    primer_conc_nm?: number | null;
    motifs?: string[] | null;
    search_motif_reverse_strand?: boolean | null;
    restriction_enzymes?: string[] | null;
  }) => post<AdvancedSequenceAnalyzeResponse>("/sequences/analyze/advanced", body),

  alignSequences: (body: {
    sequence_a_text: string;
    sequence_b_text: string;
    alignment_type?: string;
    match_score?: number;
    mismatch_penalty?: number;
    gap_open_penalty?: number;
    gap_extend_penalty?: number;
    align_reverse_complement_b?: boolean;
  }) => post<PairwiseAlignmentResponse>("/sequences/align", body),

  geneticCodes: () => get<GeneticCode[]>("/translate/genetic-codes"),

  translate: (body: TranslateRequest) =>
    post<TranslateResponse>("/translate", body),

  translateAdvanced: (body: AdvancedTranslateRequest) =>
    post<AdvancedTranslateResponse>("/translate/advanced", body),

  analyzeProtein: (body: { sequence: string; label?: string | null; hydrophobicity_window?: number; orf_candidate_id?: string | null }) =>
    post<ProteinAnalyzeResponse>("/proteins/analyze", body),

  analyzeProteinAdvanced: (body: AdvancedProteinRequest) =>
    post<AdvancedProteinResponse>("/proteins/analyze/advanced", body),

  searchStructures: (body: { sequence: string; uniprot_accession?: string | null }) =>
    post<StructureSearchResult>("/structures/search", body),

  createHomologyJob: (body: HomologyV2JobSubmitRequest) =>
    post<HomologyV2JobStatusResponse>("/structures/homology/v2/jobs", body),
  getHomologyJob: (jobId: string, signal?: AbortSignal) =>
    request<HomologyV2JobStatusResponse>(`/structures/homology/v2/jobs/${encodeURIComponent(jobId)}`, { method: "GET", ...(signal ? { signal } : {}) }),
  getHomologyStructure: (jobId: string, signal?: AbortSignal) =>
    request<Blob>(`/structures/homology/v2/jobs/${encodeURIComponent(jobId)}/structure`, { method: "GET", headers: { Accept: "chemical/x-pdb" }, ...(signal ? { signal } : {}) }, "blob"),
  getHomologyReport: (jobId: string, signal?: AbortSignal) =>
    request<HomologyV2Report>(`/structures/homology/v2/jobs/${encodeURIComponent(jobId)}/report`, { method: "GET", ...(signal ? { signal } : {}) }),

  /** Completed modelling jobs the backend still holds, for benchmark selection. */
  listHomologyJobs: (signal?: AbortSignal) =>
    request<HomologyV2JobStatusResponse[]>("/structures/homology/v2/jobs", { method: "GET", ...(signal ? { signal } : {}) }),

  /** Independent quality + structural accuracy benchmark on a completed job.
   * The backend answers with the modelling report extended by accuracy_benchmark
   * and independent_quality. */
  benchmarkHomologyJob: (jobId: string, body: HomologyV2BenchmarkRequest, signal?: AbortSignal) =>
    request<HomologyV2BenchmarkResult>(`/structures/homology/v2/jobs/${encodeURIComponent(jobId)}/benchmark`, {
      method: "POST",
      body: JSON.stringify(body),
      ...(signal ? { signal } : {}),
    }),

  amrStatus: () => get<AMRStatusResponse>("/amr/status"),
  getAmrAnalysis: (analysisId: string) => get<AMRAnalysisResponse>(`/amr/analysis/${encodeURIComponent(analysisId)}`),

  runAmr: (body: { sequence: string; input_type?: string; contig?: string; requested_resources?: string[] | null }) =>
    post<AMRAnalysisResponse>("/amr/analyze", body),

  /** Backend-provided export of a stored AMR analysis. The platform decides the payload. */
  amrExportUrl: (analysisId: string) => `${V1}/amr/analysis/${encodeURIComponent(analysisId)}/export`,

  downloadAmrComplete: (analysisId: string, signal?: AbortSignal) =>
    request<DownloadFile>(`/amr/analysis/${encodeURIComponent(analysisId)}/export/zip`, {
      method: "GET", headers: { Accept: "application/zip" }, ...(signal ? { signal } : {}),
    }, "amrZip"),

  /** Stored backend PDF for the same displayed analysis; never generated in the browser. */
  downloadAmrPdf: (analysisId: string, signal?: AbortSignal) =>
    request<DownloadFile>(`/amr/analysis/${encodeURIComponent(analysisId)}/export?format=pdf`, {
      method: "GET", headers: { Accept: "application/pdf" }, ...(signal ? { signal } : {}),
    }, "amrPdf"),
};

/** Values the backend uses for "no value supplied by the source resource". */
export const NOT_PROVIDED = "NOT_PROVIDED";
export const shown = (value: string | null | undefined) =>
  !value || value === NOT_PROVIDED || value === "UNAVAILABLE" ? null : value;
