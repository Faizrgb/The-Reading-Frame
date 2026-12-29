import type { StructureQualityMetrics } from "./api";

/** Canonical V2 request/status contract supplied by the backend owner. */
export interface HomologyV2JobSubmitRequest {
  target_sequence: string;
  template_pdb_id?: string | null;
  template_chain_id?: string | null;
  template_id?: string | null;
  template_pdb_text?: string | null;
  label?: string | null;
  protein_id?: string | null;
}

export interface HomologyV2JobStatusResponse {
  job_id: string;
  lifecycle_status: string;
  progress_percent: number;
  status_message: string;
  target_length: number;
  selected_template: string;
  selected_template_id: string | null;
  template_pdb_id: string;
  template_chain_id: string;
  label_chain_id: string | null;
  template_resolution_angstrom: number | null;
  template_experimental_method: string | null;
  sequence_identity_percent: number | null;
  sequence_coverage_percent: number | null;
  engine_name: string;
  engine_available: boolean;
  promod3_version: string;
  openstructure_version: string;
  model_available: boolean;
  generated_structure_id: string | null;
  model_structure_id: string | null;
  model_pdb_text: string | null;
  quality_metrics: StructureQualityMetrics | null;
  structure_reference: string | null;
  warnings: string[];
  error_message: string | null;
  disclaimer: string;
  created_at: string;
  completed_at: string | null;
  execution_duration_seconds: number | null;
}

/** Observed fields from the owner's real completed report; optionality is kept
 * conservative until the current Pydantic/OpenAPI schema can be retrieved. */
export interface HomologyV2AlignmentEvaluation {
  [field: string]: unknown;
  template_id?: string | null;
  pdb_id?: string | null;
  chain_id?: string | null;
  label_chain_id?: string | null;
  title?: string | null;
  organism?: string | null;
  experimental_method?: string | null;
  resolution_angstrom?: number | null;
  target_length?: number;
  template_coordinate_length?: number;
  alignment_length?: number;
  aligned_residue_pairs?: number;
  identical_residues?: number;
  similar_residues?: number;
  aligned_identity_percent?: number | null;
  target_start?: number;
  target_end?: number;
  template_start?: number;
  template_end?: number;
  composite_template_score?: number | null;
  candidate?: HomologyV2TemplateCandidate | null;
  warnings?: string[];
  substitution_matrix?: string | null;
  aligned_target_sequence?: string | null;
  aligned_template_sequence?: string | null;
  alignment_match_line?: string | null;
  sequence_identity_percent?: number | null;
  sequence_similarity_percent?: number | null;
  target_coverage_percent?: number | null;
  template_coverage_percent?: number | null;
  alignment_score?: number | null;
  gap_count?: number | null;
  gap_segments_count?: number | null;
  target_insertion_residues?: number | null;
  target_deletion_residues?: number | null;
  gap_distribution?: unknown;
  coordinate_correspondence_verified?: boolean | null;
  is_suitable?: boolean | null;
  suitability_reason?: string | null;
}
export interface HomologyV2TemplateCandidate {
  template_id?: string;
  pdb_id?: string;
  chain_id?: string;
  title?: string | null;
  organism?: string | null;
  experimental_method?: string | null;
  resolution_angstrom?: number | null;
  sequence_identity_percent?: number | null;
  sequence_similarity_percent?: number | null;
  sequence_coverage_percent?: number | null;
  alignment_score?: number | null;
  aligned_target_sequence?: string | null;
  aligned_template_sequence?: string | null;
  alignment_match_line?: string | null;
  target_start?: number;
  target_end?: number;
  template_start?: number;
  template_end?: number;
  composite_template_score?: number | null;
  [field: string]: unknown;
}
export interface HomologyV2TemplatePreparation {
  pdb_id?: string;
  requested_chain_id?: string;
  resolved_auth_chain_id?: string | null;
  resolved_label_chain_id?: string | null;
  entity_id?: string | null;
  entity_description?: string | null;
  title?: string | null;
  organism?: string | null;
  experimental_method?: string | null;
  resolution_angstrom?: number | null;
  available_chains?: string[];
  coordinate_sequence?: string;
  coordinate_residue_count?: number;
  first_residue_number?: number | null;
  last_residue_number?: number | null;
  missing_residue_numbers?: number[];
  unobserved_internal_gaps?: unknown[];
  unobserved_residue_count?: number;
  incomplete_backbone_residues_skipped?: unknown[];
  non_standard_residues?: unknown[];
  warnings?: string[];
  [field: string]: unknown;
}
export interface HomologyV2StructuralQualityAssessment {
  is_valid?: boolean;
  pdb_parse_success?: boolean;
  syntax_validation_passed?: boolean;
  chains_present?: string[];
  expected_chain_present?: boolean;
  residue_count?: number;
  expected_residue_count?: number;
  target_length?: number;
  modelled_coverage_of_target_percent?: number | null;
  sequence_correspondence_valid?: boolean;
  modelled_sequence?: string;
  atom_count?: number;
  backbone_complete_residues?: number;
  missing_backbone_atoms?: unknown[];
  all_coordinates_finite?: boolean;
  peptide_bonds_evaluated?: number;
  peptide_cn_distance_mean_angstrom?: number | null;
  peptide_cn_distance_min_angstrom?: number | null;
  peptide_cn_distance_max_angstrom?: number | null;
  peptide_bond_breaks_count?: number;
  ca_ca_distances_evaluated?: number;
  ca_ca_distance_mean_angstrom?: number | null;
  ca_ca_distance_min_angstrom?: number | null;
  ca_ca_distance_max_angstrom?: number | null;
  ca_ca_discontinuities_count?: number;
  unexpected_missing_residues?: unknown[];
  duplicate_residue_identities?: unknown[];
  steric_clash_pairs_count?: number;
  clash_score_per_1000_atoms?: number | null;
  mean_plddt?: number | null;
  geometric_defects?: unknown[];
  warnings?: string[];
  errors?: string[];
  quality_summary?: string;
  [field: string]: unknown;
}
export interface HomologyV2QualityMetrics extends StructureQualityMetrics {
  plddt_per_residue?: number[] | null;
  sequence_identity?: number | null;
  sequence_coverage?: number | null;
  unresolved_residues_count?: number | null;
  low_confidence_residues_count?: number | null;
}
export interface HomologyV2Report {
  job_id?: string;
  generated_structure_id?: string | null;
  lifecycle_status?: string;
  status_message?: string;
  engine_name?: string;
  promod3_version?: string;
  openstructure_version?: string;
  target_sequence?: string;
  target_length?: number;
  label?: string | null;
  protein_id?: string | null;
  template_pdb_id?: string;
  template_chain_id?: string;
  label_chain_id?: string | null;
  template_resolution_angstrom?: number | null;
  template_experimental_method?: string | null;
  sequence_identity_percent?: number | null;
  sequence_coverage_percent?: number | null;
  template_preparation?: HomologyV2TemplatePreparation | null;
  alignment_evaluation?: HomologyV2AlignmentEvaluation | null;
  quality_metrics?: HomologyV2QualityMetrics | null;
  structural_validation?: HomologyV2StructuralQualityAssessment | null;
  accuracy_benchmark?: StructuralAccuracyBenchmarkReport | null;
  independent_quality?: IndependentModelQualityReport | null;
  storage_reference?: string | null;
  model_available?: boolean;
  warnings?: string[];
  errors?: string[];
  error_message?: string | null;
  disclaimer?: string;
  created_at?: string;
  completed_at?: string | null;
  execution_duration_seconds?: number | null;
  [field: string]: unknown;
}

/* --------------------------- structural benchmark --------------------------- */
/* Field names and descriptions mirror the backend OpenAPI document
 * (HomologyV2BenchmarkRequest, StructuralAccuracyBenchmarkReport,
 * IndependentModelQualityReport, ResidueQualityAndAccuracyPoint). */

export interface HomologyV2BenchmarkRequest {
  reference_pdb_id?: string | null;
  reference_chain_id?: string | null;
  reference_structure_text?: string | null;
  reference_format_hint?: string | null;
  allow_template_as_reference?: boolean;
  run_qmean?: boolean;
  qmean_user_consent?: boolean;
  qmean_email?: string | null;
  qmean_project_name?: string | null;
  qmean_method?: string;
  qmean_result_url?: string | null;
  qmean_poll_timeout_seconds?: number;
}

export interface ResidueQualityAndAccuracyPoint {
  residue_number: number;
  insertion_code?: string;
  chain_id?: string;
  amino_acid: string;
  qmeandisco_local_score?: number | null;
  actual_local_lddt?: number | null;
  actual_backbone_local_lddt?: number | null;
  reference_residue_id?: string | null;
  reference_amino_acid?: string | null;
  phi_degrees?: number | null;
  psi_degrees?: number | null;
  omega_degrees?: number | null;
  ramachandran_region?: string | null;
  has_stereochemical_violation?: boolean;
  violation_details?: unknown[];
  [field: string]: unknown;
}

export interface StructuralAccuracyBenchmarkReport {
  status: string;
  status_message: string;
  openstructure_version?: string | null;
  reference_pdb_id?: string | null;
  reference_requested_chain_id?: string | null;
  reference_resolved_auth_chain_id?: string | null;
  reference_resolved_label_chain_id?: string | null;
  reference_title?: string | null;
  reference_experimental_method?: string | null;
  reference_resolution_angstrom?: number | null;
  reference_format?: string;
  reference_ligands_present?: string[];
  reference_ligand_context_note?: string | null;
  reference_total_residues?: number;
  reference_first_residue_number?: number | null;
  reference_last_residue_number?: number | null;
  reference_unobserved_residue_count?: number;
  reference_unobserved_gaps?: unknown[];
  model_total_residues?: number;
  mapped_residue_pairs_count?: number;
  comparison_coverage_of_model_percent?: number | null;
  comparison_coverage_of_reference_percent?: number | null;
  chain_mapping?: Record<string, unknown>;
  inconsistent_residues?: unknown[];
  aligned_reference_sequence?: string | null;
  aligned_model_sequence?: string | null;
  tm_score?: number | null;
  lddt_global?: number | null;
  bb_lddt_global?: number | null;
  gdt_ts?: number | null;
  gdt_ha?: number | null;
  ca_rmsd_angstrom?: number | null;
  model_clashes_count?: number | null;
  model_bad_bonds_count?: number | null;
  model_bad_angles_count?: number | null;
  reference_clashes_count?: number | null;
  reference_bad_bonds_count?: number | null;
  reference_bad_angles_count?: number | null;
  local_lddt_by_model_residue?: Record<string, number>;
  bb_local_lddt_by_model_residue?: Record<string, number>;
  per_residue_comparison?: ResidueQualityAndAccuracyPoint[];
  warnings?: string[];
  scientific_disclaimers?: string[];
  [field: string]: unknown;
}

export interface QMEANAssessmentReport {
  status: string;
  status_message: string;
  user_consent_granted?: boolean;
  project_name?: string | null;
  method?: string | null;
  qmean_version?: string | null;
  smtl_version?: string | null;
  results_json_url?: string | null;
  results_page_url?: string | null;
  qmeandisco_global?: number | null;
  qmeandisco_error?: number | null;
  qmean4_norm_score?: number | null;
  qmean4_z_score?: number | null;
  qmean6_norm_score?: number | null;
  qmean6_z_score?: number | null;
  torsion_z_score?: number | null;
  cbeta_z_score?: number | null;
  interaction_z_score?: number | null;
  packing_z_score?: number | null;
  ss_agreement_z_score?: number | null;
  acc_agreement_z_score?: number | null;
  per_residue_qmeandisco?: Record<string, number>;
  disclaimer?: string;
  [field: string]: unknown;
}

export interface MolProbityAndStereochemistryReport {
  status: string;
  status_message: string;
  phenix_molprobity_available?: boolean;
  openstructure_stereo_available?: boolean;
  molprobity_score?: number | null;
  molprobity_clashscore?: number | null;
  rotamer_outliers_percent?: number | null;
  cbeta_deviations_count?: number | null;
  rms_bonds_angstrom?: number | null;
  rms_angles_degrees?: number | null;
  ramachandran_evaluated_residues?: number;
  ramachandran_favored_count?: number;
  ramachandran_allowed_count?: number;
  ramachandran_outlier_count?: number;
  ramachandran_favored_percent?: number | null;
  ramachandran_allowed_percent?: number | null;
  ramachandran_outlier_percent?: number | null;
  ramachandran_outliers?: unknown[];
  cis_non_proline_count?: number;
  cis_non_proline_residues?: unknown[];
  ost_clashes_count?: number | null;
  ost_average_clash_offset_angstrom?: number | null;
  ost_bonds_evaluated?: number | null;
  ost_bad_bonds_count_4sigma?: number | null;
  ost_bad_bonds_count_12sigma?: number | null;
  ost_avg_bond_z_score?: number | null;
  ost_angles_evaluated?: number | null;
  ost_bad_angles_count_4sigma?: number | null;
  ost_bad_angles_count_12sigma?: number | null;
  ost_avg_angle_z_score?: number | null;
  ost_bond_violations?: unknown[];
  ost_angle_violations?: unknown[];
  [field: string]: unknown;
}

export interface IndependentModelQualityReport {
  qmean?: QMEANAssessmentReport | null;
  stereochemistry_and_molprobity?: MolProbityAndStereochemistryReport | null;
  per_residue_profile?: ResidueQualityAndAccuracyPoint[];
  scientific_notes?: string[];
  [field: string]: unknown;
}

/** The benchmark endpoint answers with the full modelling report, extended with
 * accuracy_benchmark and independent_quality. */
export type HomologyV2BenchmarkResult = HomologyV2Report;