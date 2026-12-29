"""
Pydantic v2 domain models and API schemas for Homology Modeller V2 (ProMod3 pipeline).

Strictly avoids fabricated confidence values (mean_plddt remains None unless sourced from
an independent prediction model) and never exposes absolute server filesystem paths.
"""

from __future__ import annotations

from datetime import datetime, timezone
from typing import Optional, List, Dict
from pydantic import BaseModel, Field

from app.bio.structure.models import (
    ModellingLifecycleStatus,
    StructureQualityMetrics,
    HomologyTemplateCandidate,
    DISCLAIMER_HOMOLOGY_ON_DEMAND,
)


def _utcnow() -> datetime:
    return datetime.now(timezone.utc)


class AlignmentGapSegment(BaseModel):
    """One contiguous insertion or deletion segment in the target-template alignment."""
    gap_type: str = Field(..., description="'insertion_in_target' or 'deletion_in_target'")
    alignment_start_1based: int = Field(..., description="1-based start column in alignment")
    alignment_end_1based: int = Field(..., description="1-based end column in alignment")
    length: int = Field(..., description="Number of gap positions in this segment")
    target_position_1based: int = Field(..., description="1-based target residue index at/before gap")
    template_position_1based: int = Field(..., description="1-based template residue index at/before gap")
    is_terminal: bool = Field(False, description="True if gap is at the N- or C-terminus of the alignment")


class TemplatePreparationResult(BaseModel):
    """Outcome of retrieving, validating, and extracting a single template protein chain."""
    pdb_id: str = Field(..., description="4-character PDB identifier (or 'CUST' for user coordinates)")
    requested_chain_id: str = Field(..., description="Chain identifier requested by the caller")
    resolved_auth_chain_id: str = Field(..., description="Author chain ID (auth_asym_id) extracted from PDB")
    resolved_label_chain_id: Optional[str] = Field(None, description="mmCIF label_asym_id if resolved via RCSB")
    entity_id: Optional[str] = Field(None, description="RCSB polymer entity ID if resolved")
    entity_description: Optional[str] = Field(None, description="RCSB polymer entity description if resolved")
    title: str = Field("PDB Template", description="Structure title")
    organism: Optional[str] = Field(None, description="Source organism if known")
    experimental_method: str = Field("EXPERIMENTAL", description="Biophysical method used to determine template")
    resolution_angstrom: Optional[float] = Field(None, description="Experimental resolution in Ångströms")
    available_chains: List[str] = Field(default_factory=list, description="All protein chains present in the source PDB")
    coordinate_sequence: str = Field(..., description="Exact 1-letter amino acid sequence of coordinate-bearing residues")
    coordinate_residue_count: int = Field(..., description="Number of complete-backbone coordinate residues extracted")
    first_residue_number: Optional[int] = Field(None, description="First PDB residue sequence number in extracted chain")
    last_residue_number: Optional[int] = Field(None, description="Last PDB residue sequence number in extracted chain")
    missing_residue_numbers: List[int] = Field(
        default_factory=list,
        description="Internal residue sequence numbers absent from the PDB coordinate chain",
    )
    unobserved_internal_gaps: List[str] = Field(
        default_factory=list,
        description="Internal unobserved numbering ranges (e.g. '31-34')",
    )
    unobserved_residue_count: int = Field(0, description="Count of internal unobserved residue numbers")
    incomplete_backbone_residues_skipped: List[str] = Field(
        default_factory=list,
        description="Residues omitted because required backbone atoms (N, CA, C, O) were missing",
    )
    non_standard_residues: List[str] = Field(
        default_factory=list,
        description="Modified amino acid residue names detected in the chain",
    )
    extracted_chain_pdb_text: str = Field("", exclude=True, description="Clean single-chain PDB coordinate text")
    warnings: List[str] = Field(default_factory=list, description="Template preparation warnings")


class TemplateAlignmentEvaluation(BaseModel):
    """Detailed evaluation of target-template alignment and structural suitability."""
    template_id: str = Field(..., description="Canonical template_chain identifier (e.g. 1UBQ_A)")
    pdb_id: str = Field(..., description="PDB 4-character identifier")
    chain_id: str = Field(..., description="Resolved author chain ID")
    label_chain_id: Optional[str] = Field(None, description="Resolved mmCIF label chain ID if available")
    title: str = Field(..., description="Template structure title")
    organism: Optional[str] = Field(None, description="Template organism")
    experimental_method: str = Field(..., description="Experimental method")
    resolution_angstrom: Optional[float] = Field(None, description="Template resolution in Å")
    substitution_matrix: str = Field("BLOSUM62", description="Substitution matrix used for pairwise alignment")
    alignment_mode: str = Field("global", description="Alignment mode: 'global' or 'semi_global'")
    free_terminal_gaps: str = Field(
        "none",
        description="Resolved terminal gap policy applied ('none', 'target', 'template', or 'both')",
    )
    gap_open_penalty: float = Field(-10.0, description="Gap-opening score applied")
    gap_extend_penalty: float = Field(-0.5, description="Gap-extension score applied")
    target_length: int = Field(..., description="Length of target protein sequence (aa)")
    template_coordinate_length: int = Field(..., description="Length of coordinate-bearing template sequence (aa)")
    alignment_length: int = Field(..., description="Total columns in pairwise alignment")
    aligned_residue_pairs: int = Field(..., description="Number of target residues aligned to non-gap template residues")
    identical_residues: int = Field(..., description="Number of identical residue pairs")
    similar_residues: int = Field(..., description="Number of conservative (matrix > 0 or identical) pairs")
    sequence_identity_percent: float = Field(..., description="Global alignment sequence identity (%)")
    global_identity_percent: float = Field(0.0, description="Global alignment sequence identity (identical_residues / alignment_length * 100)")
    aligned_identity_percent: float = Field(..., description="Local sequence identity over aligned pairs (%)")
    sequence_similarity_percent: float = Field(..., description="Global alignment sequence similarity (%)")
    aligned_similarity_percent: float = Field(0.0, description="Sequence similarity over aligned residue pairs (%)")
    target_coverage_percent: float = Field(
        ...,
        description="Percentage of target residues aligned to coordinate-bearing template residues (aligned_pairs / target_length * 100)",
    )
    template_coverage_percent: float = Field(
        ...,
        description="Percentage of coordinate-bearing template residues aligned to target residues",
    )
    alignment_score: float = Field(..., description="Raw Needleman-Wunsch BLOSUM62 alignment score")
    gap_count: int = Field(..., description="Total gap positions across target and template in alignment")
    gap_segments_count: int = Field(0, description="Number of contiguous indel segments")
    target_insertion_residues: int = Field(0, description="Total target residues inserted relative to template")
    target_deletion_residues: int = Field(0, description="Total template residues deleted relative to target")
    gap_distribution: List[AlignmentGapSegment] = Field(
        default_factory=list,
        description="Positional breakdown of all insertion and deletion segments",
    )
    aligned_target_sequence: str = Field(..., description="Aligned target sequence with '-' gaps")
    aligned_template_sequence: str = Field(..., description="Aligned template sequence with '-' gaps")
    alignment_match_line: str = Field(..., description="Match line ('|' identical, '+' similar, ' ' mismatch/gap)")
    target_start: int = Field(..., description="1-based first aligned target residue position")
    target_end: int = Field(..., description="1-based last aligned target residue position")
    template_start: int = Field(..., description="1-based first aligned template residue position")
    template_end: int = Field(..., description="1-based last aligned template residue position")
    composite_template_score: float = Field(..., description="Composite suitability score (0-100)")
    coordinate_correspondence_verified: bool = Field(
        ...,
        description="True if ungapped aligned template sequence exactly matches extracted coordinate sequence",
    )
    is_suitable: bool = Field(..., description="True if alignment meets physical requirements for ProMod3")
    suitability_reason: str = Field(..., description="Explanation of suitability decision")
    candidate: HomologyTemplateCandidate = Field(..., description="Compatible HomologyTemplateCandidate object")
    warnings: List[str] = Field(default_factory=list, description="Biological or alignment warnings")


class StructuralQualityAssessment(BaseModel):
    """Independent post-modelling structural and geometric assessment of a generated model."""
    is_valid: bool = Field(..., description="True if structure parses cleanly and passes core geometric checks")
    pdb_parse_success: bool = Field(..., description="True if Biopython PDBParser parsed the structure without error")
    syntax_validation_passed: bool = Field(..., description="True if Reading Frame validate_pdb_structure passed")
    chains_present: List[str] = Field(default_factory=list, description="Chain IDs present in generated model")
    expected_chain_present: bool = Field(..., description="True if expected model chain is present")
    residue_count: int = Field(0, description="Number of amino acid residues in generated model")
    expected_residue_count: int = Field(0, description="Number of target residues expected in covered span")
    target_length: int = Field(0, description="Total length of submitted target sequence")
    modelled_coverage_of_target_percent: float = Field(
        0.0,
        description="Percentage of submitted target residues present with 3D coordinates in the generated model",
    )
    sequence_correspondence_valid: bool = Field(
        False,
        description="True if generated model residue sequence matches the target sequence over the modelled span",
    )
    modelled_sequence: str = Field("", description="1-letter amino acid sequence extracted from generated model")
    atom_count: int = Field(0, description="Total heavy ATOM count in generated model")
    backbone_complete_residues: int = Field(
        0,
        description="Number of residues containing all 4 heavy backbone atoms (N, CA, C, O)",
    )
    missing_backbone_atoms: List[str] = Field(
        default_factory=list,
        description="List of any residues missing N, CA, C, or O atoms",
    )
    all_coordinates_finite: bool = Field(False, description="True if all atomic (x, y, z) coordinates are finite")
    peptide_bonds_evaluated: int = Field(0, description="Number of consecutive C(i)-N(i+1) peptide bonds checked")
    peptide_cn_distance_mean_angstrom: Optional[float] = Field(None, description="Mean C(i)-N(i+1) bond distance (Å)")
    peptide_cn_distance_min_angstrom: Optional[float] = Field(None, description="Minimum C(i)-N(i+1) bond distance (Å)")
    peptide_cn_distance_max_angstrom: Optional[float] = Field(None, description="Maximum C(i)-N(i+1) bond distance (Å)")
    peptide_bond_breaks_count: int = Field(
        0,
        description="Number of consecutive residues with C(i)-N(i+1) distance outside [1.10, 1.75] Å",
    )
    ca_ca_distances_evaluated: int = Field(0, description="Number of consecutive CA(i)-CA(i+1) pairs checked")
    ca_ca_distance_mean_angstrom: Optional[float] = Field(None, description="Mean consecutive CA-CA distance (Å)")
    ca_ca_distance_min_angstrom: Optional[float] = Field(None, description="Minimum consecutive CA-CA distance (Å)")
    ca_ca_distance_max_angstrom: Optional[float] = Field(None, description="Maximum consecutive CA-CA distance (Å)")
    ca_ca_discontinuities_count: int = Field(
        0,
        description="Number of consecutive residues with CA-CA distance outside [2.60, 4.50] Å",
    )
    unexpected_missing_residues: List[int] = Field(
        default_factory=list,
        description="Internal residue numbers unexpectedly missing inside the modelled span",
    )
    duplicate_residue_identities: List[str] = Field(
        default_factory=list,
        description="Duplicate residue identifiers or duplicate atom names within a residue",
    )
    steric_clash_pairs_count: int = Field(
        0,
        description="Count of non-bonded heavy atom pairs closer than 2.0 Å",
    )
    clash_score_per_1000_atoms: Optional[float] = Field(
        None,
        description="Non-bonded heavy atom clashes (< 2.0 Å) per 1,000 atoms",
    )
    mean_plddt: Optional[float] = Field(
        None,
        description="Always None for ProMod3 models (no fabricated pLDDT)",
    )
    geometric_defects: List[str] = Field(default_factory=list, description="Detected physical or geometric defects")
    warnings: List[str] = Field(default_factory=list, description="Structural validation warnings")
    errors: List[str] = Field(default_factory=list, description="Structural validation errors")
    quality_summary: str = Field("", description="Human-readable summary of geometric validation")


class ResidueQualityAndAccuracyPoint(BaseModel):
    """Per-residue estimated quality (QMEANDisCo), dihedral geometry, and actual reference accuracy (lDDT)."""
    residue_number: int = Field(..., description="1-based residue number in generated model")
    insertion_code: str = Field("", description="PDB insertion code if any")
    chain_id: str = Field("A", description="Model chain identifier")
    amino_acid: str = Field(..., description="1-letter amino acid code in generated model")
    qmeandisco_local_score: Optional[float] = Field(
        None,
        description="Estimated local quality score (0-1) from SWISS-MODEL QMEANDisCo (statistical estimate, NOT actual lDDT)",
    )
    actual_local_lddt: Optional[float] = Field(
        None,
        description="Actual all-atom local lDDT (0-1) vs experimental reference via ost compare-structures (None without reference)",
    )
    actual_backbone_local_lddt: Optional[float] = Field(
        None,
        description="Actual C-alpha backbone local lDDT (0-1) vs experimental reference via ost compare-structures (None without reference)",
    )
    reference_residue_id: Optional[str] = Field(
        None,
        description="Mapped experimental reference residue identifier (<chain>.<resnum>.<inscode>) if aligned",
    )
    reference_amino_acid: Optional[str] = Field(
        None,
        description="1-letter amino acid code at the corresponding experimental reference position",
    )
    phi_degrees: Optional[float] = Field(None, description="Backbone phi dihedral angle (degrees)")
    psi_degrees: Optional[float] = Field(None, description="Backbone psi dihedral angle (degrees)")
    omega_degrees: Optional[float] = Field(None, description="Peptide omega dihedral angle (degrees)")
    ramachandran_region: Optional[str] = Field(
        None,
        description="Ramachandran classification: 'favored', 'allowed', 'outlier', or 'terminal'",
    )
    has_stereochemical_violation: bool = Field(
        False,
        description="True if flagged for bond, angle, clash, or Ramachandran outlier",
    )
    violation_details: List[str] = Field(
        default_factory=list,
        description="Specific stereochemical or geometric issues at this residue",
    )


class QMEANAssessmentReport(BaseModel):
    """Independent estimated quality report from the official SWISS-MODEL QMEAN Web Service API."""
    status: str = Field(
        "not_requested",
        description="'completed', 'running', 'consent_required', 'unavailable', 'failed', or 'not_requested'",
    )
    status_message: str = Field("", description="Human-readable QMEAN assessment status")
    user_consent_granted: bool = Field(
        False,
        description="True if explicit user consent was provided before external structure upload",
    )
    project_name: Optional[str] = Field(None, description="QMEAN submission project name")
    method: Optional[str] = Field(None, description="QMEAN method ('QMEANDisCo' or 'QMEAN')")
    qmean_version: Optional[str] = Field(None, description="SWISS-MODEL QMEAN service version")
    smtl_version: Optional[str] = Field(None, description="SWISS-MODEL Template Library version used by QMEANDisCo")
    results_json_url: Optional[str] = Field(None, description="Official SWISS-MODEL QMEAN JSON result URL")
    results_page_url: Optional[str] = Field(None, description="Official SWISS-MODEL QMEAN interactive web report URL")
    qmeandisco_global: Optional[float] = Field(
        None,
        description="Global QMEANDisCo score (0.0-1.0); estimated quality, never actual experimental lDDT",
    )
    qmeandisco_error: Optional[float] = Field(
        None,
        description="Estimated standard error (±) on global QMEANDisCo score",
    )
    qmean4_norm_score: Optional[float] = Field(None, description="Normalized QMEAN4 score (0.0-1.0)")
    qmean4_z_score: Optional[float] = Field(None, description="QMEAN4 Z-score relative to high-resolution PDB structures")
    qmean6_norm_score: Optional[float] = Field(None, description="Normalized QMEAN6 score (0.0-1.0)")
    qmean6_z_score: Optional[float] = Field(None, description="QMEAN6 Z-score relative to high-resolution PDB structures")
    torsion_z_score: Optional[float] = Field(None, description="Torsion angle potential Z-score")
    cbeta_z_score: Optional[float] = Field(None, description="C-beta interaction potential Z-score")
    interaction_z_score: Optional[float] = Field(None, description="All-atom pairwise interaction potential Z-score")
    packing_z_score: Optional[float] = Field(None, description="Solvation/packing potential Z-score")
    ss_agreement_z_score: Optional[float] = Field(None, description="Secondary-structure agreement Z-score")
    acc_agreement_z_score: Optional[float] = Field(None, description="Solvent-accessibility agreement Z-score")
    per_residue_qmeandisco: Dict[int, float] = Field(
        default_factory=dict,
        description="Map of 1-based model residue number -> local QMEANDisCo estimated quality score (0.0-1.0)",
    )
    disclaimer: str = Field(
        "QMEANDisCo, QMEAN4, and QMEAN6 are statistical/machine-learning model quality estimates computed by the "
        "SWISS-MODEL QMEAN service. They are estimated quality predictions, NOT actual experimental lDDT or AlphaFold pLDDT.",
        description="Mandatory scientific disclaimer for QMEAN scores",
    )


class MolProbityAndStereochemistryReport(BaseModel):
    """Stereochemical, dihedral (Ramachandran), C-beta, and MolProbity validation report."""
    status: str = Field(
        ...,
        description="'completed_phenix', 'completed_openstructure_and_dihedrals', or 'unavailable'",
    )
    status_message: str = Field(..., description="Human-readable stereochemistry validation summary")
    phenix_molprobity_available: bool = Field(
        False,
        description="True if local phenix.molprobity executable was found and executed",
    )
    openstructure_stereo_available: bool = Field(
        False,
        description="True if OpenStructure 2.12.0 CheckStereoChemistry and FilterClashes were executed",
    )
    molprobity_score: Optional[float] = Field(
        None,
        description="Overall MolProbity score from phenix.molprobity (strictly None if phenix.molprobity is unavailable)",
    )
    molprobity_clashscore: Optional[float] = Field(
        None,
        description="All-atom MolProbity clashscore from phenix.molprobity (strictly None if phenix.molprobity is unavailable)",
    )
    rotamer_outliers_percent: Optional[float] = Field(
        None,
        description="Side-chain rotamer outlier percentage from phenix.molprobity (strictly None if unavailable)",
    )
    cbeta_deviations_count: Optional[int] = Field(
        None,
        description="Count of C-beta position deviations > 0.25 Å from ideal tetrahedral geometry",
    )
    rms_bonds_angstrom: Optional[float] = Field(
        None,
        description="RMS deviation of covalent bond lengths (Å) from ideal stereochemical values",
    )
    rms_angles_degrees: Optional[float] = Field(
        None,
        description="RMS deviation of covalent bond angles (degrees) from ideal stereochemical values",
    )
    ramachandran_evaluated_residues: int = Field(0, description="Number of non-terminal residues evaluated for phi/psi")
    ramachandran_favored_count: int = Field(0, description="Count of residues in Ramachandran favored regions")
    ramachandran_allowed_count: int = Field(0, description="Count of residues in Ramachandran allowed regions")
    ramachandran_outlier_count: int = Field(0, description="Count of residues in Ramachandran outlier regions")
    ramachandran_favored_percent: Optional[float] = Field(None, description="Percentage of residues in Ramachandran favored regions")
    ramachandran_allowed_percent: Optional[float] = Field(None, description="Percentage of residues in Ramachandran allowed regions")
    ramachandran_outlier_percent: Optional[float] = Field(None, description="Percentage of residues in Ramachandran outlier regions")
    ramachandran_outliers: List[str] = Field(default_factory=list, description="List of Ramachandran outlier residues")
    cis_non_proline_count: int = Field(0, description="Count of non-proline cis-peptide bonds (|omega| < 30°)")
    cis_non_proline_residues: List[str] = Field(default_factory=list, description="Residues with non-proline cis-peptide bonds")
    ost_clashes_count: Optional[int] = Field(None, description="Steric clash count from OpenStructure FilterClashes")
    ost_average_clash_offset_angstrom: Optional[float] = Field(
        None,
        description="Mean clash distance offset (Å) from OpenStructure FilterClashes",
    )
    ost_bonds_evaluated: Optional[int] = Field(None, description="Total covalent bonds evaluated by OpenStructure")
    ost_bad_bonds_count_4sigma: Optional[int] = Field(None, description="Bond length violations > 4 sigma in OpenStructure")
    ost_bad_bonds_count_12sigma: Optional[int] = Field(None, description="Bond length violations > 12 sigma in OpenStructure")
    ost_avg_bond_z_score: Optional[float] = Field(None, description="Mean bond length Z-score from OpenStructure")
    ost_angles_evaluated: Optional[int] = Field(None, description="Total bond angles evaluated by OpenStructure")
    ost_bad_angles_count_4sigma: Optional[int] = Field(None, description="Bond angle violations > 4 sigma in OpenStructure")
    ost_bad_angles_count_12sigma: Optional[int] = Field(None, description="Bond angle violations > 12 sigma in OpenStructure")
    ost_avg_angle_z_score: Optional[float] = Field(None, description="Mean bond angle Z-score from OpenStructure")
    ost_bond_violations: List[str] = Field(default_factory=list, description="Detailed bond length violations")
    ost_angle_violations: List[str] = Field(default_factory=list, description="Detailed bond angle violations")


class IndependentModelQualityReport(BaseModel):
    """Combined independent model quality report (QMEANDisCo/QMEAN4/6 + MolProbity/Stereochemistry + per-residue profile)."""
    qmean: QMEANAssessmentReport = Field(default_factory=QMEANAssessmentReport)
    stereochemistry_and_molprobity: MolProbityAndStereochemistryReport
    per_residue_profile: List[ResidueQualityAndAccuracyPoint] = Field(default_factory=list)
    scientific_notes: List[str] = Field(default_factory=list)


class StructuralAccuracyBenchmarkReport(BaseModel):
    """
    Actual structural accuracy benchmark against a verified experimental reference structure
    using OpenStructure 2.12.0 (`ost compare-structures`).
    Never computed without a valid experimental reference; never conflated with estimated quality.
    """
    status: str = Field(
        "no_reference_supplied",
        description="'completed', 'no_reference_supplied', 'failed', or 'unavailable'",
    )
    status_message: str = Field(
        "No experimental reference structure was supplied for benchmarking.",
        description="Human-readable benchmark outcome summary",
    )
    openstructure_version: Optional[str] = Field(None, description="OpenStructure version used for comparison")
    reference_pdb_id: Optional[str] = Field(None, description="4-character PDB ID of experimental reference")
    reference_requested_chain_id: Optional[str] = Field(None, description="Requested reference chain ID")
    reference_resolved_auth_chain_id: Optional[str] = Field(None, description="Resolved author chain ID in reference")
    reference_resolved_label_chain_id: Optional[str] = Field(None, description="Resolved mmCIF label chain ID in reference")
    reference_title: Optional[str] = Field(None, description="Experimental reference structure title")
    reference_experimental_method: Optional[str] = Field(None, description="Experimental method of reference structure")
    reference_resolution_angstrom: Optional[float] = Field(None, description="Experimental resolution (Å) of reference")
    reference_format: str = Field("pdb", description="Reference file format ('pdb' or 'cif')")
    reference_ligands_present: List[str] = Field(
        default_factory=list,
        description="Non-water HETATM ligand codes present in the experimental reference (e.g. ['AP4'])",
    )
    reference_ligand_context_note: Optional[str] = Field(
        None,
        description="Note describing ligand-bound or conformational state of the experimental reference",
    )
    reference_total_residues: int = Field(0, description="Number of resolved amino acid residues in reference chain")
    reference_first_residue_number: Optional[int] = Field(None, description="First PDB residue number in reference chain")
    reference_last_residue_number: Optional[int] = Field(None, description="Last PDB residue number in reference chain")
    reference_unobserved_residue_count: int = Field(
        0,
        description="Number of internal unobserved residue numbers in reference chain",
    )
    reference_unobserved_gaps: List[str] = Field(
        default_factory=list,
        description="Internal unobserved residue numbering ranges in reference chain",
    )
    model_total_residues: int = Field(0, description="Number of amino acid residues in generated model")
    mapped_residue_pairs_count: int = Field(
        0,
        description="Number of residue pairs mapped between model and experimental reference by sequence alignment",
    )
    comparison_coverage_of_model_percent: Optional[float] = Field(
        None,
        description="Percentage of generated model residues mapped to reference coordinates",
    )
    comparison_coverage_of_reference_percent: Optional[float] = Field(
        None,
        description="Percentage of resolved reference chain residues mapped to model coordinates",
    )
    chain_mapping: Dict[str, str] = Field(
        default_factory=dict,
        description="Reference chain -> Model chain mapping established by ost compare-structures",
    )
    inconsistent_residues: List[str] = Field(
        default_factory=list,
        description="Aligned positions where reference and model residue names differ (e.g. point mutations/variants)",
    )
    aligned_reference_sequence: Optional[str] = Field(
        None,
        description="Aligned reference chain sequence from ost compare-structures",
    )
    aligned_model_sequence: Optional[str] = Field(
        None,
        description="Aligned model chain sequence from ost compare-structures",
    )
    tm_score: Optional[float] = Field(
        None,
        description="Actual TM-score (0.0-1.0) from OpenStructure US-align integration (--tm-score)",
    )
    lddt_global: Optional[float] = Field(
        None,
        description="Actual global all-atom lDDT (0.0-1.0) from ost compare-structures --lddt",
    )
    bb_lddt_global: Optional[float] = Field(
        None,
        description="Actual global backbone C-alpha lDDT (0.0-1.0) from ost compare-structures --bb-lddt",
    )
    gdt_ts: Optional[float] = Field(
        None,
        description="Actual GDT-TS (0.0-1.0, cutoffs 1, 2, 4, 8 Å) from ost compare-structures --rigid-scores",
    )
    gdt_ha: Optional[float] = Field(
        None,
        description="Actual GDT-HA (0.0-1.0, cutoffs 0.5, 1, 2, 4 Å) from ost compare-structures --rigid-scores",
    )
    ca_rmsd_angstrom: Optional[float] = Field(
        None,
        description="Actual C-alpha RMSD (Å) after rigid Kabsch superposition (--rigid-scores)",
    )
    model_clashes_count: Optional[int] = Field(None, description="Model stereochemical clashes reported during lDDT check")
    model_bad_bonds_count: Optional[int] = Field(None, description="Model bad bonds (>12 sigma) reported during lDDT check")
    model_bad_angles_count: Optional[int] = Field(None, description="Model bad angles (>12 sigma) reported during lDDT check")
    reference_clashes_count: Optional[int] = Field(None, description="Reference stereochemical clashes reported during lDDT check")
    reference_bad_bonds_count: Optional[int] = Field(None, description="Reference bad bonds reported during lDDT check")
    reference_bad_angles_count: Optional[int] = Field(None, description="Reference bad angles reported during lDDT check")
    local_lddt_by_model_residue: Dict[int, float] = Field(
        default_factory=dict,
        description="Map of 1-based model residue number -> actual all-atom local lDDT (0.0-1.0)",
    )
    bb_local_lddt_by_model_residue: Dict[int, float] = Field(
        default_factory=dict,
        description="Map of 1-based model residue number -> actual C-alpha backbone local lDDT (0.0-1.0)",
    )
    per_residue_comparison: List[ResidueQualityAndAccuracyPoint] = Field(
        default_factory=list,
        description="Residue-by-residue mapping and accuracy metrics across the model",
    )
    warnings: List[str] = Field(default_factory=list)
    scientific_disclaimers: List[str] = Field(
        default_factory=lambda: [
            "Actual structural accuracy metrics (TM-score, lDDT, Backbone lDDT, GDT-TS, C-alpha RMSD) measure geometric "
            "agreement against the supplied experimental reference structure via OpenStructure 2.12.0 (ost compare-structures).",
            "Differences between the model and experimental reference may reflect template divergence, indel loop uncertainty, "
            "or ligand-induced conformational changes (e.g. open vs. closed domain states).",
        ]
    )


class HomologyV2BenchmarkRequest(BaseModel):
    """Request payload to evaluate independent quality and/or benchmark accuracy on a completed V2 modelling job."""
    reference_pdb_id: Optional[str] = Field(
        None,
        description="Optional 4-character experimental reference PDB ID (e.g. '2C95')",
    )
    reference_chain_id: Optional[str] = Field(
        "A",
        description="Reference chain ID (author chain ID or mmCIF label chain ID, default 'A')",
    )
    reference_structure_text: Optional[str] = Field(
        None,
        description="Optional raw experimental reference PDB or mmCIF coordinate text",
    )
    reference_format_hint: Optional[str] = Field(
        None,
        description="Optional format hint for reference_structure_text: 'pdb' or 'cif'",
    )
    allow_template_as_reference: bool = Field(
        False,
        description="False by default: prevents using the modelling template as the experimental reference in a blind benchmark",
    )
    run_qmean: bool = Field(
        False,
        description="Whether to request QMEANDisCo and QMEAN4/6 scores from the official SWISS-MODEL QMEAN API",
    )
    qmean_user_consent: bool = Field(
        False,
        description="Explicit user consent required before uploading model coordinates to external SWISS-MODEL QMEAN API",
    )
    qmean_email: Optional[str] = Field(
        None,
        description="Email address required by the official SWISS-MODEL QMEAN submission service",
    )
    qmean_project_name: Optional[str] = Field(
        None,
        description="Optional project name for SWISS-MODEL QMEAN submission",
    )
    qmean_method: str = Field(
        "qmeandisco",
        description="SWISS-MODEL QMEAN method: 'qmeandisco' or 'qmean'",
    )
    qmean_result_url: Optional[str] = Field(
        None,
        description="Optional existing SWISS-MODEL QMEAN results_json URL to retrieve/attach without re-uploading",
    )
    qmean_poll_timeout_seconds: float = Field(
        45.0,
        description="Maximum seconds to poll SWISS-MODEL QMEAN before returning running status with results_json_url",
    )


class EvaluatedTemplateCandidateSummary(BaseModel):
    """Summary of one evaluated template candidate during manual or automatic template selection."""
    template_id: str = Field(..., description="Canonical template_chain identifier (e.g. 1UBQ_A)")
    pdb_id: str = Field(..., description="4-character PDB identifier")
    chain_id: str = Field(..., description="Resolved author chain ID")
    label_chain_id: Optional[str] = Field(None, description="Resolved mmCIF label chain ID if known")
    title: str = Field("PDB Template", description="Template structure title")
    organism: Optional[str] = Field(None, description="Source organism if known")
    experimental_method: str = Field("EXPERIMENTAL", description="Experimental method")
    resolution_angstrom: Optional[float] = Field(None, description="Template resolution in Å")
    unobserved_residue_count: int = Field(0, description="Number of internal unobserved residue numbers")
    substitution_matrix: str = Field("BLOSUM62", description="Substitution matrix used")
    alignment_mode: str = Field("global", description="Alignment mode used")
    free_terminal_gaps: str = Field("none", description="Terminal gap policy applied")
    global_identity_percent: float = Field(..., description="Global sequence identity (%)")
    aligned_identity_percent: float = Field(..., description="Aligned-residue sequence identity (%)")
    sequence_similarity_percent: float = Field(..., description="Global sequence similarity (%)")
    target_coverage_percent: float = Field(..., description="Target coverage by template residues (%)")
    template_coverage_percent: float = Field(..., description="Template coverage by target residues (%)")
    composite_template_score: float = Field(..., description="Normalized composite suitability score (0-100)")
    is_suitable: bool = Field(..., description="True if candidate meets minimum modelling suitability criteria")
    suitability_reason: str = Field(..., description="Suitability or rejection explanation")
    rank: int = Field(1, description="1-based ranking position among evaluated candidates")
    selected: bool = Field(False, description="True if this candidate was selected for modelling")


class HomologyV2JobSubmitRequest(BaseModel):
    """Request payload for submitting a V2 ProMod3 homology modelling job."""
    target_sequence: str = Field(..., description="Target protein amino acid sequence (raw or FASTA)")
    template_pdb_id: Optional[str] = Field(
        None,
        description="4-character RCSB PDB identifier (e.g. '1UBQ'). Required unless template_pdb_text, template_id, or auto_select_template=True is supplied.",
    )
    template_chain_id: Optional[str] = Field(
        "A",
        description="Selected template chain ID (author chain ID or mmCIF label chain ID, default 'A')",
    )
    template_id: Optional[str] = Field(
        None,
        description="Optional combined template_chain identifier (e.g. '1UBQ_A') for backward compatibility",
    )
    template_pdb_text: Optional[str] = Field(
        None,
        description="Optional raw PDB coordinate text for local testing or custom user-supplied templates",
    )
    auto_select_template: bool = Field(
        False,
        description="When True and no manual template is specified, automatically search RCSB, evaluate top candidates, and select the best suitable template",
    )
    max_template_candidates: int = Field(
        5,
        description="Maximum number of RCSB template candidates to evaluate when auto_select_template is True",
    )
    substitution_matrix: str = Field(
        "BLOSUM62",
        description="Substitution matrix: 'BLOSUM45', 'BLOSUM62', 'BLOSUM80', or 'PAM250'",
    )
    alignment_mode: str = Field(
        "global",
        description="Alignment mode: 'global' or 'semi_global'",
    )
    free_terminal_gaps: Optional[str] = Field(
        None,
        description="Directional terminal overhang treatment for semi_global alignment: 'target', 'template', 'both', 'auto', or 'none'",
    )
    gap_open_penalty: float = Field(
        -10.0,
        description="Gap-opening score (negative float, default -10.0)",
    )
    gap_extend_penalty: float = Field(
        -0.5,
        description="Gap-extension score (negative float, default -0.5)",
    )
    label: Optional[str] = Field(None, description="Optional user label for the modelling job")
    protein_id: Optional[str] = Field(None, description="Optional associated Protein database ID")


class HomologyV2JobSummaryResponse(BaseModel):
    """Lightweight summary item for GET /api/v1/structures/homology/v2/jobs (excludes PDB coordinates and per-residue arrays)."""
    job_id: str = Field(..., description="Unique job UUID")
    short_job_id: str = Field(..., description="Short 8-character job identifier")
    label: Optional[str] = Field(None, description="Optional user label / protein name")
    protein_id: Optional[str] = Field(None, description="Optional associated Protein database ID")
    lifecycle_status: ModellingLifecycleStatus = Field(..., description="Current lifecycle status")
    progress_percent: int = Field(0, description="Job progress percentage (0-100)")
    status_message: str = Field(..., description="Human-readable status description")
    target_length: int = Field(..., description="Target protein sequence length (aa)")
    selected_template: str = Field(..., description="Canonical template identifier (e.g. 1UBQ_A)")
    template_pdb_id: str = Field(..., description="Template PDB ID")
    template_chain_id: str = Field(..., description="Selected/resolved template chain ID")
    label_chain_id: Optional[str] = Field(None, description="mmCIF label_asym_id if known")
    sequence_identity_percent: Optional[float] = Field(None, description="Target-template sequence identity (%)")
    sequence_coverage_percent: Optional[float] = Field(None, description="Template-supported target coverage (%)")
    modelled_target_completeness_percent: Optional[float] = Field(
        None,
        description="Percentage of target residues present in the generated model (0-100%)",
    )
    selection_mode: str = Field("manual", description="Template selection mode: 'manual' or 'auto_rcsb'")
    engine_name: str = Field("promod3_v2", description="Modelling engine identifier")
    model_available: bool = Field(False, description="True if model.pdb is available for download")
    generated_structure_id: Optional[str] = Field(None, description="Generated model identifier if completed")
    structure_reference: Optional[str] = Field(None, description="Logical relative storage reference")
    error_message: Optional[str] = Field(None, description="Error details if job failed")
    created_at: datetime = Field(default_factory=_utcnow)
    completed_at: Optional[datetime] = Field(None)
    execution_duration_seconds: Optional[float] = Field(None)


class HomologyV2JobStatusResponse(BaseModel):
    """Non-blocking job status response for GET/POST /api/v1/structures/homology/v2/jobs."""
    job_id: str = Field(..., description="Unique job UUID")
    lifecycle_status: ModellingLifecycleStatus = Field(..., description="Current lifecycle status")
    progress_percent: int = Field(0, description="Job progress percentage (0-100)")
    status_message: str = Field(..., description="Human-readable status description")
    target_length: int = Field(..., description="Target protein sequence length (aa)")
    selected_template: str = Field(..., description="Canonical template identifier (e.g. 1UBQ_A)")
    selected_template_id: Optional[str] = Field(None, description="Alias for selected_template")
    template_pdb_id: str = Field(..., description="Template PDB ID")
    template_chain_id: str = Field(..., description="Selected/resolved template chain ID")
    label_chain_id: Optional[str] = Field(None, description="mmCIF label_asym_id if known")
    template_resolution_angstrom: Optional[float] = Field(None, description="Template resolution in Å")
    template_experimental_method: Optional[str] = Field(None, description="Template experimental method")
    sequence_identity_percent: Optional[float] = Field(None, description="Target-template sequence identity (%)")
    sequence_coverage_percent: Optional[float] = Field(None, description="Target sequence coverage (%)")
    selection_mode: str = Field("manual", description="Template selection mode: 'manual' or 'auto_rcsb'")
    selection_reason: Optional[str] = Field(None, description="Explanation of template selection decision")
    evaluated_candidates: List[EvaluatedTemplateCandidateSummary] = Field(
        default_factory=list,
        description="Ranked summary of all evaluated template candidates",
    )
    engine_name: str = Field("promod3_v2", description="Modelling engine identifier")
    engine_available: bool = Field(True, description="True if modelling engine is available")
    promod3_version: str = Field("3.7.1", description="ProMod3 version in WSL2")
    openstructure_version: str = Field("2.12.0", description="OpenStructure version in WSL2")
    model_available: bool = Field(False, description="True if model.pdb has been generated and is ready for download")
    generated_structure_id: Optional[str] = Field(None, description="Generated model identifier if completed")
    model_structure_id: Optional[str] = Field(None, description="Alias for generated_structure_id")
    model_pdb_text: Optional[str] = Field(None, description="Generated PDB coordinate text when completed")
    quality_metrics: Optional[StructureQualityMetrics] = Field(None, description="Quality metrics when completed")
    independent_quality: Optional[IndependentModelQualityReport] = Field(
        None,
        description="Independent model quality assessment (QMEANDisCo, QMEAN4/6, MolProbity & OpenStructure stereochemistry)",
    )
    accuracy_benchmark: Optional[StructuralAccuracyBenchmarkReport] = Field(
        None,
        description="Actual structural accuracy benchmark (TM-score, lDDT, GDT-TS, RMSD) when an experimental reference is supplied",
    )
    structure_reference: Optional[str] = Field(
        None,
        description="Logical relative storage reference (never exposes host filesystem paths)",
    )
    warnings: List[str] = Field(default_factory=list, description="Biological, alignment, or structural warnings")
    error_message: Optional[str] = Field(None, description="Error details if job failed")
    disclaimer: str = Field(DISCLAIMER_HOMOLOGY_ON_DEMAND, description="Required scientific disclaimer")
    created_at: datetime = Field(default_factory=_utcnow)
    completed_at: Optional[datetime] = Field(None)
    execution_duration_seconds: Optional[float] = Field(None)


class HomologyV2ModellingReport(BaseModel):
    """Comprehensive scientific report for a completed (or failed) V2 homology modelling job."""
    job_id: str = Field(..., description="Unique job UUID")
    generated_structure_id: Optional[str] = Field(None, description="Generated structure identifier")
    lifecycle_status: ModellingLifecycleStatus = Field(..., description="Current lifecycle status")
    status_message: str = Field(..., description="Human-readable status description")
    engine_name: str = Field("promod3_v2", description="Modelling engine identifier")
    promod3_version: str = Field("3.7.1", description="ProMod3 engine version")
    openstructure_version: str = Field("2.12.0", description="OpenStructure framework version")
    target_sequence: str = Field(..., description="Validated clean target amino acid sequence")
    target_length: int = Field(..., description="Target sequence length (aa)")
    label: Optional[str] = Field(None, description="Optional user label")
    protein_id: Optional[str] = Field(None, description="Optional linked Protein ID")
    template_pdb_id: str = Field(..., description="Template PDB ID")
    template_chain_id: str = Field(..., description="Resolved author chain ID")
    label_chain_id: Optional[str] = Field(None, description="mmCIF label chain ID if resolved")
    template_resolution_angstrom: Optional[float] = Field(None, description="Template resolution in Å")
    template_experimental_method: Optional[str] = Field(None, description="Template experimental method")
    sequence_identity_percent: Optional[float] = Field(None, description="Global alignment identity (%)")
    sequence_coverage_percent: Optional[float] = Field(None, description="Target alignment coverage (%)")
    selection_mode: str = Field("manual", description="Template selection mode: 'manual' or 'auto_rcsb'")
    selection_reason: Optional[str] = Field(None, description="Explanation of template selection decision")
    evaluated_candidates: List[EvaluatedTemplateCandidateSummary] = Field(
        default_factory=list,
        description="All evaluated template candidates with scores, rankings, and suitability reasons",
    )
    template_preparation: Optional[TemplatePreparationResult] = Field(
        None,
        description="Template retrieval, chain extraction, and missing-residue diagnostics",
    )
    alignment_evaluation: Optional[TemplateAlignmentEvaluation] = Field(
        None,
        description="Target-template pairwise alignment and suitability evaluation",
    )
    quality_metrics: Optional[StructureQualityMetrics] = Field(
        None,
        description="Standardized structure quality metrics (mean_plddt is strictly None)",
    )
    structural_validation: Optional[StructuralQualityAssessment] = Field(
        None,
        description="Post-modelling Biopython & geometric validation results",
    )
    independent_quality: Optional[IndependentModelQualityReport] = Field(
        None,
        description="Independent model quality assessment (QMEANDisCo, QMEAN4/6, MolProbity & OpenStructure stereochemistry)",
    )
    accuracy_benchmark: Optional[StructuralAccuracyBenchmarkReport] = Field(
        None,
        description="Actual structural accuracy benchmark (TM-score, lDDT, GDT-TS, RMSD) when an experimental reference is supplied",
    )
    storage_reference: Optional[str] = Field(
        None,
        description="Logical relative storage key (e.g. homology_v2/<job_id>/model.pdb)",
    )
    model_available: bool = Field(False, description="True if model coordinates are available for download")
    warnings: List[str] = Field(default_factory=list, description="Aggregated pipeline warnings")
    errors: List[str] = Field(default_factory=list, description="Aggregated pipeline errors")
    error_message: Optional[str] = Field(None, description="Primary error message if failed")
    disclaimer: str = Field(DISCLAIMER_HOMOLOGY_ON_DEMAND, description="Required scientific disclaimer")
    created_at: datetime = Field(default_factory=_utcnow)
    completed_at: Optional[datetime] = Field(None)
    execution_duration_seconds: Optional[float] = Field(None)
