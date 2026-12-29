"""
Pydantic data models for Antimicrobial Resistance (AMR) Analysis.
Defines formal schemas for the complete evidence hierarchy:
RAW SOURCE OBSERVATION -> NORMALIZED SOURCE EVIDENCE -> RECONCILED FINDING -> CONCORDANCE -> INTERPRETATION
"""

from __future__ import annotations

from datetime import datetime, timezone
from enum import Enum
from typing import Any, Dict, List, Optional
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator


def _utcnow() -> datetime:
    return datetime.now(timezone.utc)


# ==========================================
# Formal Enums & Taxonomies
# ==========================================

class SourceEvidenceStatus(str, Enum):
    """
    Formal source evidence status evaluating individual resource detection.
    """
    REPORTED = "REPORTED"             # Positive hit detected by source meeting thresholds
    NOT_REPORTED = "NOT_REPORTED"     # Target not detected/reported by source
    NEGATIVE = "NEGATIVE"             # Target actively screened and confirmed absent/wild-type
    NOT_ASSESSED = "NOT_ASSESSED"     # Tool does not evaluate this class/target/organism
    UNSUPPORTED = "UNSUPPORTED"       # Input format, organism, or sequence outside tool capability
    UNAVAILABLE = "UNAVAILABLE"       # Tool offline, uninstalled, or failed during execution
    FAILED = "FAILED"                 # Process crashed, invalid output, or execution error



class CrossResourceRelationship(str, Enum):
    """
    Formal cross-resource equivalence and relationship vocabulary.
    """
    SAME_DETERMINANT = "SAME_DETERMINANT"           # Exact determinant identity confirmed
    SAME_GENE_FAMILY = "SAME_GENE_FAMILY"           # Common gene family, differing allele resolution
    SAME_ALLELE = "SAME_ALLELE"                     # Exact allele match across resources
    SAME_MUTATION = "SAME_MUTATION"                 # Exact mutation at identical codon/protein pos
    RELATED_FINDING = "RELATED_FINDING"             # Common mechanism with divergent naming
    DISTINCT_FINDING = "DISTINCT_FINDING"           # Independent determinant at non-overlapping locus
    CONFLICTING_FINDING = "CONFLICTING_FINDING"     # Mutually exclusive calls or positive vs negative
    UNRESOLVED_RELATIONSHIP = "UNRESOLVED_RELATIONSHIP" # Overlapping signal where link is unresolved


# Alias for concise reference
RelationType = CrossResourceRelationship


class ConcordanceState(str, Enum):
    """
    Multi-factor deterministic concordance and evidence-support states.
    """
    HIGH_CONCORDANCE = "HIGH_CONCORDANCE"           # Multiple independent applicable sources agree
    MODERATE_CONCORDANCE = "MODERATE_CONCORDANCE"   # Partial family-level agreement across resources
    LOW_CONCORDANCE = "LOW_CONCORDANCE"             # Weak or partial evidence
    CONFLICTING_EVIDENCE = "CONFLICTING_EVIDENCE"   # Direct positive vs negative contradiction

    # Explicit independent database support categories
    SINGLE_SOURCE_SUPPORT = "SINGLE_SOURCE_SUPPORT"
    SINGLE_SOURCE_FULL_LENGTH = "SINGLE_SOURCE_FULL_LENGTH"
    SINGLE_SOURCE_PARTIAL = "SINGLE_SOURCE_PARTIAL"
    MULTI_RESOURCE_SUPPORT = "MULTI_RESOURCE_SUPPORT"
    DISCREPANCY_REQUIRES_REVIEW = "DISCREPANCY_REQUIRES_REVIEW"
    INSUFFICIENT_EVIDENCE = "INSUFFICIENT_EVIDENCE"
    NO_DETECTION_REPORTED = "NO_DETECTION_REPORTED"

    # Aliases for brevity in testing and reporting
    HIGH = "HIGH_CONCORDANCE"
    MODERATE = "MODERATE_CONCORDANCE"
    LOW = "LOW_CONCORDANCE"
    CONFLICTING = "CONFLICTING_EVIDENCE"


class ResourceExecutionStatus(str, Enum):
    """Granular execution outcome for each AMR database/resource."""
    COMPLETED_WITH_HITS = "COMPLETED_WITH_HITS"
    COMPLETED_NO_HITS = "COMPLETED_NO_HITS"
    FAILED = "FAILED"
    UNAVAILABLE = "UNAVAILABLE"
    NOT_SELECTED = "NOT_SELECTED"
    NOT_APPLICABLE = "NOT_APPLICABLE"


class EvidenceSupportState(str, Enum):
    """Explicit database-support classification (kept distinct from prediction confidence)."""
    SINGLE_SOURCE_SUPPORT = "SINGLE_SOURCE_SUPPORT"
    MULTI_RESOURCE_SUPPORT = "MULTI_RESOURCE_SUPPORT"
    DISCREPANCY_REQUIRES_REVIEW = "DISCREPANCY_REQUIRES_REVIEW"
    NO_DETECTION_REPORTED = "NO_DETECTION_REPORTED"


class MutationState(str, Enum):
    """
    6-state mutation taxonomy across analytical levels.
    """
    KNOWN_AMR_ASSOCIATED = "KNOWN_AMR_ASSOCIATED"   # Documented AMR association in verified source
    DETECTED_UNASSOCIATED = "DETECTED_UNASSOCIATED" # Variant detected without known AMR association
    SCREENED_NOT_DETECTED = "SCREENED_NOT_DETECTED" # Panel evaluated; wild-type confirmed
    NOT_SCREENED = "NOT_SCREENED"                   # Target not included in active panel
    UNSUPPORTED = "UNSUPPORTED"                     # Organism/gene not supported for mutation screening
    AMBIGUOUS = "AMBIGUOUS"                         # Ambiguous base call or partial read


class StructureType(str, Enum):
    """
    4-tier structural mapping hierarchy.
    """
    EXPERIMENTAL_STRUCTURE = "EXPERIMENTAL_STRUCTURE" # Tier 1: RCSB PDB experimental structure
    TRUSTED_COMPUTED_MODEL = "TRUSTED_COMPUTED_MODEL" # Tier 2: AlphaFold DB computed structure
    TRUSTED_HOMOLOGY_MODEL = "TRUSTED_HOMOLOGY_MODEL" # Tier 3: SWISS-MODEL Repository homology model
    ON_DEMAND_MODEL = "ON_DEMAND_MODEL"               # Tier 4: On-demand generated structure
    NO_SUITABLE_STRUCTURE = "NO_SUITABLE_STRUCTURE"   # Graceful fallback


class ResourceRole(str, Enum):
    ANALYSIS_ENGINE = "ANALYSIS_ENGINE"
    REFERENCE_DATABASE = "REFERENCE_DATABASE"
    MUTATION_RESOURCE = "MUTATION_RESOURCE"
    SURVEILLANCE_DATASET = "SURVEILLANCE_DATASET"
    GENOMIC_CONTEXT_RESOURCE = "GENOMIC_CONTEXT_RESOURCE"
    STRUCTURAL_RESOURCE = "STRUCTURAL_RESOURCE"


class ResourceState(str, Enum):
    AVAILABLE = "AVAILABLE"
    UNAVAILABLE = "UNAVAILABLE"
    MISCONFIGURED = "MISCONFIGURED"
    UNSUPPORTED = "UNSUPPORTED"
    RATE_LIMITED = "RATE_LIMITED"
    TIMEOUT = "TIMEOUT"
    FAILED = "FAILED"
    PARTIAL = "PARTIAL"
    COMPLETED = "COMPLETED"
    RUNNING = "RUNNING"


# ==========================================
# Provenance & Input Contracts
# ==========================================

class AMRProvenance(BaseModel):
    source_resource: str = Field(..., description="Unique resource identifier e.g. amrfinderplus, card_rgi")
    engine: str = Field(..., description="Engine binary or API name")
    engine_version: str = Field(default="UNAVAILABLE", description="Reported engine version")
    database: str = Field(default="UNAVAILABLE", description="Database name or accession")
    database_version: str = Field(default="UNAVAILABLE", description="Database schema/release version")
    release_date: str = Field(default="UNAVAILABLE", description="Database release timestamp")
    execution_mode: str = Field(default="local_cli", description="local_cli, remote_api, or reference_db")
    command_or_endpoint: Optional[str] = Field(default=None, description="Executed CLI command or API URL")
    parameters: Dict[str, Any] = Field(default_factory=dict, description="Execution parameters passed")
    timestamp: datetime = Field(default_factory=_utcnow, description="UTC execution timestamp")


class AMRInput(BaseModel):
    sample_id: Optional[str] = Field(None, description="Sample or isolate identifier")
    sequence_id: str = Field(..., description="Sequence database identifier")
    sequence_hash: str = Field(..., description="Cryptographic SHA-256 hash of sequence")
    contig: Optional[str] = Field(None, description="Contig identifier if part of an assembly")
    input_type: str = Field(..., description="E.g., nucleotide_fasta, protein_fasta, nucleotide_raw")


# ==========================================
# Biological Entity Models
# ==========================================

class AMRDetection(BaseModel):
    determinant_type: str = Field(default="NOT_PROVIDED", description="GENE, POINT_MUTATION, EFFLUX, etc.")
    gene: str = Field(default="NOT_PROVIDED", description="Standardized gene symbol")
    family: str = Field(default="NOT_PROVIDED", description="Gene family or group")
    allele: str = Field(default="NOT_PROVIDED", description="Specific allele designator if resolved")
    reference_id: str = Field(default="NOT_PROVIDED", description="NCBI accession, ARO ID, or RefSeq")
    reference_accession: Optional[str] = None
    protein: str = Field(default="NOT_PROVIDED", description="Protein identifier")
    query_length: Optional[int] = None
    reference_length: Optional[int] = None
    identity: Optional[float] = None
    coverage: Optional[float] = None
    query_coverage: Optional[float] = None
    reference_coverage: Optional[float] = None
    alignment_length: Optional[int] = None
    mismatches: Optional[int] = None
    gaps: Optional[int] = None
    score: Optional[float] = None
    e_value: Optional[float] = None
    orientation: str = Field(default="NOT_ASSESSED")
    partial_full_state: str = Field(default="NOT_ASSESSED")
    detection_method: Optional[str] = Field(default=None, description="Engine alignment/search method e.g. EXACTX, ALLELEX, BLASTX")
    coordinates: Optional[str] = None
    subject_start: Optional[int] = None
    subject_end: Optional[int] = None
    hsp_count: int = 1
    hsp_records: List[Dict[str, Any]] = Field(default_factory=list)
    confidence_tier: Optional[str] = "TIER_A"
    confidence_reason: Optional[str] = None
    completeness_state: Optional[str] = None
    identification_level: Optional[str] = None
    biological_role: Optional[str] = None
    resistance_category: Optional[str] = None
    requires_snp_confirmation: bool = False
    snp_confirmation_status: Optional[str] = "NOT_REQUIRED"
    is_primary_resistance_determinant: bool = True


class AMRResistance(BaseModel):
    mechanism: str = Field(default="NOT_PROVIDED", description="Biochemical resistance mechanism")
    antimicrobial_class: List[str] = Field(default_factory=list, description="Target antimicrobial classes")
    antibiotic_classes: List[str] = Field(default_factory=list, description="Strictly antibiotic classes")
    biocide_classes: List[str] = Field(default_factory=list, description="Biocide / disinfectant classes")
    heavy_metal_classes: List[str] = Field(default_factory=list, description="Heavy metal resistance classes")
    antimicrobial_compound: List[str] = Field(default_factory=list, description="Specific drugs")
    predicted_phenotypes: List[str] = Field(default_factory=list, description="Curated phenotype associations")
    ontology_ids: List[str] = Field(default_factory=list, description="ARO, NCBITaxon, or ontology IDs")
    resistance_category: Optional[str] = None
    biological_role: Optional[str] = None


class AMRMutation(BaseModel):
    target: str = Field(default="NOT_PROVIDED", description="Target protein or gene e.g. GyrA, rpoB")
    genomic_position: Optional[int] = None
    nucleotide_ref: Optional[str] = None
    nucleotide_alt: Optional[str] = None
    codon_ref: Optional[str] = None
    codon_alt: Optional[str] = None
    protein_position: Optional[int] = None
    amino_acid_ref: Optional[str] = None
    amino_acid_alt: Optional[str] = None
    mutation_notation: str = Field(default="NOT_PROVIDED", description="Standard notation e.g. S83L")
    mutation_type: str = Field(default="NOT_PROVIDED", description="SUBSTITUTION, INSERTION, DELETION")
    amr_association: str = Field(default="NOT_PROVIDED")
    screening_state: MutationState = MutationState.NOT_SCREENED
    disclaimer: str = Field(default="Purely genotypic observation; does not guarantee clinical resistance.")


class AMRGenomicContext(BaseModel):
    contig: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    strand: Optional[str] = None
    feature_id: Optional[str] = None
    neighboring_features: List[str] = Field(default_factory=list)
    distances: Dict[str, int] = Field(default_factory=dict)
    orientation: str = Field(default="NOT_ASSESSED")
    nearby_amr_determinants: List[str] = Field(default_factory=list)
    supported_plasmid_context: bool = False
    supported_mobile_element_context: bool = False
    context_assessment_status: str = Field(default="NOT_ASSESSED")
    integron_context_marker: Optional[str] = None
    integrity_notice: str = Field(
        default="Physical spatial proximity only; horizontal transfer is not inferred without verified MGE markers."
    )


class AMRStructural(BaseModel):
    structure_id: Optional[str] = None
    source: str = Field(default="NOT_PROVIDED")
    state: StructureType = StructureType.NO_SUITABLE_STRUCTURE
    chain: Optional[str] = None
    mapping: Optional[str] = None
    coverage: Optional[float] = None
    identity: Optional[float] = None
    resolution: Optional[float] = None
    experimental_method: Optional[str] = None
    template: Optional[str] = None
    quality_metrics: Dict[str, Any] = Field(default_factory=dict)
    mutation_mapping: Dict[str, Any] = Field(default_factory=dict)


# ==========================================
# Evidence Hierarchy Objects
# ==========================================

class RawSourceObservation(BaseModel):
    """
    Layer 1: Unaltered, byte-for-byte output from external analytical engines.
    """
    observation_id: str
    resource: str
    raw_data: Dict[str, Any] = Field(description="Exact JSON/TSV record from the tool")
    raw_payload: Optional[str] = Field(default=None, description="Raw stdout/stderr or response text")
    provenance: AMRProvenance
    status: SourceEvidenceStatus


class NormalizedSourceEvidence(BaseModel):
    """
    Layer 2: Standardized representation across resources without biological hardcoding.
    """
    evidence_id: str
    raw_observation_id: str
    input: AMRInput
    detection: AMRDetection
    resistance: AMRResistance
    mutation: Optional[AMRMutation] = None
    context: Optional[AMRGenomicContext] = None
    structure: Optional[AMRStructural] = None
    provenance: AMRProvenance
    status: SourceEvidenceStatus


class LocusSummary(BaseModel):
    """Deduplicated genomic locus summary aggregating overlapping reference matches."""
    raw_reference_match_count: int = 1
    unique_reference_entry_count: int = 1
    contig: Optional[str] = None
    query_start: Optional[int] = None
    query_end: Optional[int] = None
    strand: Optional[str] = None
    gene_family: Optional[str] = None
    resolved_allele: Optional[str] = None
    best_identity: Optional[float] = None
    best_query_coverage: Optional[float] = None
    best_reference_coverage: Optional[float] = None
    alignment_length: Optional[int] = None
    mismatches: Optional[int] = None
    gaps: Optional[int] = None
    evalue: Optional[float] = None
    bitscore: Optional[float] = None
    representative_accession: Optional[str] = None
    alternative_reference_ids: List[str] = Field(default_factory=list)
    source_database: Optional[str] = None
    source_database_version: Optional[str] = None
    resource_evidence_counts: Dict[str, int] = Field(default_factory=dict)
    database_annotations: Dict[str, Dict[str, Any]] = Field(default_factory=dict)
    exact_gene_agreement: Optional[bool] = None
    canonical_gene_agreement: Optional[bool] = None
    exact_allele_agreement: Optional[bool] = None
    agreement_level: Optional[str] = None
    agreement_summary: Optional[str] = None
    source_allele_annotations: Dict[str, str] = Field(default_factory=dict)
    confidence_tier: Optional[str] = "TIER_A"
    confidence_reason: Optional[str] = None
    completeness_state: Optional[str] = None
    identification_level: Optional[str] = None
    biological_role: Optional[str] = None
    resistance_category: Optional[str] = None
    requires_snp_confirmation: bool = False
    snp_confirmation_status: Optional[str] = "NOT_REQUIRED"
    is_primary_resistance_determinant: bool = True
    approved_aliases: List[str] = Field(default_factory=list)
    hsp_count: int = 1
    individual_hsp_evidence: List[Dict[str, Any]] = Field(default_factory=list)
    relevant_limitations: List[str] = Field(default_factory=list)


class ReconciledFinding(BaseModel):
    """
    Layer 3: Cross-resource reconciled finding synthesizing multi-engine evidence.
    """
    finding_id: str
    primary_determinant: str
    canonical_determinant: Optional[str] = None
    original_resource_names: Dict[str, str] = Field(default_factory=dict)
    approved_aliases: List[str] = Field(default_factory=list)
    gene_family: Optional[str] = None
    allele: Optional[str] = None
    biological_role: Optional[str] = None
    resistance_category: Optional[str] = None
    confidence_tier: Optional[str] = "TIER_A"
    confidence_reason: Optional[str] = None
    completeness_state: Optional[str] = None
    identification_level: Optional[str] = None
    requires_snp_confirmation: bool = False
    snp_confirmation_status: Optional[str] = "NOT_REQUIRED"
    is_primary_resistance_determinant: bool = True
    alternative_labels: List[Dict[str, Any]] = Field(
        default_factory=list,
        description="Overlapping single-source or lower-scoring cross-hit labels consolidated onto this physical locus with reason codes.",
    )
    relevant_limitations: List[str] = Field(default_factory=list)
    concordance: ConcordanceState
    evidence_support: Optional[str] = None
    supporting_resources: List[str] = Field(default_factory=list)
    supporting_resource_count: int = 0
    normalized_evidence_ids: List[str] = Field(default_factory=list)
    relationships: Dict[str, CrossResourceRelationship] = Field(default_factory=dict)
    reconciled_resistance: AMRResistance
    reconciled_mutations: List[AMRMutation] = Field(default_factory=list)
    genomic_locus: Optional[AMRGenomicContext] = None
    structural: Optional[AMRStructural] = None
    locus_summary: Optional[LocusSummary] = None


class ResourceExecutionOutcome(BaseModel):
    """Explicit execution outcome for a resource (distinguishes no-hit from failure/unavailable)."""
    resource: str
    execution_status: ResourceExecutionStatus
    preflight_state: Optional[str] = None
    software_version: str = "UNAVAILABLE"
    database_version: str = "UNAVAILABLE"
    database_release_date: Optional[str] = None
    database_fingerprint: Optional[str] = None
    raw_observation_count: int = 0
    positive_hit_count: int = 0
    qualifying_hit_count: int = 0
    retained_tier_c_count: int = 0
    status_message: str = ""
    error_detail: Optional[str] = None
    applied_thresholds: Dict[str, Any] = Field(default_factory=dict)


class DatabaseComparisonRecord(BaseModel):
    """Standardized per-database comparison summary across all selected/applicable AMR resources."""
    resource: str
    execution_status: ResourceExecutionStatus
    preflight_state: Optional[str] = None
    software_version: str = "UNAVAILABLE"
    database_version: str = "UNAVAILABLE"
    database_release_date: Optional[str] = None
    database_fingerprint: Optional[str] = None
    raw_observation_count: int = 0
    positive_hit_count: int = 0
    qualifying_hit_count: int = 0
    retained_tier_c_count: int = 0
    deduplicated_locus_count: int = 0
    reconciled_locus_count: int = 0
    unique_determinant_count: int = 0
    canonical_determinant_count: int = 0
    reported_gene_families: List[str] = Field(default_factory=list)
    best_relevant_alignment: Optional[Dict[str, Any]] = None
    identity_percent: Optional[float] = None
    query_coverage_percent: Optional[float] = None
    reference_coverage_percent: Optional[float] = None
    relevant_mutations: List[str] = Field(default_factory=list)
    antimicrobial_classes: List[str] = Field(default_factory=list)
    supporting_finding_ids: List[str] = Field(default_factory=list)
    status_reason: str = ""
    applied_thresholds: Dict[str, Any] = Field(default_factory=dict)


class AuthoritativeAnalysisSummary(BaseModel):
    """Single source of truth for all AMR analysis counters across manifest, overview, JSON, CSV, TSV, and PDF."""
    total_raw_observations: int = 0
    total_positive_raw_hits: int = 0
    total_normalized_positive_evidence: int = 0
    total_non_detection_resource_outcomes: int = 0
    total_deduplicated_loci: int = 0
    total_unique_candidate_determinants: int = 0
    total_reconciled_findings: int = 0
    total_primary_antibiotic_determinants: int = 0
    total_biocide_determinants: int = 0
    total_heavy_metal_determinants: int = 0
    total_regulator_determinants: int = 0
    total_snp_confirmation_required: int = 0
    total_retained_tier_c_fragments: int = 0
    supporting_databases_per_finding: Dict[str, int] = Field(default_factory=dict)


class AnalysisManifest(BaseModel):
    """
    Complete execution and lifecycle manifest for an AMR run.
    """
    analysis_id: str
    input_id: str = "input_unassigned"
    input_hash: str = "hash_unassigned"
    input_sequence_length: Optional[int] = None
    input_contigs: List[str] = Field(default_factory=list)
    contig_lengths: Dict[str, int] = Field(default_factory=dict)
    input_alphabet: Optional[str] = None
    organism: Optional[str] = None
    fasta_retained: bool = False
    selected_resources: List[str] = Field(default_factory=list)
    applicable_resources: List[str] = Field(default_factory=list)
    completed_resources: List[str] = Field(default_factory=list)
    unavailable_resources: List[str] = Field(default_factory=list)
    failed_resources: List[str] = Field(default_factory=list)
    active_resources: List[str] = Field(default_factory=list)
    resource_versions: Dict[str, str] = Field(default_factory=dict)
    engine_versions: Dict[str, str] = Field(default_factory=dict)
    parameters: Dict[str, Any] = Field(default_factory=dict)
    mutation_screen_status: str = "NOT_RUN"
    mutation_screen_details: Dict[str, Any] = Field(default_factory=dict)
    retained_partial_or_tier_c_findings: List[Dict[str, Any]] = Field(default_factory=list)
    timestamp_start: datetime = Field(default_factory=_utcnow)
    timestamp_end: Optional[datetime] = None
    final_status: ResourceState = ResourceState.AVAILABLE
    raw_observation_count: int = 0
    normalized_evidence_count: int = 0
    reconciled_finding_count: int = 0
    authoritative_summary: Optional[AuthoritativeAnalysisSummary] = None
    resource_outcomes: List[ResourceExecutionOutcome] = Field(default_factory=list)
    database_comparison: List[DatabaseComparisonRecord] = Field(default_factory=list)


# ==========================================
# API Request & Response Schemas
# ==========================================

_UNSAFE_PARAM_CHARS = set(";$`\n\r\"'|&><\\")


class AMRAnalysisParameters(BaseModel):
    """Strict, allowlisted execution parameters for AMR analysis (rejects unknown keys and path overrides)."""

    model_config = ConfigDict(extra="forbid")

    organism: Optional[str] = Field(default=None, max_length=80)
    species: Optional[str] = Field(default=None, max_length=80)
    evalue: Optional[float] = Field(default=None, gt=0.0, le=10.0)
    identity_min: Optional[float] = Field(default=None, ge=0.0, le=100.0)
    ident_min: Optional[float] = Field(default=None, ge=0.0, le=100.0)
    coverage_min: Optional[float] = Field(default=None, ge=0.0, le=100.0)
    min_cov: Optional[float] = Field(default=None, ge=0.0, le=100.0)
    threshold: Optional[float] = Field(default=None, ge=0.0, le=100.0)
    threads: Optional[int] = Field(default=None, ge=1, le=32)
    timeout_seconds: Optional[float] = Field(default=None, ge=5.0, le=300.0)
    plus: Optional[bool] = None
    include_loose: Optional[bool] = None
    include_nudge: Optional[bool] = None
    low_quality: Optional[bool] = None

    @field_validator("organism", "species")
    @classmethod
    def validate_safe_organism_name(cls, v: Optional[str]) -> Optional[str]:
        if v is None:
            return None
        cleaned = v.strip()
        if not cleaned:
            return None
        if any(ch in _UNSAFE_PARAM_CHARS for ch in cleaned) or ".." in cleaned:
            raise ValueError("Organism/species parameter contains disallowed shell or path characters.")
        import re as _re
        if not _re.fullmatch(r"[A-Za-z][A-Za-z0-9 ._/-]{0,79}", cleaned):
            raise ValueError("Organism/species parameter must be a valid taxonomic name.")
        return cleaned


class AMRAnalysisRequest(BaseModel):
    sequence: str = Field(default="", description="Nucleotide or protein sequence string or FASTA")
    sequence_id: Optional[str] = Field(None, description="Optional existing sequence database UUID")
    input_type: Optional[str] = Field("nucleotide_fasta", description="Input type: nucleotide_fasta, protein_fasta, etc.")
    contig: Optional[str] = Field("contig_1", description="Contig identifier")
    requested_resources: Optional[List[str]] = Field(None, description="Specific resource IDs to run")
    parameters: Optional[Dict[str, Any]] = Field(default_factory=dict, description="Execution parameters")

    @field_validator("parameters", mode="before")
    @classmethod
    def validate_strict_parameters(cls, v: Any) -> Dict[str, Any]:
        if v is None:
            return {}
        if not isinstance(v, dict):
            raise ValueError("parameters must be a JSON object.")
        parsed = AMRAnalysisParameters.model_validate(v)
        return parsed.model_dump(exclude_none=True)

    @model_validator(mode="before")
    @classmethod
    def resolve_sequence_field(cls, values: Any) -> Any:
        if isinstance(values, dict):
            if not values.get("sequence") and values.get("sequence_content"):
                values["sequence"] = values["sequence_content"]
            elif not values.get("sequence_content") and values.get("sequence"):
                values["sequence_content"] = values["sequence"]
            if not values.get("requested_resources") and values.get("selected_resources"):
                values["requested_resources"] = values["selected_resources"]
        return values


class AMRAnalysisResponse(BaseModel):
    analysis_id: str
    manifest: AnalysisManifest
    database_comparison: List[DatabaseComparisonRecord] = Field(default_factory=list)
    raw_observations: List[RawSourceObservation]
    normalized_evidence: List[NormalizedSourceEvidence]
    reconciled_findings: List[ReconciledFinding]
    interpretation: Optional[Dict[str, Any]] = None
    disclaimers: List[str] = Field(
        default_factory=lambda: [
            "Research Use Only. Computational AMR prediction does not replace in vitro antimicrobial susceptibility testing (AST).",
            "Genotypic determinant detection does not guarantee clinical expression or phenotypic resistance."
        ]
    )


class AMRAnalysisResult(BaseModel):
    manifest: AnalysisManifest
    database_comparison: List[DatabaseComparisonRecord] = Field(default_factory=list)
    raw_observations: List[RawSourceObservation]
    normalized_evidence: List[NormalizedSourceEvidence]
    reconciled_findings: List[ReconciledFinding]
    interpretation: Optional[Dict[str, Any]] = None
    disclaimers: List[str] = Field(
        default_factory=lambda: [
            "Research Use Only. Computational AMR prediction does not replace in vitro antimicrobial susceptibility testing (AST).",
            "Genotypic determinant detection does not guarantee clinical expression or phenotypic resistance."
        ]
    )


class ResourceCapabilitySchema(BaseModel):
    resource_id: str
    display_name: str
    role: ResourceRole
    supported_input_types: List[str]
    state: ResourceState
    version_engine: str = "UNAVAILABLE"
    version_database: str = "UNAVAILABLE"
    capabilities: List[str] = Field(default_factory=list)
    description: str = ""
    is_live_verified: bool = False


class AMRStatusResponse(BaseModel):
    capabilities: List[ResourceCapabilitySchema]
    environment: Dict[str, Any]
    timestamp: datetime = Field(default_factory=_utcnow)


class AMRComparisonRequest(BaseModel):
    analysis_ids: Optional[List[str]] = Field(default=None, description="List of completed analysis_ids to compare")
    sequences: Optional[List[AMRAnalysisRequest]] = Field(default=None, description="List of sequence inputs to analyze and compare")


class AMRComparisonResponse(BaseModel):
    comparison_id: str
    sample_ids: List[str]
    presence_absence_matrix: Dict[str, Dict[str, Any]]
    mutation_matrix: Dict[str, Dict[str, Any]] = Field(default_factory=dict)
    pairwise_similarity: Dict[str, Dict[str, float]] = Field(default_factory=dict)
    core_determinants: List[str] = Field(default_factory=list)
    accessory_determinants: List[str] = Field(default_factory=list)
    unique_determinants: Dict[str, List[str]] = Field(default_factory=dict)
    drug_class_burden: Dict[str, Dict[str, int]] = Field(default_factory=dict)
    disclaimers: List[str] = Field(
        default_factory=lambda: [
            "Research Use Only. Multi-sample comparative analysis represents computational genotypic profiling.",
            "Presence of resistance determinants does not guarantee clinical expression or phenotypic resistance."
        ]
    )
    timestamp: datetime = Field(default_factory=_utcnow)


# ==========================================
# Interpretation & Export Models
# ==========================================

class SimpleModeFindingSummary(BaseModel):
    determinant: str
    drug_classes: List[str] = Field(default_factory=list)
    mechanism: str = "NOT_PROVIDED"
    concordance: str


class SimpleModeInterpretation(BaseModel):
    headline_summary: str
    drug_classes_associated: List[str] = Field(default_factory=list)
    total_determinants: int
    mdr_potential_note: Optional[str] = None
    mutation_screening_status: Optional[str] = None
    mutation_screening_summary: Optional[str] = None
    key_findings: List[SimpleModeFindingSummary] = Field(default_factory=list)
    narrative: str


class AdvancedModeDeterminantDetail(BaseModel):
    finding_id: str
    determinant: str
    gene_family: Optional[str] = None
    concordance: str
    contributing_resources: List[str] = Field(default_factory=list)
    evidence_count: int
    relationships: Dict[str, str] = Field(default_factory=dict)
    metrics: Dict[str, Any] = Field(default_factory=dict)
    coordinates: Optional[str] = None


class AdvancedModeInterpretation(BaseModel):
    determinants_breakdown: List[AdvancedModeDeterminantDetail] = Field(default_factory=list)
    mutations_breakdown: List[Dict[str, Any]] = Field(default_factory=list)
    mutation_screening_status: Optional[str] = None
    mutation_screening_summary: Optional[str] = None
    genomic_context_summary: List[Dict[str, Any]] = Field(default_factory=list)
    structural_summary: List[Dict[str, Any]] = Field(default_factory=list)
    discrepancy_analysis: List[str] = Field(default_factory=list)
    provenance_summary: Dict[str, Any] = Field(default_factory=dict)


class ScientificInterpretation(BaseModel):
    simple_mode: SimpleModeInterpretation
    advanced_mode: AdvancedModeInterpretation
    disclaimers: List[str] = Field(
        default_factory=lambda: [
            "Research Use Only. Not for diagnostic or clinical decision-making.",
            "Computational genotypic AMR prediction does not guarantee clinical expression or in vitro phenotypic antimicrobial susceptibility.",
            "Absence of detected resistance determinants does not ensure antimicrobial susceptibility."
        ]
    )
    timestamp: datetime = Field(default_factory=_utcnow)
