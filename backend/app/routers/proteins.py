"""
Protein Analysis API router — physicochemical property calculation, pairwise comparison,
bounded batch analysis, and direct ORF-to-protein workflow integration.
"""

from __future__ import annotations

import asyncio
import uuid
from typing import Optional, Any

from fastapi import APIRouter, Depends, HTTPException
from pydantic import BaseModel, Field
from sqlalchemy.ext.asyncio import AsyncSession

from app.database import get_db
from app.models import Protein, ProteinAnalysis, ORFCandidate, Translation
from app.bio.protein import (
    validate_protein_sequence,
    compute_protein_properties,
    compute_advanced_protein_properties,
)
from app.bio.protein_comparison import (
    compare_proteins,
    ProteinComparisonResult,
)
from app.bio.protein_batch import (
    process_protein_batch,
    parse_protein_multi_fasta,
    BatchProteinInput,
    BatchAnalysisResponse,
)
from app.config import get_settings
import Bio

router = APIRouter(prefix="/proteins", tags=["proteins"])
settings = get_settings()


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  Baseline & Advanced Common Schemas                                         ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

class ProteinAnalyzeRequest(BaseModel):
    sequence: str = Field(..., description="Amino acid sequence (FASTA or raw)")
    orf_candidate_id: Optional[str] = Field(None, description="ORF candidate ID for provenance tracking")
    label: Optional[str] = Field(None, max_length=255, description="Optional user label")
    hydrophobicity_window: int = Field(default=9, ge=3, le=51)


class HydrophobicityPoint(BaseModel):
    position: int
    value: float


class SecondaryStructure(BaseModel):
    helix: float
    sheet: float
    coil: float
    note: str


class ProteinAnalyzeResponse(BaseModel):
    analysis_id: str
    protein_id: str
    # Validation
    is_valid: bool
    warnings: list[str]
    errors: list[str]
    # Core properties
    length: Optional[int]
    molecular_weight: Optional[float]
    molecular_weight_note: Optional[str]
    theoretical_pi: Optional[float]
    pi_note: Optional[str]
    # Stability
    instability_index: Optional[float]
    instability_index_note: Optional[str]
    instability_class: Optional[str]
    # Hydrophobicity
    gravy: Optional[float]
    gravy_note: Optional[str]
    # Additional
    aliphatic_index: Optional[float]
    aliphatic_index_note: Optional[str]
    aromaticity: Optional[float]
    extinction_coefficient_reduced: Optional[float]
    extinction_coefficient_oxidized: Optional[float]
    extinction_coefficient_note: Optional[str]
    charge_at_ph7: Optional[float]
    charge_note: Optional[str]
    # Composition
    amino_acid_counts: Optional[dict[str, int]]
    amino_acid_percentages: Optional[dict[str, float]]
    # Secondary structure
    secondary_structure: Optional[SecondaryStructure]
    # Hydrophobicity profile
    hydrophobicity_profile: Optional[list[HydrophobicityPoint]]
    # Provenance
    source_orf_id: Optional[str]
    label: Optional[str]


class AdvancedProteinRequest(BaseModel):
    sequence: str = Field(..., description="Amino acid sequence (FASTA or raw)")
    orf_candidate_id: Optional[str] = Field(None, description="ORF candidate ID for provenance")
    label: Optional[str] = Field(None, max_length=255)
    hydrophobicity_window: int = Field(default=9, ge=3, le=51)
    # Advanced-specific parameters
    ph_min: float = Field(default=0.0, ge=0.0, le=14.0, description="Minimum pH for titration")
    ph_max: float = Field(default=14.0, ge=0.0, le=14.0, description="Maximum pH for titration")
    ph_step: float = Field(default=0.5, gt=0.0, le=2.0, description="pH step for titration")
    segment_threshold: float = Field(default=0.0, description="Hydrophobicity score threshold for segment detection")
    min_segment_length: int = Field(default=5, ge=1, le=100)
    moment_window: int = Field(default=11, ge=3, le=51)


class ChargeAtPHSchema(BaseModel):
    ph: float
    charge: float


class ChargeVsPHSchema(BaseModel):
    points: list[ChargeAtPHSchema]
    isoelectric_point: float
    note: str


class GroupedCompositionSchema(BaseModel):
    groups: dict[str, dict]
    note: str


class SequenceComplexitySchema(BaseModel):
    shannon_entropy: float
    normalized_entropy: float
    residue_diversity: int
    max_possible_diversity: int
    dominant_residue: str
    dominant_fraction: float
    note: str


class HydrophobicityStatsSchema(BaseModel):
    scale_name: str
    scale_property: Optional[str] = None
    direction: Optional[str] = None
    unit: Optional[str] = None
    citation: Optional[str] = None
    mean: float
    minimum: float
    maximum: float
    std_dev: float
    hydrophobic_fraction: float
    high_hydrophobicity_segments: list[dict]
    note: str


class HydrophobicMomentSchema(BaseModel):
    window_size: int
    angular_periodicity_deg: float
    structural_context: str
    mean_moment: float
    max_moment: float
    max_moment_position: int
    profile: list[HydrophobicityPoint]
    note: str


class MultiScaleProfileSchema(BaseModel):
    scale_name: str
    scale_property: Optional[str] = None
    direction: Optional[str] = None
    unit: Optional[str] = None
    citation: Optional[str] = None
    points: list[HydrophobicityPoint]


class AdvancedProteinResponse(BaseModel):
    analysis_id: str
    protein_id: str
    is_valid: bool
    warnings: list[str]
    errors: list[str]
    # Baseline properties
    length: Optional[int] = None
    molecular_weight: Optional[float] = None
    molecular_weight_note: Optional[str] = None
    theoretical_pi: Optional[float] = None
    pi_note: Optional[str] = None
    instability_index: Optional[float] = None
    instability_index_note: Optional[str] = None
    instability_class: Optional[str] = None
    gravy: Optional[float] = None
    gravy_note: Optional[str] = None
    aliphatic_index: Optional[float] = None
    aliphatic_index_note: Optional[str] = None
    aromaticity: Optional[float] = None
    extinction_coefficient_reduced: Optional[float] = None
    extinction_coefficient_oxidized: Optional[float] = None
    extinction_coefficient_note: Optional[str] = None
    charge_at_ph7: Optional[float] = None
    charge_note: Optional[str] = None
    amino_acid_counts: Optional[dict[str, int]] = None
    amino_acid_percentages: Optional[dict[str, float]] = None
    secondary_structure: Optional[SecondaryStructure] = None
    hydrophobicity_profile: Optional[list[HydrophobicityPoint]] = None
    # Advanced properties
    charge_vs_ph: Optional[ChargeVsPHSchema] = None
    grouped_composition: Optional[GroupedCompositionSchema] = None
    sequence_complexity: Optional[SequenceComplexitySchema] = None
    multi_scale_profiles: Optional[list[MultiScaleProfileSchema]] = None
    hydrophobicity_stats: Optional[list[HydrophobicityStatsSchema]] = None
    hydrophobic_moments: Optional[list[HydrophobicMomentSchema]] = None
    # Provenance
    source_orf_id: Optional[str] = None
    label: Optional[str] = None


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  Pairwise Comparison Schemas (Phase 2)                                      ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

class ProteinCompareRequest(BaseModel):
    sequence_a: str = Field(..., description="First protein sequence (raw or FASTA)")
    sequence_b: str = Field(..., description="Second protein sequence (raw or FASTA)")
    label_a: Optional[str] = Field("Protein A", max_length=255)
    label_b: Optional[str] = Field("Protein B", max_length=255)
    hydrophobicity_window: int = Field(default=9, ge=3, le=51)
    ph_min: float = Field(default=0.0, ge=0.0, le=14.0)
    ph_max: float = Field(default=14.0, ge=0.0, le=14.0)
    ph_step: float = Field(default=0.5, gt=0.0, le=2.0)
    segment_threshold: float = Field(default=0.0)
    min_segment_length: int = Field(default=5, ge=1, le=100)
    moment_window: int = Field(default=11, ge=3, le=51)


class ScalarComparisonSchema(BaseModel):
    name: str
    property_key: str
    unit: Optional[str]
    value_a: float | int
    value_b: float | int
    delta: float
    abs_delta: float
    percent_difference: Optional[float]
    relative_change_percent: Optional[float]
    interpretation_note: str


class AminoAcidDeltaSchema(BaseModel):
    amino_acid: str
    count_a: int
    count_b: int
    count_delta: int
    percent_a: float
    percent_b: float
    percent_delta: float


class GroupedCompositionDeltaSchema(BaseModel):
    group_key: str
    name: str
    description: str
    residues: list[str]
    count_a: int
    count_b: int
    count_delta: int
    percent_a: float
    percent_b: float
    percent_delta: float


class HydropathyScaleComparisonSchema(BaseModel):
    scale_name: str
    scale_property: str
    direction: str
    unit: str
    citation: str
    mean_a: float
    mean_b: float
    mean_delta: float
    mean_percent_diff: Optional[float]
    min_a: float
    min_b: float
    max_a: float
    max_b: float
    std_dev_a: float
    std_dev_b: float
    hydrophobic_fraction_a: float
    hydrophobic_fraction_b: float
    hydrophobic_fraction_delta: float


class HydrophobicMomentComparisonSchema(BaseModel):
    structural_context: str
    window_size: int
    angular_periodicity_deg: float
    mean_moment_a: float
    mean_moment_b: float
    mean_moment_delta: float
    max_moment_a: float
    max_moment_b: float
    max_moment_delta: float
    max_moment_pos_a: int
    max_moment_pos_b: int


class SequenceAlignmentSchema(BaseModel):
    alignment_type: str
    alignment_length: int
    identical_count: int
    identity_percent: float
    similar_count: int
    similarity_percent: float
    gap_count: int
    gap_percent: float
    alignment_score: float
    aligned_sequence_a: str
    aligned_sequence_b: str
    alignment_match_line: str
    disclaimer: str


class ProteinCompareResponse(BaseModel):
    is_valid: bool
    warnings: list[str]
    errors: list[str]
    protein_a_label: Optional[str]
    protein_b_label: Optional[str]
    protein_a_length: int
    protein_b_length: int
    scalar_comparisons: dict[str, ScalarComparisonSchema]
    amino_acid_deltas: dict[str, AminoAcidDeltaSchema]
    composition_euclidean_distance: float
    grouped_composition_deltas: dict[str, GroupedCompositionDeltaSchema]
    hydropathy_scale_comparisons: list[HydropathyScaleComparisonSchema]
    hydrophobic_moment_comparisons: list[HydrophobicMomentComparisonSchema]
    alignment: Optional[SequenceAlignmentSchema]
    summary_interpretation: str


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  Batch Processing Schemas (Phase 2)                                         ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

class ProteinBatchItemRequest(BaseModel):
    sequence: str = Field(..., description="Amino acid sequence")
    id: Optional[str] = None
    label: Optional[str] = None


class ProteinBatchRequest(BaseModel):
    sequences: Optional[list[ProteinBatchItemRequest]] = None
    fasta_text: Optional[str] = None
    include_advanced: bool = Field(default=False)
    hydrophobicity_window: int = Field(default=9, ge=3, le=51)
    ph_min: float = Field(default=0.0, ge=0.0, le=14.0)
    ph_max: float = Field(default=14.0, ge=0.0, le=14.0)
    ph_step: float = Field(default=0.5, gt=0.0, le=2.0)
    segment_threshold: float = Field(default=0.0)
    min_segment_length: int = Field(default=5, ge=1, le=100)
    moment_window: int = Field(default=11, ge=3, le=51)


class BatchProteinItemResponse(BaseModel):
    status: str  # "success" or "error"
    sequence: str
    id: Optional[str] = None
    label: Optional[str] = None
    properties: Optional[dict[str, Any]] = None
    advanced_properties: Optional[dict[str, Any]] = None
    error: Optional[str] = None
    warnings: list[str] = []


class ProteinBatchResponse(BaseModel):
    total_submitted: int
    total_successful: int
    total_failed: int
    results: list[BatchProteinItemResponse]
    global_errors: list[str]


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  ORF → Protein Workflow Schemas (Phase 2)                                   ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

class ProteinFromORFRequest(BaseModel):
    include_advanced: bool = Field(default=False)
    label: Optional[str] = Field(None, max_length=255)
    hydrophobicity_window: int = Field(default=9, ge=3, le=51)
    ph_min: float = Field(default=0.0, ge=0.0, le=14.0)
    ph_max: float = Field(default=14.0, ge=0.0, le=14.0)
    ph_step: float = Field(default=0.5, gt=0.0, le=2.0)
    segment_threshold: float = Field(default=0.0)
    min_segment_length: int = Field(default=5, ge=1, le=100)
    moment_window: int = Field(default=11, ge=3, le=51)


class ORFProvenanceMetadata(BaseModel):
    orf_candidate_id: str
    source_sequence_id: str
    translation_id: str
    frame: int
    strand: str
    nt_start: int
    nt_end: int
    nt_length: int
    aa_length: int
    start_codon: Optional[str]
    stop_codon: Optional[str]
    genetic_code_id: Optional[int]
    description: str = "Protein derived from translated ORF candidate"


class ProteinFromORFResponse(BaseModel):
    analysis_id: str
    protein_id: str
    is_valid: bool
    warnings: list[str]
    errors: list[str]
    provenance: ORFProvenanceMetadata
    # Baseline properties
    length: Optional[int] = None
    molecular_weight: Optional[float] = None
    molecular_weight_note: Optional[str] = None
    theoretical_pi: Optional[float] = None
    pi_note: Optional[str] = None
    instability_index: Optional[float] = None
    instability_index_note: Optional[str] = None
    instability_class: Optional[str] = None
    gravy: Optional[float] = None
    gravy_note: Optional[str] = None
    aliphatic_index: Optional[float] = None
    aliphatic_index_note: Optional[str] = None
    aromaticity: Optional[float] = None
    extinction_coefficient_reduced: Optional[float] = None
    extinction_coefficient_oxidized: Optional[float] = None
    extinction_coefficient_note: Optional[str] = None
    charge_at_ph7: Optional[float] = None
    charge_note: Optional[str] = None
    amino_acid_counts: Optional[dict[str, int]] = None
    amino_acid_percentages: Optional[dict[str, float]] = None
    secondary_structure: Optional[SecondaryStructure] = None
    hydrophobicity_profile: Optional[list[HydrophobicityPoint]] = None
    # Advanced properties (present if requested)
    charge_vs_ph: Optional[ChargeVsPHSchema] = None
    grouped_composition: Optional[GroupedCompositionSchema] = None
    sequence_complexity: Optional[SequenceComplexitySchema] = None
    multi_scale_profiles: Optional[list[MultiScaleProfileSchema]] = None
    hydrophobicity_stats: Optional[list[HydrophobicityStatsSchema]] = None
    hydrophobic_moments: Optional[list[HydrophobicMomentSchema]] = None
    label: Optional[str] = None


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  API Endpoints                                                              ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

@router.post("/analyze", response_model=ProteinAnalyzeResponse)
async def analyze_protein(
    request: ProteinAnalyzeRequest,
    db: AsyncSession = Depends(get_db),
) -> ProteinAnalyzeResponse:
    """
    Calculate baseline physicochemical properties for a protein sequence.
    All values are sequence-derived estimates.
    """
    validation = validate_protein_sequence(request.sequence)

    analysis_id = str(uuid.uuid4())
    protein_id = str(uuid.uuid4())

    if not validation.is_valid:
        return ProteinAnalyzeResponse(
            analysis_id=analysis_id,
            protein_id=protein_id,
            is_valid=False,
            warnings=validation.warnings,
            errors=validation.errors,
            length=None, molecular_weight=None, molecular_weight_note=None,
            theoretical_pi=None, pi_note=None,
            instability_index=None, instability_index_note=None, instability_class=None,
            gravy=None, gravy_note=None,
            aliphatic_index=None, aliphatic_index_note=None, aromaticity=None,
            extinction_coefficient_reduced=None, extinction_coefficient_oxidized=None,
            extinction_coefficient_note=None,
            charge_at_ph7=None, charge_note=None,
            amino_acid_counts=None, amino_acid_percentages=None,
            secondary_structure=None, hydrophobicity_profile=None,
            source_orf_id=request.orf_candidate_id, label=request.label,
        )

    if len(validation.clean_sequence) > settings.MAX_PROTEIN_LENGTH:
        raise HTTPException(
            status_code=413,
            detail=f"Protein sequence exceeds maximum of {settings.MAX_PROTEIN_LENGTH:,} residues."
        )

    props = compute_protein_properties(
        validation.clean_sequence,
        hydrophobicity_window=request.hydrophobicity_window,
    )

    # Determine provenance
    source_type = "direct"
    source_orf = None
    if request.orf_candidate_id:
        source_orf = await db.get(ORFCandidate, request.orf_candidate_id)
        source_type = "orf"

    # Persist protein
    protein_obj = Protein(
        id=protein_id,
        clean_sequence=validation.clean_sequence,
        length=props.length,
        source_type=source_type,
        orf_candidate_id=request.orf_candidate_id,
        source_sequence_id=source_orf.sequence_id if source_orf else None,
        source_frame=source_orf.frame if source_orf else None,
        source_strand=source_orf.strand if source_orf else None,
        source_nt_start=source_orf.nt_start if source_orf else None,
        source_nt_end=source_orf.nt_end if source_orf else None,
        label=request.label,
    )
    db.add(protein_obj)

    # Persist analysis
    full_json = {
        "amino_acid_counts": props.amino_acid_composition.counts,
        "amino_acid_percentages": props.amino_acid_composition.percentages,
        "hydrophobicity_profile": [
            {"position": p.position, "value": p.value}
            for p in props.hydrophobicity_profile
        ],
    }

    analysis_obj = ProteinAnalysis(
        id=analysis_id,
        protein_id=protein_id,
        orf_candidate_id=request.orf_candidate_id,
        molecular_weight=props.molecular_weight,
        theoretical_pi=props.theoretical_pi,
        instability_index=props.instability_index,
        instability_class=props.instability_class,
        gravy=props.gravy,
        aliphatic_index=props.aliphatic_index,
        aromaticity=props.aromaticity,
        extinction_coefficient_reduced=props.extinction_coefficient_reduced,
        extinction_coefficient_oxidized=props.extinction_coefficient_oxidized,
        charge_at_ph7=props.charge_at_ph7,
        helix_fraction=props.helix_fraction,
        sheet_fraction=props.sheet_fraction,
        coil_fraction=props.coil_fraction,
        full_result_json=full_json,
        hydrophobicity_window=request.hydrophobicity_window,
        software_version=settings.APP_VERSION,
        biopython_version=Bio.__version__,
    )
    db.add(analysis_obj)

    return ProteinAnalyzeResponse(
        analysis_id=analysis_id,
        protein_id=protein_id,
        is_valid=True,
        warnings=validation.warnings,
        errors=[],
        length=props.length,
        molecular_weight=props.molecular_weight,
        molecular_weight_note=props.molecular_weight_note,
        theoretical_pi=props.theoretical_pi,
        pi_note=props.pi_note,
        instability_index=props.instability_index,
        instability_index_note=props.instability_index_note,
        instability_class=props.instability_class,
        gravy=props.gravy,
        gravy_note=props.gravy_note,
        aliphatic_index=props.aliphatic_index,
        aliphatic_index_note=props.aliphatic_index_note,
        aromaticity=props.aromaticity,
        extinction_coefficient_reduced=props.extinction_coefficient_reduced,
        extinction_coefficient_oxidized=props.extinction_coefficient_oxidized,
        extinction_coefficient_note=props.extinction_coefficient_note,
        charge_at_ph7=props.charge_at_ph7,
        charge_note=props.charge_note,
        amino_acid_counts=props.amino_acid_composition.counts,
        amino_acid_percentages=props.amino_acid_composition.percentages,
        secondary_structure=SecondaryStructure(
            helix=props.helix_fraction,
            sheet=props.sheet_fraction,
            coil=props.coil_fraction,
            note=props.secondary_structure_note,
        ),
        hydrophobicity_profile=[
            HydrophobicityPoint(position=p.position, value=p.value)
            for p in props.hydrophobicity_profile
        ],
        source_orf_id=request.orf_candidate_id,
        label=request.label,
    )


@router.post("/analyze/advanced", response_model=AdvancedProteinResponse)
async def analyze_protein_advanced(
    request: AdvancedProteinRequest,
    db: AsyncSession = Depends(get_db),
) -> AdvancedProteinResponse:
    """
    Advanced protein analysis: all baseline properties plus charge-vs-pH titration,
    biochemical composition groups, sequence complexity, multi-scale hydropathy,
    and hydrophobic moment / amphipathicity analysis.
    """
    validation = validate_protein_sequence(request.sequence)

    analysis_id = str(uuid.uuid4())
    protein_id = str(uuid.uuid4())

    if not validation.is_valid:
        return AdvancedProteinResponse(
            analysis_id=analysis_id,
            protein_id=protein_id,
            is_valid=False,
            warnings=validation.warnings,
            errors=validation.errors,
            source_orf_id=request.orf_candidate_id,
            label=request.label,
        )

    if len(validation.clean_sequence) > settings.MAX_PROTEIN_LENGTH:
        raise HTTPException(
            status_code=413,
            detail=f"Protein sequence exceeds maximum of {settings.MAX_PROTEIN_LENGTH:,} residues.",
        )

    # Baseline properties
    props = compute_protein_properties(
        validation.clean_sequence,
        hydrophobicity_window=request.hydrophobicity_window,
    )

    # Advanced properties
    advanced = compute_advanced_protein_properties(
        validation.clean_sequence,
        hydrophobicity_window=request.hydrophobicity_window,
        ph_min=request.ph_min,
        ph_max=request.ph_max,
        ph_step=request.ph_step,
        segment_threshold=request.segment_threshold,
        min_segment_length=request.min_segment_length,
        moment_window=request.moment_window,
    )

    # Determine provenance
    source_type = "direct"
    source_orf = None
    if request.orf_candidate_id:
        source_orf = await db.get(ORFCandidate, request.orf_candidate_id)
        source_type = "orf"

    # Persist protein
    protein_obj = Protein(
        id=protein_id,
        clean_sequence=validation.clean_sequence,
        length=props.length,
        source_type=source_type,
        orf_candidate_id=request.orf_candidate_id,
        source_sequence_id=source_orf.sequence_id if source_orf else None,
        source_frame=source_orf.frame if source_orf else None,
        source_strand=source_orf.strand if source_orf else None,
        source_nt_start=source_orf.nt_start if source_orf else None,
        source_nt_end=source_orf.nt_end if source_orf else None,
        label=request.label,
    )
    db.add(protein_obj)

    # Build full result JSON (baseline + advanced)
    full_json = {
        "amino_acid_counts": props.amino_acid_composition.counts,
        "amino_acid_percentages": props.amino_acid_composition.percentages,
        "hydrophobicity_profile": [
            {"position": p.position, "value": p.value}
            for p in props.hydrophobicity_profile
        ],
        "advanced": {
            "charge_vs_ph": {
                "points": [{"ph": p.ph, "charge": p.charge} for p in advanced.charge_vs_ph.points],
                "isoelectric_point": advanced.charge_vs_ph.isoelectric_point,
            },
            "grouped_composition": advanced.grouped_composition.groups,
            "sequence_complexity": {
                "shannon_entropy": advanced.sequence_complexity.shannon_entropy,
                "normalized_entropy": advanced.sequence_complexity.normalized_entropy,
                "residue_diversity": advanced.sequence_complexity.residue_diversity,
                "dominant_residue": advanced.sequence_complexity.dominant_residue,
                "dominant_fraction": advanced.sequence_complexity.dominant_fraction,
            },
            "hydrophobicity_stats": [
                {
                    "scale_name": s.scale_name,
                    "scale_property": s.scale_property,
                    "direction": s.direction,
                    "unit": s.unit,
                    "citation": s.citation,
                    "mean": s.mean,
                    "minimum": s.minimum,
                    "maximum": s.maximum,
                    "std_dev": s.std_dev,
                    "hydrophobic_fraction": s.hydrophobic_fraction,
                    "high_hydrophobicity_segments": s.high_hydrophobicity_segments,
                }
                for s in advanced.hydrophobicity_stats
            ],
            "hydrophobic_moments": [
                {
                    "structural_context": m.structural_context,
                    "mean_moment": m.mean_moment,
                    "max_moment": m.max_moment,
                    "max_moment_position": m.max_moment_position,
                }
                for m in advanced.hydrophobic_moments
            ],
        },
    }

    # Persist analysis
    analysis_obj = ProteinAnalysis(
        id=analysis_id,
        protein_id=protein_id,
        orf_candidate_id=request.orf_candidate_id,
        molecular_weight=props.molecular_weight,
        theoretical_pi=props.theoretical_pi,
        instability_index=props.instability_index,
        instability_class=props.instability_class,
        gravy=props.gravy,
        aliphatic_index=props.aliphatic_index,
        aromaticity=props.aromaticity,
        extinction_coefficient_reduced=props.extinction_coefficient_reduced,
        extinction_coefficient_oxidized=props.extinction_coefficient_oxidized,
        charge_at_ph7=props.charge_at_ph7,
        helix_fraction=props.helix_fraction,
        sheet_fraction=props.sheet_fraction,
        coil_fraction=props.coil_fraction,
        full_result_json=full_json,
        hydrophobicity_window=request.hydrophobicity_window,
        software_version=settings.APP_VERSION,
        biopython_version=Bio.__version__,
    )
    db.add(analysis_obj)

    return AdvancedProteinResponse(
        analysis_id=analysis_id,
        protein_id=protein_id,
        is_valid=True,
        warnings=validation.warnings,
        errors=[],
        length=props.length,
        molecular_weight=props.molecular_weight,
        molecular_weight_note=props.molecular_weight_note,
        theoretical_pi=props.theoretical_pi,
        pi_note=props.pi_note,
        instability_index=props.instability_index,
        instability_index_note=props.instability_index_note,
        instability_class=props.instability_class,
        gravy=props.gravy,
        gravy_note=props.gravy_note,
        aliphatic_index=props.aliphatic_index,
        aliphatic_index_note=props.aliphatic_index_note,
        aromaticity=props.aromaticity,
        extinction_coefficient_reduced=props.extinction_coefficient_reduced,
        extinction_coefficient_oxidized=props.extinction_coefficient_oxidized,
        extinction_coefficient_note=props.extinction_coefficient_note,
        charge_at_ph7=props.charge_at_ph7,
        charge_note=props.charge_note,
        amino_acid_counts=props.amino_acid_composition.counts,
        amino_acid_percentages=props.amino_acid_composition.percentages,
        secondary_structure=SecondaryStructure(
            helix=props.helix_fraction,
            sheet=props.sheet_fraction,
            coil=props.coil_fraction,
            note=props.secondary_structure_note,
        ),
        hydrophobicity_profile=[
            HydrophobicityPoint(position=p.position, value=p.value)
            for p in props.hydrophobicity_profile
        ],
        charge_vs_ph=ChargeVsPHSchema(
            points=[ChargeAtPHSchema(ph=p.ph, charge=p.charge) for p in advanced.charge_vs_ph.points],
            isoelectric_point=advanced.charge_vs_ph.isoelectric_point,
            note=advanced.charge_vs_ph.note,
        ),
        grouped_composition=GroupedCompositionSchema(
            groups=advanced.grouped_composition.groups,
            note=advanced.grouped_composition.note,
        ),
        sequence_complexity=SequenceComplexitySchema(
            shannon_entropy=advanced.sequence_complexity.shannon_entropy,
            normalized_entropy=advanced.sequence_complexity.normalized_entropy,
            residue_diversity=advanced.sequence_complexity.residue_diversity,
            max_possible_diversity=advanced.sequence_complexity.max_possible_diversity,
            dominant_residue=advanced.sequence_complexity.dominant_residue,
            dominant_fraction=advanced.sequence_complexity.dominant_fraction,
            note=advanced.sequence_complexity.note,
        ),
        multi_scale_profiles=[
            MultiScaleProfileSchema(
                scale_name=p.scale_name,
                scale_property=p.scale_property,
                direction=p.direction,
                unit=p.unit,
                citation=p.citation,
                points=[HydrophobicityPoint(position=pt.position, value=pt.value) for pt in p.points],
            )
            for p in advanced.multi_scale_profiles
        ],
        hydrophobicity_stats=[
            HydrophobicityStatsSchema(
                scale_name=s.scale_name,
                scale_property=s.scale_property,
                direction=s.direction,
                unit=s.unit,
                citation=s.citation,
                mean=s.mean,
                minimum=s.minimum,
                maximum=s.maximum,
                std_dev=s.std_dev,
                hydrophobic_fraction=s.hydrophobic_fraction,
                high_hydrophobicity_segments=s.high_hydrophobicity_segments,
                note=s.note,
            )
            for s in advanced.hydrophobicity_stats
        ],
        hydrophobic_moments=[
            HydrophobicMomentSchema(
                window_size=m.window_size,
                angular_periodicity_deg=m.angular_periodicity_deg,
                structural_context=m.structural_context,
                mean_moment=m.mean_moment,
                max_moment=m.max_moment,
                max_moment_position=m.max_moment_position,
                profile=[HydrophobicityPoint(position=pt.position, value=pt.value) for pt in m.profile],
                note=m.note,
            )
            for m in advanced.hydrophobic_moments
        ],
        source_orf_id=request.orf_candidate_id,
        label=request.label,
    )


@router.post("/compare", response_model=ProteinCompareResponse)
async def compare_two_proteins(
    request: ProteinCompareRequest,
) -> ProteinCompareResponse:
    """
    Perform quantitative pairwise comparison between Protein A and Protein B across:
    - Scalar physicochemical properties with absolute and percentage deltas
    - 20-amino-acid and 12-group biochemical composition deltas & Euclidean divergence
    - 4-scale hydropathy comparison
    - Amphipathicity / hydrophobic moment comparisons
    - Needleman-Wunsch global alignment with explicit sequence identity vs similarity metrics
    """
    comp_result: ProteinComparisonResult = await asyncio.to_thread(
        compare_proteins,
        sequence_a=request.sequence_a,
        sequence_b=request.sequence_b,
        label_a=request.label_a,
        label_b=request.label_b,
        hydrophobicity_window=request.hydrophobicity_window,
        ph_min=request.ph_min,
        ph_max=request.ph_max,
        ph_step=request.ph_step,
        segment_threshold=request.segment_threshold,
        min_segment_length=request.min_segment_length,
        moment_window=request.moment_window,
    )

    scalar_schemas: dict[str, ScalarComparisonSchema] = {
        k: ScalarComparisonSchema(
            name=v.name,
            property_key=v.property_key,
            unit=v.unit,
            value_a=v.value_a,
            value_b=v.value_b,
            delta=v.delta,
            abs_delta=v.abs_delta,
            percent_difference=v.percent_difference,
            relative_change_percent=v.relative_change_percent,
            interpretation_note=v.interpretation_note,
        )
        for k, v in comp_result.scalar_comparisons.items()
    }

    aa_schemas: dict[str, AminoAcidDeltaSchema] = {
        k: AminoAcidDeltaSchema(
            amino_acid=v.amino_acid,
            count_a=v.count_a,
            count_b=v.count_b,
            count_delta=v.count_delta,
            percent_a=v.percent_a,
            percent_b=v.percent_b,
            percent_delta=v.percent_delta,
        )
        for k, v in comp_result.amino_acid_deltas.items()
    }

    grouped_schemas: dict[str, GroupedCompositionDeltaSchema] = {
        k: GroupedCompositionDeltaSchema(
            group_key=v.group_key,
            name=v.name,
            description=v.description,
            residues=v.residues,
            count_a=v.count_a,
            count_b=v.count_b,
            count_delta=v.count_delta,
            percent_a=v.percent_a,
            percent_b=v.percent_b,
            percent_delta=v.percent_delta,
        )
        for k, v in comp_result.grouped_composition_deltas.items()
    }

    hydropathy_schemas: list[HydropathyScaleComparisonSchema] = [
        HydropathyScaleComparisonSchema(
            scale_name=s.scale_name,
            scale_property=s.scale_property,
            direction=s.direction,
            unit=s.unit,
            citation=s.citation,
            mean_a=s.mean_a,
            mean_b=s.mean_b,
            mean_delta=s.mean_delta,
            mean_percent_diff=s.mean_percent_diff,
            min_a=s.min_a,
            min_b=s.min_b,
            max_a=s.max_a,
            max_b=s.max_b,
            std_dev_a=s.std_dev_a,
            std_dev_b=s.std_dev_b,
            hydrophobic_fraction_a=s.hydrophobic_fraction_a,
            hydrophobic_fraction_b=s.hydrophobic_fraction_b,
            hydrophobic_fraction_delta=s.hydrophobic_fraction_delta,
        )
        for s in comp_result.hydropathy_scale_comparisons
    ]

    moment_schemas: list[HydrophobicMomentComparisonSchema] = [
        HydrophobicMomentComparisonSchema(
            structural_context=m.structural_context,
            window_size=m.window_size,
            angular_periodicity_deg=m.angular_periodicity_deg,
            mean_moment_a=m.mean_moment_a,
            mean_moment_b=m.mean_moment_b,
            mean_moment_delta=m.mean_moment_delta,
            max_moment_a=m.max_moment_a,
            max_moment_b=m.max_moment_b,
            max_moment_delta=m.max_moment_delta,
            max_moment_pos_a=m.max_moment_pos_a,
            max_moment_pos_b=m.max_moment_pos_b,
        )
        for m in comp_result.hydrophobic_moment_comparisons
    ]

    alignment_schema: Optional[SequenceAlignmentSchema] = None
    if comp_result.alignment:
        alignment_schema = SequenceAlignmentSchema(
            alignment_type=comp_result.alignment.alignment_type,
            alignment_length=comp_result.alignment.alignment_length,
            identical_count=comp_result.alignment.identical_count,
            identity_percent=comp_result.alignment.identity_percent,
            similar_count=comp_result.alignment.similar_count,
            similarity_percent=comp_result.alignment.similarity_percent,
            gap_count=comp_result.alignment.gap_count,
            gap_percent=comp_result.alignment.gap_percent,
            alignment_score=comp_result.alignment.alignment_score,
            aligned_sequence_a=comp_result.alignment.aligned_sequence_a,
            aligned_sequence_b=comp_result.alignment.aligned_sequence_b,
            alignment_match_line=comp_result.alignment.alignment_match_line,
            disclaimer=comp_result.alignment.disclaimer,
        )

    return ProteinCompareResponse(
        is_valid=comp_result.is_valid,
        warnings=comp_result.warnings,
        errors=comp_result.errors,
        protein_a_label=comp_result.protein_a_label,
        protein_b_label=comp_result.protein_b_label,
        protein_a_length=comp_result.protein_a_length,
        protein_b_length=comp_result.protein_b_length,
        scalar_comparisons=scalar_schemas,
        amino_acid_deltas=aa_schemas,
        composition_euclidean_distance=comp_result.composition_euclidean_distance,
        grouped_composition_deltas=grouped_schemas,
        hydropathy_scale_comparisons=hydropathy_schemas,
        hydrophobic_moment_comparisons=moment_schemas,
        alignment=alignment_schema,
        summary_interpretation=comp_result.summary_interpretation,
    )


@router.post("/batch", response_model=ProteinBatchResponse)
async def analyze_protein_batch(
    request: ProteinBatchRequest,
) -> ProteinBatchResponse:
    """
    Bounded multi-protein batch processing supporting list or multi-FASTA inputs.
    Strict per-sequence error trapping ensures valid sequences succeed even if invalid ones fail.
    """
    inputs: list[BatchProteinInput] = []

    if request.sequences:
        for item in request.sequences:
            inputs.append(BatchProteinInput(
                sequence=item.sequence,
                id=item.id,
                label=item.label,
            ))

    if request.fasta_text and request.fasta_text.strip():
        fasta_inputs = parse_protein_multi_fasta(request.fasta_text)
        inputs.extend(fasta_inputs)

    if not inputs:
        return ProteinBatchResponse(
            total_submitted=0,
            total_successful=0,
            total_failed=0,
            results=[],
            global_errors=["No protein sequences provided in 'sequences' list or 'fasta_text'."],
        )

    batch_res: BatchAnalysisResponse = await asyncio.to_thread(
        process_protein_batch,
        sequences=inputs,
        include_advanced=request.include_advanced,
        hydrophobicity_window=request.hydrophobicity_window,
        ph_min=request.ph_min,
        ph_max=request.ph_max,
        ph_step=request.ph_step,
        segment_threshold=request.segment_threshold,
        min_segment_length=request.min_segment_length,
        moment_window=request.moment_window,
    )

    out_results: list[BatchProteinItemResponse] = []
    for item in batch_res.results:
        props_dict = None
        if item.properties:
            props_dict = {
                "length": item.properties.length,
                "molecular_weight": item.properties.molecular_weight,
                "theoretical_pi": item.properties.theoretical_pi,
                "instability_index": item.properties.instability_index,
                "instability_class": item.properties.instability_class,
                "gravy": item.properties.gravy,
                "aliphatic_index": item.properties.aliphatic_index,
                "aromaticity": item.properties.aromaticity,
                "extinction_coefficient_reduced": item.properties.extinction_coefficient_reduced,
                "extinction_coefficient_oxidized": item.properties.extinction_coefficient_oxidized,
                "charge_at_ph7": item.properties.charge_at_ph7,
                "amino_acid_counts": item.properties.amino_acid_composition.counts,
                "amino_acid_percentages": item.properties.amino_acid_composition.percentages,
                "helix_fraction": item.properties.helix_fraction,
                "sheet_fraction": item.properties.sheet_fraction,
                "coil_fraction": item.properties.coil_fraction,
            }

        adv_dict = None
        if item.advanced_properties:
            adv = item.advanced_properties
            adv_dict = {
                "isoelectric_point": adv.charge_vs_ph.isoelectric_point,
                "grouped_composition": adv.grouped_composition.groups,
                "sequence_complexity": {
                    "shannon_entropy": adv.sequence_complexity.shannon_entropy,
                    "normalized_entropy": adv.sequence_complexity.normalized_entropy,
                    "residue_diversity": adv.sequence_complexity.residue_diversity,
                    "dominant_residue": adv.sequence_complexity.dominant_residue,
                },
                "hydrophobicity_stats": [
                    {
                        "scale_name": s.scale_name,
                        "mean": s.mean,
                        "hydrophobic_fraction": s.hydrophobic_fraction,
                    }
                    for s in adv.hydrophobicity_stats
                ],
                "hydrophobic_moments": [
                    {
                        "structural_context": m.structural_context,
                        "mean_moment": m.mean_moment,
                        "max_moment": m.max_moment,
                    }
                    for m in adv.hydrophobic_moments
                ],
            }

        out_results.append(BatchProteinItemResponse(
            status=item.status,
            sequence=item.sequence,
            id=item.id,
            label=item.label,
            properties=props_dict,
            advanced_properties=adv_dict,
            error=item.error,
            warnings=item.warnings,
        ))

    return ProteinBatchResponse(
        total_submitted=batch_res.total_submitted,
        total_successful=batch_res.total_successful,
        total_failed=batch_res.total_failed,
        results=out_results,
        global_errors=batch_res.global_errors,
    )


@router.post("/from-orf/{orf_candidate_id}", response_model=ProteinFromORFResponse)
async def analyze_protein_from_orf(
    orf_candidate_id: str,
    request: ProteinFromORFRequest,
    db: AsyncSession = Depends(get_db),
) -> ProteinFromORFResponse:
    """
    Seamless ORF -> Protein analytical workflow.
    Select an existing candidate ORF by ID and compute baseline/advanced physicochemical properties
    directly on its translated sequence without re-translating, ensuring full database provenance.
    """
    source_orf = await db.get(ORFCandidate, orf_candidate_id)
    if not source_orf:
        raise HTTPException(
            status_code=404,
            detail=f"ORF Candidate '{orf_candidate_id}' not found.",
        )

    if not source_orf.protein_sequence or not source_orf.protein_sequence.strip():
        raise HTTPException(
            status_code=400,
            detail=f"ORF Candidate '{orf_candidate_id}' does not have a valid translated protein sequence.",
        )

    # Fetch parent Translation for genetic code lineage
    source_translation = await db.get(Translation, source_orf.translation_id)
    genetic_code_id = source_translation.genetic_code_id if source_translation else None

    # Validate sequence
    validation = validate_protein_sequence(source_orf.protein_sequence)
    analysis_id = str(uuid.uuid4())
    protein_id = str(uuid.uuid4())

    provenance = ORFProvenanceMetadata(
        orf_candidate_id=source_orf.id,
        source_sequence_id=source_orf.sequence_id,
        translation_id=source_orf.translation_id,
        frame=source_orf.frame,
        strand=source_orf.strand,
        nt_start=source_orf.nt_start,
        nt_end=source_orf.nt_end,
        nt_length=source_orf.nt_length,
        aa_length=source_orf.aa_length,
        start_codon=source_orf.start_codon,
        stop_codon=source_orf.stop_codon,
        genetic_code_id=genetic_code_id,
    )

    if not validation.is_valid:
        return ProteinFromORFResponse(
            analysis_id=analysis_id,
            protein_id=protein_id,
            is_valid=False,
            warnings=validation.warnings,
            errors=validation.errors,
            provenance=provenance,
            label=request.label,
        )

    # Compute baseline properties
    props = compute_protein_properties(
        validation.clean_sequence,
        hydrophobicity_window=request.hydrophobicity_window,
    )

    # Compute advanced properties if requested
    advanced = None
    if request.include_advanced:
        advanced = compute_advanced_protein_properties(
            validation.clean_sequence,
            hydrophobicity_window=request.hydrophobicity_window,
            ph_min=request.ph_min,
            ph_max=request.ph_max,
            ph_step=request.ph_step,
            segment_threshold=request.segment_threshold,
            min_segment_length=request.min_segment_length,
            moment_window=request.moment_window,
        )

    # Persist Protein record with full ORF lineage
    protein_obj = Protein(
        id=protein_id,
        clean_sequence=validation.clean_sequence,
        length=props.length,
        source_type="orf",
        orf_candidate_id=source_orf.id,
        source_sequence_id=source_orf.sequence_id,
        source_frame=source_orf.frame,
        source_strand=source_orf.strand,
        source_nt_start=source_orf.nt_start,
        source_nt_end=source_orf.nt_end,
        source_genetic_code_id=genetic_code_id,
        label=request.label or f"ORF_{source_orf.id[:8]}_frame{source_orf.frame:+d}",
    )
    db.add(protein_obj)

    # Build full result JSON
    full_json = {
        "amino_acid_counts": props.amino_acid_composition.counts,
        "amino_acid_percentages": props.amino_acid_composition.percentages,
        "hydrophobicity_profile": [
            {"position": p.position, "value": p.value}
            for p in props.hydrophobicity_profile
        ],
        "orf_provenance": {
            "orf_candidate_id": source_orf.id,
            "sequence_id": source_orf.sequence_id,
            "translation_id": source_orf.translation_id,
            "frame": source_orf.frame,
            "strand": source_orf.strand,
            "nt_start": source_orf.nt_start,
            "nt_end": source_orf.nt_end,
            "genetic_code_id": genetic_code_id,
        }
    }

    if advanced:
        full_json["advanced"] = {
            "charge_vs_ph": {
                "points": [{"ph": p.ph, "charge": p.charge} for p in advanced.charge_vs_ph.points],
                "isoelectric_point": advanced.charge_vs_ph.isoelectric_point,
            },
            "grouped_composition": advanced.grouped_composition.groups,
            "sequence_complexity": {
                "shannon_entropy": advanced.sequence_complexity.shannon_entropy,
                "normalized_entropy": advanced.sequence_complexity.normalized_entropy,
                "residue_diversity": advanced.sequence_complexity.residue_diversity,
            },
            "hydrophobicity_stats": [
                {
                    "scale_name": s.scale_name,
                    "mean": s.mean,
                    "hydrophobic_fraction": s.hydrophobic_fraction,
                }
                for s in advanced.hydrophobicity_stats
            ],
            "hydrophobic_moments": [
                {
                    "structural_context": m.structural_context,
                    "mean_moment": m.mean_moment,
                    "max_moment": m.max_moment,
                }
                for m in advanced.hydrophobic_moments
            ],
        }

    # Persist analysis
    analysis_obj = ProteinAnalysis(
        id=analysis_id,
        protein_id=protein_id,
        orf_candidate_id=source_orf.id,
        molecular_weight=props.molecular_weight,
        theoretical_pi=props.theoretical_pi,
        instability_index=props.instability_index,
        instability_class=props.instability_class,
        gravy=props.gravy,
        aliphatic_index=props.aliphatic_index,
        aromaticity=props.aromaticity,
        extinction_coefficient_reduced=props.extinction_coefficient_reduced,
        extinction_coefficient_oxidized=props.extinction_coefficient_oxidized,
        charge_at_ph7=props.charge_at_ph7,
        helix_fraction=props.helix_fraction,
        sheet_fraction=props.sheet_fraction,
        coil_fraction=props.coil_fraction,
        full_result_json=full_json,
        hydrophobicity_window=request.hydrophobicity_window,
        software_version=settings.APP_VERSION,
        biopython_version=Bio.__version__,
    )
    db.add(analysis_obj)

    # Build response
    charge_vs_ph_schema = None
    grouped_schema = None
    complexity_schema = None
    profile_schemas = None
    stats_schemas = None
    moment_schemas = None

    if advanced:
        charge_vs_ph_schema = ChargeVsPHSchema(
            points=[ChargeAtPHSchema(ph=p.ph, charge=p.charge) for p in advanced.charge_vs_ph.points],
            isoelectric_point=advanced.charge_vs_ph.isoelectric_point,
            note=advanced.charge_vs_ph.note,
        )
        grouped_schema = GroupedCompositionSchema(
            groups=advanced.grouped_composition.groups,
            note=advanced.grouped_composition.note,
        )
        complexity_schema = SequenceComplexitySchema(
            shannon_entropy=advanced.sequence_complexity.shannon_entropy,
            normalized_entropy=advanced.sequence_complexity.normalized_entropy,
            residue_diversity=advanced.sequence_complexity.residue_diversity,
            max_possible_diversity=advanced.sequence_complexity.max_possible_diversity,
            dominant_residue=advanced.sequence_complexity.dominant_residue,
            dominant_fraction=advanced.sequence_complexity.dominant_fraction,
            note=advanced.sequence_complexity.note,
        )
        profile_schemas = [
            MultiScaleProfileSchema(
                scale_name=p.scale_name,
                scale_property=p.scale_property,
                direction=p.direction,
                unit=p.unit,
                citation=p.citation,
                points=[HydrophobicityPoint(position=pt.position, value=pt.value) for pt in p.points],
            )
            for p in advanced.multi_scale_profiles
        ]
        stats_schemas = [
            HydrophobicityStatsSchema(
                scale_name=s.scale_name,
                scale_property=s.scale_property,
                direction=s.direction,
                unit=s.unit,
                citation=s.citation,
                mean=s.mean,
                minimum=s.minimum,
                maximum=s.maximum,
                std_dev=s.std_dev,
                hydrophobic_fraction=s.hydrophobic_fraction,
                high_hydrophobicity_segments=s.high_hydrophobicity_segments,
                note=s.note,
            )
            for s in advanced.hydrophobicity_stats
        ]
        moment_schemas = [
            HydrophobicMomentSchema(
                window_size=m.window_size,
                angular_periodicity_deg=m.angular_periodicity_deg,
                structural_context=m.structural_context,
                mean_moment=m.mean_moment,
                max_moment=m.max_moment,
                max_moment_position=m.max_moment_position,
                profile=[HydrophobicityPoint(position=pt.position, value=pt.value) for pt in m.profile],
                note=m.note,
            )
            for m in advanced.hydrophobic_moments
        ]

    return ProteinFromORFResponse(
        analysis_id=analysis_id,
        protein_id=protein_id,
        is_valid=True,
        warnings=validation.warnings,
        errors=[],
        provenance=provenance,
        length=props.length,
        molecular_weight=props.molecular_weight,
        molecular_weight_note=props.molecular_weight_note,
        theoretical_pi=props.theoretical_pi,
        pi_note=props.pi_note,
        instability_index=props.instability_index,
        instability_index_note=props.instability_index_note,
        instability_class=props.instability_class,
        gravy=props.gravy,
        gravy_note=props.gravy_note,
        aliphatic_index=props.aliphatic_index,
        aliphatic_index_note=props.aliphatic_index_note,
        aromaticity=props.aromaticity,
        extinction_coefficient_reduced=props.extinction_coefficient_reduced,
        extinction_coefficient_oxidized=props.extinction_coefficient_oxidized,
        extinction_coefficient_note=props.extinction_coefficient_note,
        charge_at_ph7=props.charge_at_ph7,
        charge_note=props.charge_note,
        amino_acid_counts=props.amino_acid_composition.counts,
        amino_acid_percentages=props.amino_acid_composition.percentages,
        secondary_structure=SecondaryStructure(
            helix=props.helix_fraction,
            sheet=props.sheet_fraction,
            coil=props.coil_fraction,
            note=props.secondary_structure_note,
        ),
        hydrophobicity_profile=[
            HydrophobicityPoint(position=p.position, value=p.value)
            for p in props.hydrophobicity_profile
        ],
        charge_vs_ph=charge_vs_ph_schema,
        grouped_composition=grouped_schema,
        sequence_complexity=complexity_schema,
        multi_scale_profiles=profile_schemas,
        hydrophobicity_stats=stats_schemas,
        hydrophobic_moments=moment_schemas,
        label=request.label or protein_obj.label,
    )


@router.get("/{protein_id}/analysis/{analysis_id}")
async def get_protein_analysis(
    protein_id: str,
    analysis_id: str,
    db: AsyncSession = Depends(get_db),
):
    """Retrieve a stored protein analysis."""
    analysis = await db.get(ProteinAnalysis, analysis_id)
    if not analysis or analysis.protein_id != protein_id:
        raise HTTPException(status_code=404, detail="Protein analysis not found.")
    protein = await db.get(Protein, protein_id)
    return {
        "analysis_id": analysis_id,
        "protein_id": protein_id,
        "sequence": protein.clean_sequence if protein else None,
        "molecular_weight": analysis.molecular_weight,
        "theoretical_pi": analysis.theoretical_pi,
        "instability_index": analysis.instability_index,
        "instability_class": analysis.instability_class,
        "gravy": analysis.gravy,
        "aliphatic_index": analysis.aliphatic_index,
        "aromaticity": analysis.aromaticity,
        "charge_at_ph7": analysis.charge_at_ph7,
        "helix_fraction": analysis.helix_fraction,
        "sheet_fraction": analysis.sheet_fraction,
        "coil_fraction": analysis.coil_fraction,
        "full_result": analysis.full_result_json,
        "created_at": analysis.created_at,
    }
