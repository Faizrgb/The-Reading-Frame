"""
Sequence Analysis & Pairwise Alignment API router.
Provides standard validation/analysis, advanced multi-tier sequence profiling,
and dynamic programming pairwise alignment (Needleman-Wunsch & Smith-Waterman).
"""

from __future__ import annotations

import asyncio
import uuid
from dataclasses import asdict
from datetime import datetime, timezone
from typing import Optional, List, Dict, Any

from fastapi import APIRouter, Depends, HTTPException, UploadFile, File
from pydantic import BaseModel, Field
from sqlalchemy.ext.asyncio import AsyncSession
from sqlalchemy import select

from app.database import get_db
from app.models import Sequence, SequenceAnalysis, SequenceAdvancedAnalysis, SequenceAlignment
from app.bio.sequence import validate_sequence, compute_statistics, detect_input_type, parse_fasta
from app.bio.sequence_advanced import compute_master_advanced_sequence_analysis
from app.bio.alignment import align_pairwise_sequences
from app.config import get_settings
import Bio
from Bio import Entrez
import re

router = APIRouter(prefix="/sequences", tags=["sequences"])
settings = get_settings()


# ============================================================================
# Request / Response Schemas: Baseline Sequence Analysis
# ============================================================================

class SequenceAnalyzeRequest(BaseModel):
    sequence_text: str = Field(..., description="Raw or FASTA-formatted nucleotide sequence")
    input_type: Optional[str] = Field(None, description="'fasta' or 'raw'; auto-detected if omitted")

class NucleotideComposition(BaseModel):
    a: int; t: int; g: int; c: int
    a_pct: float; t_pct: float; g_pct: float; c_pct: float
    gc_pct: float; at_pct: float
    gc_count: int; at_count: int

class SequenceAnalyzeResponse(BaseModel):
    analysis_id: str
    sequence_id: str
    is_valid: bool
    # Validation
    errors: list[str]
    warnings: list[str]
    normalization_notes: list[str]
    invalid_characters: dict[str, int]
    ambiguous_bases: dict[str, int]
    # FASTA metadata
    fasta_header: Optional[str]
    fasta_id: Optional[str]
    input_type: str
    # Statistics (only when valid)
    length: Optional[int]
    composition: Optional[NucleotideComposition]
    ambiguous_count: Optional[int]
    ambiguous_breakdown: Optional[dict[str, int]]
    has_ambiguous: Optional[bool]
    composition_warning: Optional[str]
    sequence_hash: Optional[str]
    # Clean sequence (for workflow continuity)
    clean_sequence: Optional[str]


# ============================================================================
# Request / Response Schemas: Advanced Sequence Analysis
# ============================================================================

class AdvancedSequenceAnalyzeRequest(BaseModel):
    sequence_text: str = Field(..., description="Raw or FASTA-formatted nucleotide sequence")
    input_type: Optional[str] = Field(None, description="'fasta' or 'raw'; auto-detected if omitted")
    window_size: Optional[int] = Field(100, ge=5, description="Sliding window size in base pairs")
    step_size: Optional[int] = Field(20, ge=1, description="Sliding window step size in base pairs")
    k_values: Optional[List[int]] = Field(default=[1, 2, 3], description="K-mer sizes to evaluate (1 to 6)")
    salt_na_mm: Optional[float] = Field(50.0, gt=0, description="Monovalent cation concentration [Na+] in mM")
    primer_conc_nm: Optional[float] = Field(250.0, gt=0, description="Oligo/primer concentration in nM")
    motifs: Optional[List[str]] = Field(None, description="List of exact or IUPAC degenerate motifs to scan")
    search_motif_reverse_strand: Optional[bool] = Field(False, description="Whether to scan reverse-complement strand for motifs")
    restriction_enzymes: Optional[List[str]] = Field(None, description="Optional restriction enzymes from standard catalog")


class AdvancedSequenceAnalyzeResponse(BaseModel):
    analysis_id: str
    sequence_id: str
    sequence_hash: str
    is_valid: bool
    errors: list[str]
    warnings: list[str]
    normalization_notes: list[str]
    clean_sequence: Optional[str]
    length: Optional[int]
    gc_percent: Optional[float]
    at_percent: Optional[float]
    gc_skew: Optional[float]
    at_skew: Optional[float]
    sliding_window_analysis: Optional[Dict[str, Any]]
    kmer_analysis: Optional[Dict[str, Any]]
    entropy_profile: Optional[Dict[str, Any]]
    low_complexity_analysis: Optional[Dict[str, Any]]
    thermodynamic_analysis: Optional[Dict[str, Any]]
    molecular_weight_analysis: Optional[Dict[str, Any]]
    motif_scan_result: Optional[Dict[str, Any]]
    reverse_complement_analysis: Optional[Dict[str, Any]]
    restriction_digestion_analysis: Optional[Dict[str, Any]]
    software_version: str
    biopython_version: Optional[str]
    created_at: str


# ============================================================================
# Request / Response Schemas: Pairwise Alignment Lab
# ============================================================================

class PairwiseAlignmentRequest(BaseModel):
    sequence_a_text: str = Field(..., description="Target / Sequence A text (raw or FASTA)")
    sequence_b_text: str = Field(..., description="Query / Sequence B text (raw or FASTA)")
    alignment_type: str = Field("global", description="'global' (Needleman-Wunsch) or 'local' (Smith-Waterman)")
    match_score: Optional[float] = Field(2.0, description="Match score bonus (default +2.0)")
    mismatch_penalty: Optional[float] = Field(-1.0, description="Mismatch penalty (default -1.0)")
    gap_open_penalty: Optional[float] = Field(-5.0, description="Affine gap opening penalty (default -5.0)")
    gap_extend_penalty: Optional[float] = Field(-1.0, description="Affine gap extension penalty (default -1.0)")
    align_reverse_complement_b: Optional[bool] = Field(False, description="Align against both forward and reverse-complement of Sequence B")


class PairwiseAlignmentResponse(BaseModel):
    alignment_id: str
    sequence_a_id: Optional[str]
    sequence_b_id: Optional[str]
    sequence_a_hash: str
    sequence_b_hash: str
    alignment_type: str
    algorithm: str
    orientation: str
    score: float
    alignment_length: int
    identity_percent: float
    similarity_percent: float
    gap_percent: float
    matches: int
    mismatches: int
    gaps: int
    gap_openings: int
    gap_extensions: int
    coverage_a_percent: float
    coverage_b_percent: float
    aligned_sequence_a: str
    aligned_sequence_b: str
    sequence_a_start: int
    sequence_a_end: int
    sequence_b_start: int
    sequence_b_end: int
    scoring_parameters: Dict[str, Any]
    position_map: List[Dict[str, Any]]
    conserved_regions: List[Dict[str, Any]]
    variable_regions: List[Dict[str, Any]]
    differences_a_to_b: List[Dict[str, Any]]
    differences_b_to_a: List[Dict[str, Any]]
    reverse_complement_comparison: Optional[Dict[str, Any]]
    software_version: str
    created_at: str


# ============================================================================
# Request / Response Schemas: NCBI Sequence Retrieval
# ============================================================================

class NcbiSequenceResponse(BaseModel):
    accession: str
    fasta_header: str
    description: Optional[str]
    sequence: str
    clean_sequence: Optional[str]
    length: Optional[int]
    gc_percent: Optional[float]
    at_percent: Optional[float]
    sequence_hash: Optional[str]
    source_database: str
    retrieval_provenance: str
    validation_warnings: List[str]
    validation_errors: List[str]
    normalization_notes: List[str]


# ============================================================================
# Endpoint 1: Baseline Analyze Sequence
# ============================================================================

@router.post("/analyze", response_model=SequenceAnalyzeResponse)
async def analyze_sequence(
    request: SequenceAnalyzeRequest,
    db: AsyncSession = Depends(get_db),
) -> SequenceAnalyzeResponse:
    """
    Validate and analyze a nucleotide sequence (Baseline).
    Returns composition statistics and validation results.
    """
    text = request.sequence_text

    approx_len = len(text.replace("\n", "").replace(" ", ""))
    if approx_len > settings.MAX_SEQUENCE_LENGTH:
        raise HTTPException(
            status_code=413,
            detail=f"Sequence exceeds maximum allowed length of {settings.MAX_SEQUENCE_LENGTH:,} bp. "
                   "For very large sequences, consider splitting into segments."
        )

    validation = validate_sequence(text, request.input_type)

    detected_type = request.input_type or detect_input_type(text)
    fasta_header = fasta_id = None
    if detected_type == "fasta":
        records = parse_fasta(text)
        if records:
            fasta_header = records[0].header
            fasta_id = records[0].sequence_id

    seq_id = str(uuid.uuid4())
    analysis_id = str(uuid.uuid4())
    stats = None

    if validation.is_valid or validation.clean_sequence:
        stats = compute_statistics(validation.clean_sequence)

        existing = await db.scalar(
            select(Sequence).where(Sequence.sequence_hash == stats.sequence_hash)
        )
        if existing:
            seq_id = existing.id
        else:
            seq_obj = Sequence(
                id=seq_id,
                clean_sequence=validation.clean_sequence,
                sequence_hash=stats.sequence_hash,
                length=stats.length,
                sequence_type="dna",
                input_type=detected_type,
                fasta_header=fasta_header,
                fasta_id=fasta_id,
                normalization_notes=validation.normalization_notes,
            )
            db.add(seq_obj)

        analysis_obj = SequenceAnalysis(
            id=analysis_id,
            sequence_id=seq_id,
            is_valid=validation.is_valid,
            errors=validation.errors,
            warnings=validation.warnings,
            normalization_notes=validation.normalization_notes,
            invalid_characters=validation.invalid_characters,
            ambiguous_bases=validation.ambiguous_bases,
            length=stats.length,
            a_count=stats.a_count,
            t_count=stats.t_count,
            g_count=stats.g_count,
            c_count=stats.c_count,
            ambiguous_count=stats.ambiguous_count,
            gc_percent=stats.gc_percent,
            at_percent=stats.at_percent,
            a_percent=stats.a_percent,
            t_percent=stats.t_percent,
            g_percent=stats.g_percent,
            c_percent=stats.c_percent,
            composition_warning=stats.composition_warning,
            software_version=settings.APP_VERSION,
            biopython_version=Bio.__version__,
        )
        db.add(analysis_obj)

    composition = None
    if stats:
        composition = NucleotideComposition(
            a=stats.a_count, t=stats.t_count, g=stats.g_count, c=stats.c_count,
            a_pct=stats.a_percent, t_pct=stats.t_percent,
            g_pct=stats.g_percent, c_pct=stats.c_percent,
            gc_pct=stats.gc_percent, at_pct=stats.at_percent,
            gc_count=stats.gc_count, at_count=stats.at_count,
        )

    return SequenceAnalyzeResponse(
        analysis_id=analysis_id,
        sequence_id=seq_id,
        is_valid=validation.is_valid,
        errors=validation.errors,
        warnings=validation.warnings,
        normalization_notes=validation.normalization_notes,
        invalid_characters=validation.invalid_characters,
        ambiguous_bases=validation.ambiguous_bases,
        fasta_header=fasta_header,
        fasta_id=fasta_id,
        input_type=detected_type,
        length=stats.length if stats else None,
        composition=composition,
        ambiguous_count=stats.ambiguous_count if stats else None,
        ambiguous_breakdown=stats.ambiguous_breakdown if stats else None,
        has_ambiguous=stats.has_ambiguous if stats else None,
        composition_warning=stats.composition_warning if stats else None,
        sequence_hash=stats.sequence_hash if stats else None,
        clean_sequence=validation.clean_sequence if validation.clean_sequence else None,
    )


# ============================================================================
# Endpoint 2: Advanced Sequence Analysis
# ============================================================================

@router.post("/analyze/advanced", response_model=AdvancedSequenceAnalyzeResponse)
async def analyze_sequence_advanced(
    request: AdvancedSequenceAnalyzeRequest,
    db: AsyncSession = Depends(get_db),
) -> AdvancedSequenceAnalyzeResponse:
    """
    Executes comprehensive multi-tier advanced sequence analysis:
    - Sliding-window composition & zero-denominator safe skew
    - K-mer frequency distributions and Observed/Expected ratios
    - Information-theoretic Shannon entropy
    - Low-complexity, homopolymers, and STR analysis
    - Thermodynamic melting temperatures (Wallace, SantaLucia NN, Marmur-Doty)
    - Molecular weights (ssDNA, dsDNA, ssRNA)
    - Degenerate IUPAC motif scanner
    - In-silico restriction enzyme digestion
    - Reverse-complement lineage
    """
    text = request.sequence_text

    approx_len = len(text.replace("\n", "").replace(" ", ""))
    if approx_len > settings.MAX_SEQUENCE_LENGTH:
        raise HTTPException(
            status_code=413,
            detail=f"Sequence exceeds maximum allowed length of {settings.MAX_SEQUENCE_LENGTH:,} bp."
        )

    validation = validate_sequence(text, request.input_type)
    if not validation.is_valid and not validation.clean_sequence:
        raise HTTPException(
            status_code=422,
            detail={
                "message": "Sequence is invalid and cannot be analyzed.",
                "errors": validation.errors,
                "invalid_characters": validation.invalid_characters,
            }
        )

    clean_seq = validation.clean_sequence
    detected_type = request.input_type or detect_input_type(text)
    fasta_header = fasta_id = None
    if detected_type == "fasta":
        records = parse_fasta(text)
        if records:
            fasta_header = records[0].header
            fasta_id = records[0].sequence_id

    # 1. Compute baseline stats & sequence hash
    stats = compute_statistics(clean_seq)
    seq_hash = stats.sequence_hash

    # 2. Check/create parent Sequence record
    seq_id = str(uuid.uuid4())
    existing_seq = await db.scalar(select(Sequence).where(Sequence.sequence_hash == seq_hash))
    if existing_seq:
        seq_id = existing_seq.id
    else:
        seq_obj = Sequence(
            id=seq_id,
            clean_sequence=clean_seq,
            sequence_hash=seq_hash,
            length=stats.length,
            sequence_type="dna",
            input_type=detected_type,
            fasta_header=fasta_header,
            fasta_id=fasta_id,
            normalization_notes=validation.normalization_notes,
        )
        db.add(seq_obj)

    # 3. Compute Advanced Sequence Results
    window_size = request.window_size or settings.DEFAULT_SLIDING_WINDOW_SIZE
    step_size = request.step_size or settings.DEFAULT_SLIDING_STEP_SIZE
    k_values = request.k_values or [1, 2, 3]
    salt_na_mm = request.salt_na_mm or settings.DEFAULT_SALT_NA_MM
    primer_conc_nm = request.primer_conc_nm or settings.DEFAULT_PRIMER_CONC_NM

    adv_result = await asyncio.to_thread(
        compute_master_advanced_sequence_analysis,
        sequence=clean_seq,
        window_size=window_size,
        step_size=step_size,
        k_values=k_values,
        motifs=request.motifs,
        search_motif_reverse_strand=request.search_motif_reverse_strand or False,
        restriction_enzymes=request.restriction_enzymes,
        salt_na_mm=salt_na_mm,
        primer_conc_nm=primer_conc_nm,
    )

    adv_dict = asdict(adv_result)

    # Enrich dictionary with standard alias keys for frontend and test compatibility
    if "thermodynamic_analysis" in adv_dict and adv_dict["thermodynamic_analysis"]:
        tm_dict = adv_dict["thermodynamic_analysis"]
        tm_dict["tm_santalucia_c"] = tm_dict.get("santalucia_nn_tm")
        tm_dict["tm_wallace_c"] = tm_dict.get("wallace_rule_tm")
        tm_dict["tm_marmur_doty_c"] = tm_dict.get("marmur_doty_tm")
        tm_dict["tm_schildkraut_c"] = tm_dict.get("schildkraut_tm")

    if "molecular_weight_analysis" in adv_dict and adv_dict["molecular_weight_analysis"]:
        mw_dict = adv_dict["molecular_weight_analysis"]
        mw_dict["ssdna_da"] = mw_dict.get("ss_dna_daltons")
        mw_dict["ssdna_kda"] = mw_dict.get("ss_dna_kda")
        mw_dict["dsdna_da"] = mw_dict.get("ds_dna_daltons")
        mw_dict["dsdna_kda"] = mw_dict.get("ds_dna_kda")
        mw_dict["ssrna_da"] = mw_dict.get("ss_rna_daltons")
        mw_dict["ssrna_kda"] = mw_dict.get("ss_rna_kda")

    if "motif_scan_result" in adv_dict and adv_dict["motif_scan_result"]:
        adv_dict["motif_scan_result"]["hits"] = adv_dict["motif_scan_result"].get("matches", [])

    if "entropy_profile" in adv_dict and adv_dict["entropy_profile"]:
        adv_dict["entropy_profile"]["whole_sequence_entropy_bits"] = adv_dict["entropy_profile"].get("entropy_bits")

    # 4. Persist SequenceAdvancedAnalysis
    analysis_id = str(uuid.uuid4())
    params_dict = {
        "window_size": window_size,
        "step_size": step_size,
        "k_values": k_values,
        "salt_na_mm": salt_na_mm,
        "primer_conc_nm": primer_conc_nm,
        "motifs": request.motifs,
        "search_motif_reverse_strand": request.search_motif_reverse_strand,
        "restriction_enzymes": request.restriction_enzymes,
    }

    adv_record = SequenceAdvancedAnalysis(
        id=analysis_id,
        sequence_id=seq_id,
        sequence_hash=seq_hash,
        analysis_method="comprehensive_advanced",
        parameters=params_dict,
        results_json=adv_dict,
        software_version=settings.APP_VERSION,
        biopython_version=Bio.__version__,
    )
    db.add(adv_record)

    now_iso = datetime.now(timezone.utc).isoformat()

    # Zero-denominator safe whole-sequence skew
    whole_seq_gc_skew = round((stats.g_count - stats.c_count) / stats.gc_count, 4) if stats.gc_count > 0 else None
    whole_seq_at_skew = round((stats.a_count - stats.t_count) / stats.at_count, 4) if stats.at_count > 0 else None

    return AdvancedSequenceAnalyzeResponse(
        analysis_id=analysis_id,
        sequence_id=seq_id,
        sequence_hash=seq_hash,
        is_valid=validation.is_valid,
        errors=validation.errors,
        warnings=validation.warnings,
        normalization_notes=validation.normalization_notes,
        clean_sequence=clean_seq,
        length=stats.length,
        gc_percent=stats.gc_percent,
        at_percent=stats.at_percent,
        gc_skew=whole_seq_gc_skew,
        at_skew=whole_seq_at_skew,
        sliding_window_analysis=adv_dict.get("sliding_window_analysis"),
        kmer_analysis=adv_dict.get("kmer_analysis"),
        entropy_profile=adv_dict.get("entropy_profile"),
        low_complexity_analysis=adv_dict.get("low_complexity_analysis"),
        thermodynamic_analysis=adv_dict.get("thermodynamic_analysis"),
        molecular_weight_analysis=adv_dict.get("molecular_weight_analysis"),
        motif_scan_result=adv_dict.get("motif_scan_result"),
        reverse_complement_analysis=adv_dict.get("reverse_complement_analysis"),
        restriction_digestion_analysis=adv_dict.get("restriction_digestion_analysis"),
        software_version=settings.APP_VERSION,
        biopython_version=Bio.__version__,
        created_at=now_iso,
    )


# ============================================================================
# Endpoint 3: Pairwise Alignment Lab (Global & Local Dynamic Programming)
# ============================================================================

@router.post("/align", response_model=PairwiseAlignmentResponse)
async def align_sequences(
    request: PairwiseAlignmentRequest,
    db: AsyncSession = Depends(get_db),
) -> PairwiseAlignmentResponse:
    """
    Executes dynamic programming pairwise sequence alignment:
    - Global Alignment: Needleman-Wunsch with affine gap penalties
    - Local Alignment: Smith-Waterman with affine gap penalties
    Returns detailed metrics, position maps, conserved blocks, and bidirectional difference events.
    """
    val_a = validate_sequence(request.sequence_a_text)
    val_b = validate_sequence(request.sequence_b_text)

    if not val_a.clean_sequence:
        raise HTTPException(
            status_code=422,
            detail=f"Sequence A is invalid: {', '.join(val_a.errors) if val_a.errors else 'Empty input'}"
        )
    if not val_b.clean_sequence:
        raise HTTPException(
            status_code=422,
            detail=f"Sequence B is invalid: {', '.join(val_b.errors) if val_b.errors else 'Empty input'}"
        )

    seq_a = val_a.clean_sequence
    seq_b = val_b.clean_sequence

    # Safeguard against combinatorial explosion
    len_a = len(seq_a)
    len_b = len(seq_b)
    cell_count = len_a * len_b

    if len_a > settings.ALIGNMENT_MAX_SEQUENCE_LENGTH or len_b > settings.ALIGNMENT_MAX_SEQUENCE_LENGTH:
        raise HTTPException(
            status_code=413,
            detail=f"Sequence length ({max(len_a, len_b):,} bp) exceeds pairwise alignment limit of {settings.ALIGNMENT_MAX_SEQUENCE_LENGTH:,} bp."
        )

    if cell_count > settings.ALIGNMENT_MAX_CELLS:
        raise HTTPException(
            status_code=413,
            detail=f"Alignment matrix size ({cell_count:,} cells) exceeds safety limit of {settings.ALIGNMENT_MAX_CELLS:,} cells. "
                   "Please align smaller sequence regions."
        )

    # 1. Get or create Sequence records
    stats_a = compute_statistics(seq_a)
    stats_b = compute_statistics(seq_b)

    seq_a_id = str(uuid.uuid4())
    seq_b_id = str(uuid.uuid4())

    existing_a = await db.scalar(select(Sequence).where(Sequence.sequence_hash == stats_a.sequence_hash))
    if existing_a:
        seq_a_id = existing_a.id
    else:
        obj_a = Sequence(
            id=seq_a_id,
            clean_sequence=seq_a,
            sequence_hash=stats_a.sequence_hash,
            length=stats_a.length,
            sequence_type="dna",
            input_type="raw",
        )
        db.add(obj_a)

    existing_b = await db.scalar(select(Sequence).where(Sequence.sequence_hash == stats_b.sequence_hash))
    if existing_b:
        seq_b_id = existing_b.id
    else:
        obj_b = Sequence(
            id=seq_b_id,
            clean_sequence=seq_b,
            sequence_hash=stats_b.sequence_hash,
            length=stats_b.length,
            sequence_type="dna",
            input_type="raw",
        )
        db.add(obj_b)

    # 2. Execute Pairwise Alignment
    match_score = request.match_score if request.match_score is not None else settings.DEFAULT_MATCH_SCORE
    mismatch_penalty = request.mismatch_penalty if request.mismatch_penalty is not None else settings.DEFAULT_MISMATCH_PENALTY
    gap_open_penalty = request.gap_open_penalty if request.gap_open_penalty is not None else settings.DEFAULT_GAP_OPEN_PENALTY
    gap_extend_penalty = request.gap_extend_penalty if request.gap_extend_penalty is not None else settings.DEFAULT_GAP_EXTEND_PENALTY

    align_result = await asyncio.to_thread(
        align_pairwise_sequences,
        seq_a=seq_a,
        seq_b=seq_b,
        alignment_type=request.alignment_type,
        match_score=match_score,
        mismatch_penalty=mismatch_penalty,
        gap_open_penalty=gap_open_penalty,
        gap_extend_penalty=gap_extend_penalty,
        align_reverse_complement_b=request.align_reverse_complement_b or False,
        max_cells=settings.ALIGNMENT_MAX_CELLS,
    )

    result_dict = asdict(align_result)

    # 3. Persist Alignment Record
    alignment_id = str(uuid.uuid4())
    scoring_params = {
        "match_score": match_score,
        "mismatch_penalty": mismatch_penalty,
        "gap_open_penalty": gap_open_penalty,
        "gap_extend_penalty": gap_extend_penalty,
    }

    align_record = SequenceAlignment(
        id=alignment_id,
        sequence_a_id=seq_a_id,
        sequence_b_id=seq_b_id,
        sequence_a_hash=stats_a.sequence_hash,
        sequence_b_hash=stats_b.sequence_hash,
        alignment_type=align_result.alignment_type,
        algorithm=align_result.algorithm,
        orientation=align_result.orientation,
        scoring_parameters=scoring_params,
        score=align_result.score,
        alignment_length=align_result.alignment_length,
        identity_percent=align_result.identity_percent,
        similarity_percent=align_result.similarity_percent,
        gap_percent=align_result.gap_percent,
        matches=align_result.matches,
        mismatches=align_result.mismatches,
        gaps=align_result.gaps,
        gap_openings=align_result.gap_openings,
        gap_extensions=align_result.gap_extensions,
        aligned_sequence_a=align_result.aligned_sequence_a,
        aligned_sequence_b=align_result.aligned_sequence_b,
        position_map_json=result_dict.get("position_map"),
        conserved_regions_json=result_dict.get("conserved_regions"),
        variable_regions_json=result_dict.get("variable_regions"),
        differences_a_to_b_json=result_dict.get("differences_a_to_b"),
        differences_b_to_a_json=result_dict.get("differences_b_to_a"),
        software_version=settings.APP_VERSION,
    )
    db.add(align_record)

    now_iso = datetime.now(timezone.utc).isoformat()

    return PairwiseAlignmentResponse(
        alignment_id=alignment_id,
        sequence_a_id=seq_a_id,
        sequence_b_id=seq_b_id,
        sequence_a_hash=stats_a.sequence_hash,
        sequence_b_hash=stats_b.sequence_hash,
        alignment_type=align_result.alignment_type,
        algorithm=align_result.algorithm,
        orientation=align_result.orientation,
        score=align_result.score,
        alignment_length=align_result.alignment_length,
        identity_percent=align_result.identity_percent,
        similarity_percent=align_result.similarity_percent,
        gap_percent=align_result.gap_percent,
        matches=align_result.matches,
        mismatches=align_result.mismatches,
        gaps=align_result.gaps,
        gap_openings=align_result.gap_openings,
        gap_extensions=align_result.gap_extensions,
        coverage_a_percent=align_result.coverage_a_percent,
        coverage_b_percent=align_result.coverage_b_percent,
        aligned_sequence_a=align_result.aligned_sequence_a,
        aligned_sequence_b=align_result.aligned_sequence_b,
        sequence_a_start=align_result.seq_a_start_1based,
        sequence_a_end=align_result.seq_a_end_1based,
        sequence_b_start=align_result.seq_b_start_1based,
        sequence_b_end=align_result.seq_b_end_1based,
        scoring_parameters=scoring_params,
        position_map=result_dict.get("position_map", []),
        conserved_regions=result_dict.get("conserved_regions", []),
        variable_regions=result_dict.get("variable_regions", []),
        differences_a_to_b=result_dict.get("differences_a_to_b", []),
        differences_b_to_a=result_dict.get("differences_b_to_a", []),
        reverse_complement_comparison=result_dict.get("reverse_complement_comparison"),
        software_version=settings.APP_VERSION,
        created_at=now_iso,
    )


# ============================================================================
# Endpoint 4: FASTA File Upload (Baseline)
# ============================================================================

@router.post("/upload", response_model=SequenceAnalyzeResponse)
async def upload_fasta(
    file: UploadFile = File(...),
    db: AsyncSession = Depends(get_db),
) -> SequenceAnalyzeResponse:
    """Accept a FASTA file upload and analyze the first record (Baseline)."""
    if file.size and file.size > settings.MAX_UPLOAD_SIZE_BYTES:
        raise HTTPException(status_code=413, detail="File exceeds 10 MB upload limit.")

    content = await file.read()
    try:
        text = content.decode("utf-8")
    except UnicodeDecodeError:
        try:
            text = content.decode("latin-1")
        except Exception:
            raise HTTPException(status_code=400, detail="File encoding not recognized. Please upload a UTF-8 text file.")

    request = SequenceAnalyzeRequest(sequence_text=text, input_type="fasta")
    return await analyze_sequence(request, db)


# ============================================================================
# Endpoint 5: Get Stored Advanced Analysis by Analysis ID
# ============================================================================

@router.get("/analysis/advanced/{analysis_id}")
async def get_advanced_analysis(analysis_id: str, db: AsyncSession = Depends(get_db)):
    """Retrieve a stored Advanced Sequence Analysis run by analysis ID."""
    record = await db.get(SequenceAdvancedAnalysis, analysis_id)
    if not record:
        raise HTTPException(status_code=404, detail=f"Advanced sequence analysis '{analysis_id}' not found.")
    return {
        "analysis_id": record.id,
        "sequence_id": record.sequence_id,
        "sequence_hash": record.sequence_hash,
        "analysis_method": record.analysis_method,
        "parameters": record.parameters,
        "results": record.results_json,
        "software_version": record.software_version,
        "biopython_version": record.biopython_version,
        "created_at": record.created_at.isoformat() if record.created_at else None,
    }


# ============================================================================
# Endpoint 6: Get Stored Alignment by Alignment ID
# ============================================================================

@router.get("/alignment/{alignment_id}")
async def get_alignment(alignment_id: str, db: AsyncSession = Depends(get_db)):
    """Retrieve a stored Pairwise Alignment run by alignment ID."""
    record = await db.get(SequenceAlignment, alignment_id)
    if not record:
        raise HTTPException(status_code=404, detail=f"Alignment '{alignment_id}' not found.")
    return {
        "alignment_id": record.id,
        "sequence_a_id": record.sequence_a_id,
        "sequence_b_id": record.sequence_b_id,
        "sequence_a_hash": record.sequence_a_hash,
        "sequence_b_hash": record.sequence_b_hash,
        "alignment_type": record.alignment_type,
        "algorithm": record.algorithm,
        "orientation": record.orientation,
        "scoring_parameters": record.scoring_parameters,
        "score": record.score,
        "alignment_length": record.alignment_length,
        "identity_percent": record.identity_percent,
        "similarity_percent": record.similarity_percent,
        "gap_percent": record.gap_percent,
        "matches": record.matches,
        "mismatches": record.mismatches,
        "gaps": record.gaps,
        "gap_openings": record.gap_openings,
        "gap_extensions": record.gap_extensions,
        "aligned_sequence_a": record.aligned_sequence_a,
        "aligned_sequence_b": record.aligned_sequence_b,
        "position_map": record.position_map_json,
        "conserved_regions": record.conserved_regions_json,
        "variable_regions": record.variable_regions_json,
        "differences_a_to_b": record.differences_a_to_b_json,
        "differences_b_to_a": record.differences_b_to_a_json,
        "software_version": record.software_version,
        "created_at": record.created_at.isoformat() if record.created_at else None,
    }


# ============================================================================
# Endpoint 8: Retrieve Nucleotide Sequence by NCBI Accession
# ============================================================================

@router.get("/ncbi/{accession}", response_model=NcbiSequenceResponse)
async def fetch_ncbi_sequence(accession: str):
    """
    Retrieve a nucleotide sequence from NCBI by accession number.

    Fetches the real sequence from NCBI Entrez Nucleotide database.
    Returns the accession, FASTA data, metadata, and retrieval provenance.
    """
    # Store original accession for response
    original_accession = accession

    # Validate accession format
    if accession is None or not isinstance(accession, str) or not accession.strip():
        raise HTTPException(status_code=400, detail="Accession must be a non-empty string")

    accession = accession.strip()

    # Basic accession format validation (allowing common patterns)
    if not _is_valid_ncbi_accession(accession):
        raise HTTPException(
            status_code=400,
            detail=f"Invalid NCBI accession format: '{accession}'. "
                   f"Expected formats like 'NM_001234', 'NR_001234', 'NG_001234', "
                   f"'NC_000001', 'XM_001234', 'XR_001234', 'YP_001234', etc."
        )

    try:
        # Fetch from NCBI using Biopython Entrez off the event loop with configured contact email
        def _fetch_entrez() -> str:
            if not getattr(Entrez, "email", None):
                Entrez.email = get_settings().NCBI_EMAIL
            handle = Entrez.efetch(
                db="nucleotide",
                id=accession,
                rettype="fasta",
                retmode="text",
                timeout=10.0  # 10 second timeout
            )
            try:
                return handle.read()
            finally:
                handle.close()

        fasta_data = await asyncio.to_thread(_fetch_entrez)

        # Check if we got valid data
        if not fasta_data or not fasta_data.strip():
            raise HTTPException(
                status_code=404,
                detail=f"No sequence data found for accession '{accession}'"
            )

        # Parse the FASTA data
        lines = fasta_data.strip().splitlines()
        if not lines or not lines[0].startswith(">"):
            raise HTTPException(
                status_code=502,
                detail=f"Invalid FASTA response from NCBI for accession '{accession}'"
            )

        header = lines[0][1:]  # Remove the '>'
        sequence_lines = lines[1:] if len(lines) > 1 else []
        sequence = "".join(sequence_lines)

        # Parse header to extract description
        parts = header.split(None, 1)
        accession_from_header = parts[0] if parts else header
        description = parts[1] if len(parts) > 1 else ""

        # Validate and normalize the sequence using existing conventions
        validation_result = validate_sequence(sequence)
        if not validation_result.is_valid:
            raise HTTPException(
                status_code=502,
                detail=f"Retrieved sequence for accession '{accession}' failed validation: "
                       f"{', '.join(validation_result.errors)}"
            )

        clean_sequence = validation_result.clean_sequence
        stats = compute_statistics(clean_sequence) if clean_sequence else None

        # Prepare response
        response = NcbiSequenceResponse(
            accession=original_accession,
            fasta_header=header,
            description=description,
            sequence=sequence,
            clean_sequence=clean_sequence,
            length=stats.length if stats else None,
            gc_percent=stats.gc_percent if stats else None,
            at_percent=stats.at_percent if stats else None,
            sequence_hash=stats.sequence_hash if stats else None,
            source_database="Nucleotide",
            retrieval_provenance=f"NCBI Entrez efetch (nucleotide) - {datetime.now(timezone.utc).isoformat()}",
            validation_warnings=validation_result.warnings,
            validation_errors=validation_result.errors,
            normalization_notes=validation_result.normalization_notes
        )

        return response

    except HTTPException:
        # Re-raise HTTP exceptions as-is
        raise
    except TimeoutError as e:
        raise HTTPException(
            status_code=504,
            detail=f"Timeout retrieving sequence for accession '{accession}' from NCBI"
        )
    except Exception as e:
        # Handle network errors, timeouts, etc.
        if "timeout" in str(e).lower():
            raise HTTPException(
                status_code=504,
                detail=f"Timeout retrieving sequence for accession '{accession}' from NCBI"
            )
        else:
            raise HTTPException(
                status_code=502,
                detail=f"Failed to retrieve sequence for accession '{accession}' from NCBI: {str(e)}"
            )


def _is_valid_ncbi_accession(accession: str) -> bool:
    """
    Validate NCBI accession format.

    Common nucleotide accession patterns:
    - NM_ (mRNA), NR_ (non-coding RNA), NG_ (genomic)
    - NC_ (chromosome), NT_ (contig), NW_ (whole genome shotgun)
    - XM_ (model mRNA), XR_ (model non-coding), XT_ (model transcript)
    - NP_ (protein), XP_ (model protein) - but we focus on nucleotide
    - AP_, AJ_, AK_, AL_, AM_, AL_ (various older formats)
    - Generally: [A-Z]{2,4}_[0-9]+ or [A-Z][0-9]{5} (legacy) or [A-Z]{2}[0-9]{6} (newer)

    This is a basic format check - actual validity is determined by NCBI.
    """
    if not accession or not isinstance(accession, str):
        return False

    accession = accession.strip().upper()
    if not accession:
        return False

    # Common patterns for nucleotide accessions
    patterns = [
        r'^[A-Z]{2,4}_[0-9]+$',           # NM_001234, NG_001234, etc.
        r'^[A-Z][0-9]{5}$',               # Legacy format like A00001
        r'^[A-Z]{2}[0-9]{6}$',            # Newer format like MN000001
        r'^[A-Z]{1}[0-9]{5}[A-Z]?$',      # Another legacy variant
    ]

    return any(re.match(pattern, accession) for pattern in patterns)


# ============================================================================
# Endpoint 7: Get Stored Baseline Sequence by Sequence ID
# ============================================================================

@router.get("/{sequence_id}")
async def get_sequence(sequence_id: str, db: AsyncSession = Depends(get_db)):
    """Retrieve a stored sequence entity by sequence ID (Baseline)."""
    seq = await db.get(Sequence, sequence_id)
    if not seq:
        raise HTTPException(status_code=404, detail="Sequence not found.")
    return {
        "id": seq.id,
        "length": seq.length,
        "sequence_hash": seq.sequence_hash,
        "input_type": seq.input_type,
        "fasta_header": seq.fasta_header,
        "created_at": seq.created_at,
        "clean_sequence": seq.clean_sequence,
    }
    """
    Retrieve a nucleotide sequence from NCBI by accession number.

    Fetches the real sequence from NCBI Entrez Nucleotide database.
    Returns the accession, FASTA data, metadata, and retrieval provenance.
    """
    # Validate accession format
    if not accession or not isinstance(accession, str):
        raise HTTPException(status_code=400, detail="Accession must be a non-empty string")

    accession = accession.strip()
    if not accession:
        raise HTTPException(status_code=400, detail="Accession cannot be empty")

    # Basic accession format validation (allowing common patterns)
    if not _is_valid_ncbi_accession(accession):
        raise HTTPException(
            status_code=400,
            detail=f"Invalid NCBI accession format: '{accession}'. "
                   f"Expected formats like 'NM_001234', 'NR_001234', 'NG_001234', "
                   f"'NC_000001', 'XM_001234', 'XR_001234', 'YP_001234', etc."
        )

    try:
        # Fetch from NCBI using Biopython Entrez off the event loop with configured contact email
        def _fetch_entrez() -> str:
            if not getattr(Entrez, "email", None):
                Entrez.email = get_settings().NCBI_EMAIL
            handle = Entrez.efetch(
                db="nucleotide",
                id=accession,
                rettype="fasta",
                retmode="text",
                timeout=10.0  # 10 second timeout
            )
            try:
                return handle.read()
            finally:
                handle.close()

        fasta_data = await asyncio.to_thread(_fetch_entrez)

        # Check if we got valid data
        if not fasta_data or not fasta_data.strip():
            raise HTTPException(
                status_code=404,
                detail=f"No sequence data found for accession '{accession}'"
            )

        # Parse the FASTA data
        lines = fasta_data.strip().splitlines()
        if not lines or not lines[0].startswith(">"):
            raise HTTPException(
                status_code=502,
                detail=f"Invalid FASTA response from NCBI for accession '{accession}'"
            )

        header = lines[0][1:]  # Remove the '>'
        sequence_lines = lines[1:] if len(lines) > 1 else []
        sequence = "".join(sequence_lines)

        # Parse header to extract description
        parts = header.split(None, 1)
        accession_from_header = parts[0] if parts else header
        description = parts[1] if len(parts) > 1 else ""

        # Validate and normalize the sequence using existing conventions
        validation_result = validate_sequence(sequence)
        if not validation_result.is_valid:
            raise HTTPException(
                status_code=502,
                detail=f"Retrieved sequence for accession '{accession}' failed validation: "
                       f"{', '.join(validation_result.errors)}"
            )

        clean_sequence = validation_result.clean_sequence
        stats = compute_statistics(clean_sequence) if clean_sequence else None

        # Prepare response
        response = NcbiSequenceResponse(
            accession=accession,
            fasta_header=header,
            description=description,
            sequence=sequence,
            clean_sequence=clean_sequence,
            length=stats.length if stats else None,
            gc_percent=stats.gc_percent if stats else None,
            at_percent=stats.at_percent if stats else None,
            sequence_hash=stats.sequence_hash if stats else None,
            source_database="Nucleotide",
            retrieval_provenance=f"NCBI Entrez efetch (nucleotide) - {datetime.now(timezone.utc).isoformat()}",
            validation_warnings=validation_result.warnings,
            validation_errors=validation_result.errors,
            normalization_notes=validation_result.normalization_notes
        )

        return response

    except HTTPException:
        # Re-raise HTTP exceptions as-is
        raise
    except Exception as e:
        # Handle network errors, timeouts, etc.
        if "timeout" in str(e).lower():
            raise HTTPException(
                status_code=504,
                detail=f"Timeout retrieving sequence for accession '{accession}' from NCBI"
            )
        else:
            raise HTTPException(
                status_code=502,
                detail=f"Failed to retrieve sequence for accession '{accession}' from NCBI: {str(e)}"
            )