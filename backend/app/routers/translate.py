"""
Translation API router — six-frame translation, advanced ORF landscape, and comparative translation.
The Reading Frame v2.
"""

from __future__ import annotations

import asyncio
import uuid
from dataclasses import asdict
from typing import Optional

from fastapi import APIRouter, Depends, HTTPException
from pydantic import BaseModel, Field
from sqlalchemy.ext.asyncio import AsyncSession
from sqlalchemy import select

from app.database import get_db
from app.models import Sequence, Translation, ORFCandidate, TranslationAdvancedAnalysis
from app.bio.translation import (
    translate_six_frames,
    get_available_genetic_codes,
    get_codon_usage,
)
from app.bio.translation_advanced import (
    compute_master_advanced_translation,
    compare_multiple_genetic_codes,
    predict_variant_consequence,
    compare_translated_sequences,
    build_coordinate_map,
)
from app.config import get_settings
import Bio

router = APIRouter(prefix="/translate", tags=["translation"])
settings = get_settings()


# ---------------------------------------------------------------------------
# Request / Response Schemas
# ---------------------------------------------------------------------------

class TranslateRequest(BaseModel):
    sequence_text: Optional[str] = Field(None, description="Clean DNA sequence or FASTA")
    sequence_id: Optional[str] = Field(None, description="Pre-analyzed sequence ID (avoids re-parsing)")
    genetic_code_id: int = Field(default=1, ge=1, description="NCBI genetic code table ID")
    min_orf_length_aa: int = Field(default=30, ge=1, le=10000, description="Minimum ORF length in amino acids")


class FrameResult(BaseModel):
    frame: int
    strand: str
    frame_offset: int
    protein_sequence: str
    length_nt: int
    length_aa: int
    stop_codon_count: int


class ORFResult(BaseModel):
    orf_id: str
    frame: int
    strand: str
    nt_start: int
    nt_end: int
    nt_length: int
    aa_length: int
    start_codon: Optional[str]
    stop_codon: Optional[str]
    has_stop: bool
    protein_sequence: str


class TranslateResponse(BaseModel):
    translation_id: str
    sequence_id: str
    genetic_code_id: int
    genetic_code_name: str
    sequence_length: int
    min_orf_length_aa: int
    reverse_complement: str
    frames: list[FrameResult]
    orfs: list[ORFResult]
    orf_count: int


class CodonUsageRequest(BaseModel):
    sequence: str = Field(..., description="In-frame coding nucleotide sequence")
    genetic_code_id: int = Field(default=1, ge=1)


class AdvancedTranslateRequest(BaseModel):
    sequence_text: Optional[str] = Field(None, description="Raw nucleotide sequence or FASTA format")
    sequence_id: Optional[str] = Field(None, description="Pre-analyzed sequence entity ID")
    genetic_code_id: int = Field(default=1, ge=1, description="NCBI genetic code table ID (default: 1 Standard)")
    min_orf_length_aa: int = Field(default=30, ge=1, le=10000, description="Minimum ORF candidate length in amino acids")
    ranking_metric: str = Field(
        default="aa_length",
        description="ORF ranking priority ('aa_length', 'nt_length', 'position', 'gc_content', 'canonical_start_length')"
    )
    allow_alternative_starts: bool = Field(default=False, description="Include alternative non-canonical start codons from NCBI table")
    is_circular: bool = Field(default=False, description="Enable coordinate wrapping across sequence origin for circular genomes/plasmids")
    compare_genetic_codes: Optional[list[int]] = Field(default=None, description="List of NCBI genetic codes for cross-code matrix comparison")
    bin_size: int = Field(default=50, ge=5, le=5000, description="Bin size in base pairs for GC density profiling")


class GeneticCodeCompareRequest(BaseModel):
    sequence: str = Field(..., min_length=3, description="In-frame nucleotide coding sequence")
    genetic_code_ids: list[int] = Field(default=[1, 2, 4, 11], description="List of 2+ NCBI genetic code table IDs")


class VariantConsequenceRequest(BaseModel):
    sequence: str = Field(..., min_length=3, description="Reference DNA nucleotide sequence")
    position_1based: int = Field(..., ge=1, description="1-based nucleotide mutation position")
    ref_allele: str = Field(..., description="Reference allele nucleotide(s)")
    alt_allele: str = Field(..., description="Mutant/alternate allele nucleotide(s)")
    genetic_code_id: int = Field(default=1, ge=1, description="NCBI genetic code table ID")
    frame: int = Field(default=1, description="Reading frame (+1, +2, +3, -1, -2, -3)")


class ComparativeTranslationRequest(BaseModel):
    sequence_a: str = Field(..., min_length=3, description="DNA sequence A")
    sequence_b: str = Field(..., min_length=3, description="DNA sequence B")
    genetic_code_id: int = Field(default=1, ge=1, description="NCBI genetic code table ID")
    frame: int = Field(default=1, description="Reading frame (+1, +2, +3, -1, -2, -3)")


class CoordinateMapRequest(BaseModel):
    sequence: str = Field(..., min_length=3, description="DNA sequence")
    frame: int = Field(default=1, description="Reading frame (+1, +2, +3, -1, -2, -3)")
    genetic_code_id: int = Field(default=1, ge=1, description="NCBI genetic code table ID")


# ---------------------------------------------------------------------------
# API Endpoints
# ---------------------------------------------------------------------------

@router.get("/genetic-codes")
async def list_genetic_codes() -> list[dict]:
    """Return all available NCBI genetic codes from Biopython."""
    return get_available_genetic_codes()


@router.post("/advanced")
async def translate_sequence_advanced(
    request: AdvancedTranslateRequest,
    db: AsyncSession = Depends(get_db),
) -> dict:
    """
    Perform comprehensive Advanced Six-Frame Translation and ORF Landscape Analysis.
    Calculates deterministic ORF classification, quality metrics (MW, pI),
    overlapping ORF graphs, six-frame visualization tracks, binned GC density,
    Relative Synonymous Codon Usage (RSCU), positional GC composition (GC1/GC2/GC3/GC3s),
    and coordinate mapping.
    """
    if request.sequence_id:
        seq_obj = await db.get(Sequence, request.sequence_id)
        if not seq_obj:
            raise HTTPException(status_code=404, detail="Sequence not found. Analyze the sequence first.")
        clean_seq = seq_obj.clean_sequence
        seq_id = seq_obj.id
        seq_hash = seq_obj.sequence_hash
    else:
        if not request.sequence_text:
            raise HTTPException(status_code=422, detail="Either sequence_text or sequence_id must be provided.")
        from app.bio.sequence import validate_sequence, compute_statistics
        validation = validate_sequence(request.sequence_text)
        if not validation.is_valid and not validation.clean_sequence:
            raise HTTPException(
                status_code=422,
                detail={
                    "message": "Sequence validation failed.",
                    "errors": validation.errors,
                    "warnings": validation.warnings,
                }
            )
        clean_seq = validation.clean_sequence
        stats = compute_statistics(clean_seq)
        seq_hash = stats.sequence_hash

        existing = await db.scalar(
            select(Sequence).where(Sequence.sequence_hash == seq_hash)
        )
        if existing:
            seq_id = existing.id
        else:
            seq_id = str(uuid.uuid4())
            seq_obj = Sequence(
                id=seq_id,
                clean_sequence=clean_seq,
                sequence_hash=seq_hash,
                length=stats.length,
                sequence_type="dna",
                input_type="raw",
            )
            db.add(seq_obj)

    if len(clean_seq) < 3:
        raise HTTPException(
            status_code=422,
            detail="Sequence must be at least 3 nucleotides long for translation."
        )

    if len(clean_seq) > settings.MAX_SEQUENCE_LENGTH:
        raise HTTPException(status_code=413, detail="Sequence too large for translation.")

    try:
        master_res = await asyncio.to_thread(
            compute_master_advanced_translation,
            sequence=clean_seq,
            genetic_code_id=request.genetic_code_id,
            min_orf_length_aa=request.min_orf_length_aa,
            ranking_metric=request.ranking_metric,
            allow_alternative_starts=request.allow_alternative_starts,
            is_circular=request.is_circular,
            compare_genetic_codes=request.compare_genetic_codes,
            bin_size=request.bin_size,
        )
    except ValueError as e:
        raise HTTPException(status_code=422, detail=str(e))

    res_dict = asdict(master_res)
    analysis_id = str(uuid.uuid4())

    analysis_record = TranslationAdvancedAnalysis(
        id=analysis_id,
        sequence_id=seq_id,
        sequence_hash=seq_hash,
        genetic_code_id=request.genetic_code_id,
        genetic_code_name=master_res.genetic_code_name,
        is_circular=request.is_circular,
        min_orf_length_nt=request.min_orf_length_aa * 3,
        min_orf_length_aa=request.min_orf_length_aa,
        start_codon_mode="canonical_and_alternative" if request.allow_alternative_starts else "canonical_only",
        parameters=request.model_dump(),
        results_json=res_dict,
        orf_count=master_res.orf_count,
        complete_orf_count=master_res.complete_orf_count,
        longest_orf_aa=master_res.longest_orf_aa,
        software_version=settings.APP_VERSION,
        biopython_version=Bio.__version__,
    )
    db.add(analysis_record)

    return {
        "analysis_id": analysis_id,
        "sequence_id": seq_id,
        "sequence_hash": seq_hash,
        **res_dict,
    }


@router.get("/advanced/{analysis_id}")
async def get_advanced_translation(
    analysis_id: str,
    db: AsyncSession = Depends(get_db),
) -> dict:
    """Retrieve a stored Advanced Translation analysis record by ID."""
    analysis = await db.get(TranslationAdvancedAnalysis, analysis_id)
    if not analysis:
        raise HTTPException(status_code=404, detail="Advanced translation analysis record not found.")

    return {
        "analysis_id": analysis.id,
        "sequence_id": analysis.sequence_id,
        "sequence_hash": analysis.sequence_hash,
        "genetic_code_id": analysis.genetic_code_id,
        "genetic_code_name": analysis.genetic_code_name,
        "is_circular": analysis.is_circular,
        "parameters": analysis.parameters,
        "summary": {
            "orf_count": analysis.orf_count,
            "complete_orf_count": analysis.complete_orf_count,
            "longest_orf_aa": analysis.longest_orf_aa,
        },
        "results": analysis.results_json,
        "software_version": analysis.software_version,
        "biopython_version": analysis.biopython_version,
        "created_at": analysis.created_at,
    }


@router.post("/genetic-code-compare")
async def compare_genetic_codes_endpoint(
    request: GeneticCodeCompareRequest,
) -> dict:
    """
    Compare sequence translation across multiple NCBI genetic codes.
    Builds codon-by-codon comparison matrix, detecting residue differences,
    gained stops, lost stops, and pairwise concordance percentages.
    """
    from app.bio.sequence import validate_sequence
    val = validate_sequence(request.sequence)
    if not val.is_valid and not val.clean_sequence:
        raise HTTPException(status_code=422, detail="Invalid sequence for genetic code comparison.")
    clean_seq = val.clean_sequence
    if len(clean_seq) < 3:
        raise HTTPException(status_code=422, detail="Sequence must be at least 3 nucleotides.")

    try:
        res = compare_multiple_genetic_codes(
            sequence=clean_seq,
            genetic_code_ids=request.genetic_code_ids,
        )
    except ValueError as e:
        raise HTTPException(status_code=422, detail=str(e))

    return asdict(res)


@router.post("/consequence")
async def predict_consequence_endpoint(
    request: VariantConsequenceRequest,
) -> dict:
    """
    In-silico variant consequence prediction on translation.
    Generates HGVS c. and p. nomenclature and classifies mutations into
    SYNONYMOUS, MISSENSE, NONSENSE, START_LOSS, STOP_LOSS, FRAMESHIFT,
    INFRAME_INSERTION, or INFRAME_DELETION.
    """
    from app.bio.sequence import validate_sequence
    val = validate_sequence(request.sequence)
    if not val.is_valid and not val.clean_sequence:
        raise HTTPException(status_code=422, detail="Invalid reference sequence.")
    clean_seq = val.clean_sequence

    if request.position_1based < 1 or request.position_1based > len(clean_seq):
        raise HTTPException(
            status_code=422,
            detail=f"Mutation position {request.position_1based} is out of bounds (1..{len(clean_seq)})."
        )

    try:
        res = predict_variant_consequence(
            sequence=clean_seq,
            position_1based=request.position_1based,
            ref_allele=request.ref_allele,
            alt_allele=request.alt_allele,
            genetic_code_id=request.genetic_code_id,
            frame=request.frame,
        )
    except ValueError as e:
        raise HTTPException(status_code=422, detail=str(e))

    return asdict(res)


@router.post("/compare")
async def comparative_translation_endpoint(
    request: ComparativeTranslationRequest,
) -> dict:
    """
    Comparative translation of two DNA sequences.
    Aligns translated protein products and reports synonymous vs. nonsynonymous substitutions,
    frameshifts, and in-frame indels.
    """
    from app.bio.sequence import validate_sequence
    val_a = validate_sequence(request.sequence_a)
    val_b = validate_sequence(request.sequence_b)
    if not val_a.clean_sequence or not val_b.clean_sequence:
        raise HTTPException(status_code=422, detail="Invalid input sequences for comparative translation.")

    try:
        res = compare_translated_sequences(
            sequence_a=val_a.clean_sequence,
            sequence_b=val_b.clean_sequence,
            genetic_code_id=request.genetic_code_id,
            frame=request.frame,
        )
    except ValueError as e:
        raise HTTPException(status_code=422, detail=str(e))

    return asdict(res)


@router.post("/coordinate-map")
async def coordinate_map_endpoint(
    request: CoordinateMapRequest,
) -> list[dict]:
    """
    Generate fine-grained column mapping between nucleotide triplets and translated amino acid residues.
    """
    from app.bio.sequence import validate_sequence
    val = validate_sequence(request.sequence)
    if not val.clean_sequence:
        raise HTTPException(status_code=422, detail="Invalid sequence for coordinate mapping.")

    try:
        res = build_coordinate_map(
            sequence=val.clean_sequence,
            frame=request.frame,
            genetic_code_id=request.genetic_code_id,
        )
    except ValueError as e:
        raise HTTPException(status_code=422, detail=str(e))

    return [asdict(item) for item in res]


@router.post("/codon-usage")
async def codon_usage(request: CodonUsageRequest) -> list[dict]:
    """Compute codon usage statistics for a coding sequence."""
    if len(request.sequence) < 3:
        raise HTTPException(status_code=422, detail="Sequence must be at least 3 nucleotides.")
    return get_codon_usage(request.sequence, request.genetic_code_id)


@router.post("", response_model=TranslateResponse)
async def translate_sequence(
    request: TranslateRequest,
    db: AsyncSession = Depends(get_db),
) -> TranslateResponse:
    """
    Perform six-frame translation and ORF detection (Baseline endpoint).
    Accepts raw sequence text or references a previously analyzed sequence by ID.
    """
    if request.sequence_id:
        seq_obj = await db.get(Sequence, request.sequence_id)
        if not seq_obj:
            raise HTTPException(status_code=404, detail="Sequence not found. Analyze the sequence first.")
        clean_seq = seq_obj.clean_sequence
        seq_id = seq_obj.id
    else:
        from app.bio.sequence import validate_sequence
        validation = validate_sequence(request.sequence_text)
        if not validation.is_valid and not validation.clean_sequence:
            raise HTTPException(
                status_code=422,
                detail={
                    "message": "Sequence validation failed.",
                    "errors": validation.errors,
                    "warnings": validation.warnings,
                }
            )
        clean_seq = validation.clean_sequence
        from app.bio.sequence import compute_statistics
        stats = compute_statistics(clean_seq)
        existing = await db.scalar(
            select(Sequence).where(Sequence.sequence_hash == stats.sequence_hash)
        )
        if existing:
            seq_id = existing.id
        else:
            seq_id = str(uuid.uuid4())
            seq_obj = Sequence(
                id=seq_id,
                clean_sequence=clean_seq,
                sequence_hash=stats.sequence_hash,
                length=stats.length,
                sequence_type="dna",
                input_type="raw",
            )
            db.add(seq_obj)

    if len(clean_seq) < 3:
        raise HTTPException(
            status_code=422,
            detail="Sequence must be at least 3 nucleotides long for translation."
        )

    if len(clean_seq) > settings.MAX_SEQUENCE_LENGTH:
        raise HTTPException(status_code=413, detail="Sequence too large for translation.")

    result = translate_six_frames(
        sequence=clean_seq,
        genetic_code_id=request.genetic_code_id,
        min_orf_length_aa=request.min_orf_length_aa,
    )

    translation_id = str(uuid.uuid4())
    frames_json = [
        {
            "frame": f.frame, "strand": f.strand, "frame_offset": f.frame_offset,
            "protein_sequence": f.protein_sequence, "length_nt": f.length_nt,
            "length_aa": f.length_aa, "stop_codon_count": f.stop_codon_count,
        }
        for f in result.frames
    ]
    orfs_json = [
        {
            "frame": o.frame, "strand": o.strand, "frame_offset": o.frame_offset,
            "nt_start": o.nt_start, "nt_end": o.nt_end, "nt_length": o.nt_length,
            "aa_length": o.aa_length, "start_codon": o.start_codon,
            "stop_codon": o.stop_codon, "has_stop": o.has_stop,
            "protein_sequence": o.protein_sequence,
        }
        for o in result.orfs
    ]

    trans_obj = Translation(
        id=translation_id,
        sequence_id=seq_id,
        genetic_code_id=request.genetic_code_id,
        genetic_code_name=result.genetic_code_name,
        min_orf_length_aa=request.min_orf_length_aa,
        orf_count=len(result.orfs),
        reverse_complement=result.reverse_complement,
        frames_json=frames_json,
        orfs_json=orfs_json,
        software_version=settings.APP_VERSION,
        biopython_version=Bio.__version__,
    )
    db.add(trans_obj)

    orf_id_map: dict[int, str] = {}
    for i, orf in enumerate(result.orfs):
        orf_id = str(uuid.uuid4())
        orf_id_map[i] = orf_id
        orf_obj = ORFCandidate(
            id=orf_id,
            translation_id=translation_id,
            sequence_id=seq_id,
            frame=orf.frame,
            strand=orf.strand,
            frame_offset=orf.frame_offset,
            nt_start=orf.nt_start,
            nt_end=orf.nt_end,
            nt_length=orf.nt_length,
            aa_length=orf.aa_length,
            start_codon=orf.start_codon,
            stop_codon=orf.stop_codon,
            has_stop=orf.has_stop,
            protein_sequence=orf.protein_sequence,
        )
        db.add(orf_obj)

    orf_results = [
        ORFResult(
            orf_id=orf_id_map[i],
            frame=orf.frame,
            strand=orf.strand,
            nt_start=orf.nt_start,
            nt_end=orf.nt_end,
            nt_length=orf.nt_length,
            aa_length=orf.aa_length,
            start_codon=orf.start_codon,
            stop_codon=orf.stop_codon,
            has_stop=orf.has_stop,
            protein_sequence=orf.protein_sequence,
        )
        for i, orf in enumerate(result.orfs)
    ]

    return TranslateResponse(
        translation_id=translation_id,
        sequence_id=seq_id,
        genetic_code_id=result.genetic_code_id,
        genetic_code_name=result.genetic_code_name,
        sequence_length=result.sequence_length,
        min_orf_length_aa=result.min_orf_length_aa,
        reverse_complement=result.reverse_complement,
        frames=[
            FrameResult(
                frame=f.frame, strand=f.strand, frame_offset=f.frame_offset,
                protein_sequence=f.protein_sequence, length_nt=f.length_nt,
                length_aa=f.length_aa, stop_codon_count=f.stop_codon_count,
            )
            for f in result.frames
        ],
        orfs=orf_results,
        orf_count=len(result.orfs),
    )


@router.get("/{translation_id}")
async def get_translation(translation_id: str, db: AsyncSession = Depends(get_db)):
    """Retrieve a stored baseline translation by ID."""
    trans = await db.get(Translation, translation_id)
    if not trans:
        raise HTTPException(status_code=404, detail="Translation not found.")
    return {
        "id": trans.id,
        "sequence_id": trans.sequence_id,
        "genetic_code_id": trans.genetic_code_id,
        "genetic_code_name": trans.genetic_code_name,
        "min_orf_length_aa": trans.min_orf_length_aa,
        "orf_count": trans.orf_count,
        "frames": trans.frames_json,
        "orfs": trans.orfs_json,
        "created_at": trans.created_at,
    }
