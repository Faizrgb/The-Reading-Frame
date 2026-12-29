"""
History API router — analysis history across all tools.
"""

from __future__ import annotations

from fastapi import APIRouter, Depends, Query
from sqlalchemy.ext.asyncio import AsyncSession
from sqlalchemy import select, desc

from app.database import get_db
from app.models import SequenceAnalysis, Translation, ProteinAnalysis, Sequence, Protein
from app.config import get_settings

router = APIRouter(prefix="/history", tags=["history"])
settings = get_settings()


@router.get("")
async def get_history(
    limit: int = Query(default=50, ge=1, le=100),
    db: AsyncSession = Depends(get_db),
):
    """
    Return recent analyses across all three tools, ordered by most recent.
    """
    # Sequence analyses
    seq_analyses = (await db.execute(
        select(SequenceAnalysis, Sequence)
        .join(Sequence, SequenceAnalysis.sequence_id == Sequence.id)
        .order_by(desc(SequenceAnalysis.created_at))
        .limit(limit)
    )).all()

    # Translations
    translations = (await db.execute(
        select(Translation)
        .order_by(desc(Translation.created_at))
        .limit(limit)
    )).scalars().all()

    # Protein analyses
    protein_analyses = (await db.execute(
        select(ProteinAnalysis, Protein)
        .join(Protein, ProteinAnalysis.protein_id == Protein.id)
        .order_by(desc(ProteinAnalysis.created_at))
        .limit(limit)
    )).all()

    entries = []

    for sa, seq in seq_analyses:
        entries.append({
            "type": "sequence_analysis",
            "id": sa.id,
            "sequence_id": sa.sequence_id,
            "sequence_length": sa.length,
            "gc_percent": sa.gc_percent,
            "is_valid": sa.is_valid,
            "fasta_id": seq.fasta_id,
            "created_at": sa.created_at,
        })

    for tr in translations:
        entries.append({
            "type": "translation",
            "id": tr.id,
            "sequence_id": tr.sequence_id,
            "genetic_code_id": tr.genetic_code_id,
            "genetic_code_name": tr.genetic_code_name,
            "orf_count": tr.orf_count,
            "min_orf_length_aa": tr.min_orf_length_aa,
            "created_at": tr.created_at,
        })

    for pa, prot in protein_analyses:
        entries.append({
            "type": "protein_analysis",
            "id": pa.id,
            "protein_id": pa.protein_id,
            "protein_length": prot.length,
            "molecular_weight": pa.molecular_weight,
            "theoretical_pi": pa.theoretical_pi,
            "instability_class": pa.instability_class,
            "source_type": prot.source_type,
            "label": prot.label,
            "created_at": pa.created_at,
        })

    # Sort all entries by created_at descending
    entries.sort(key=lambda e: e["created_at"], reverse=True)
    return entries[:limit]
