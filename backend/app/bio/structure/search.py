"""
Sequence-based structural search and multi-tier evidence ranking (Phase 3A).

Orchestrates asynchronous querying across the 5-Tier Structural Evidence Hierarchy:
  Tier 1: Experimental structures (RCSB PDB)
  Tier 2: High-accuracy predicted structures (AlphaFold DB)
  Tier 3: Repository homology models (SWISS-MODEL Repository)
  Tier 4: On-demand homology modeling (candidate template search)
  Tier 5: No suitable structure found

Maintains strict scientific separation without collapsing evidence tiers into a generic availability flag.
"""

from __future__ import annotations

import asyncio
import logging
from typing import Optional, List, Dict, Any
import httpx

from app.http_client import get_shared_http_client

from app.bio.structure.models import (
    StructuralEvidenceTier,
    StructureSearchStatus,
    StructureHit,
    StructureSearchResult,
    DISCLAIMER_EXPERIMENTAL,
    DISCLAIMER_ALPHAFOLD,
    DISCLAIMER_HOMOLOGY_REPOSITORY,
    DISCLAIMER_HOMOLOGY_ON_DEMAND,
)
from app.bio.structure.adapters import RCSBAdapter, AlphaFoldAdapter, SwissModelAdapter
from app.bio.protein import validate_protein_sequence

logger = logging.getLogger(__name__)


async def search_structures_across_tiers(
    sequence: str,
    uniprot_accession: Optional[str] = None,
    rcsb_adapter: Optional[RCSBAdapter] = None,
    alphafold_adapter: Optional[AlphaFoldAdapter] = None,
    swissmodel_adapter: Optional[SwissModelAdapter] = None,
    client: Optional[httpx.AsyncClient] = None,
) -> StructureSearchResult:
    """
    Search external structural databases across all evidence tiers and rank results hierarchically.
    """
    val = validate_protein_sequence(sequence)
    if not val.is_valid:
        return StructureSearchResult(
            query_length=len(sequence),
            status=StructureSearchStatus.QUERY_FAILED,
            primary_evidence_tier=StructuralEvidenceTier.TIER_5_NO_STRUCTURE,
            errors=val.errors if val.errors else ["Invalid protein sequence."],
        )
    clean_seq = val.clean_sequence

    rcsb = rcsb_adapter or RCSBAdapter()
    af = alphafold_adapter or AlphaFoldAdapter()
    sm = swissmodel_adapter or SwissModelAdapter()

    tier_1_hits: List[StructureHit] = []
    tier_2_hits: List[StructureHit] = []
    tier_3_hits: List[StructureHit] = []
    errors: List[str] = []
    warnings: List[str] = []
    disclaimers: List[str] = []

    # Query tasks
    async def _query_rcsb(c: httpx.AsyncClient):
        try:
            return await rcsb.search_by_sequence(clean_seq, client=c)
        except Exception as e:
            logger.error(f"RCSB PDB query error: {e}")
            errors.append(f"RCSB PDB sequence search encountered an issue: {str(e)}")
            return []

    async def _query_alphafold(c: httpx.AsyncClient):
        if not uniprot_accession:
            return None
        try:
            return await af.get_by_uniprot(uniprot_accession, client=c)
        except Exception as e:
            logger.error(f"AlphaFold DB query error: {e}")
            errors.append(f"AlphaFold DB query encountered an issue: {str(e)}")
            return None

    async def _query_swissmodel(c: httpx.AsyncClient):
        if not uniprot_accession:
            return []
        try:
            return await sm.get_by_uniprot(uniprot_accession, client=c)
        except Exception as e:
            logger.error(f"SWISS-MODEL Repository query error: {e}")
            errors.append(f"SWISS-MODEL query encountered an issue: {str(e)}")
            return []

    async def _run_all(c: httpx.AsyncClient):
        results = await asyncio.gather(
            _query_rcsb(c),
            _query_alphafold(c),
            _query_swissmodel(c),
            return_exceptions=True,
        )
        return results

    if client:
        results = await _run_all(client)
    else:
        c = await get_shared_http_client()
        results = await _run_all(c)

    # Process RCSB result
    if len(results) > 0 and not isinstance(results[0], Exception) and results[0]:
        tier_1_hits = results[0]  # type: ignore

    # Process AlphaFold result
    if len(results) > 1 and not isinstance(results[1], Exception) and results[1]:
        tier_2_hits = [results[1]]  # type: ignore

    # Process SWISS-MODEL result
    if len(results) > 2 and not isinstance(results[2], Exception) and results[2]:
        tier_3_hits = results[2]  # type: ignore

    # Determine primary evidence tier and best match
    primary_tier = StructuralEvidenceTier.TIER_5_NO_STRUCTURE
    status = StructureSearchStatus.NO_MATCH_FOUND
    best_match: Optional[StructureHit] = None

    if tier_1_hits:
        primary_tier = StructuralEvidenceTier.TIER_1_EXPERIMENTAL
        status = StructureSearchStatus.FOUND_EXPERIMENTAL
        best_match = tier_1_hits[0]
        disclaimers.append(DISCLAIMER_EXPERIMENTAL)
    elif tier_2_hits:
        primary_tier = StructuralEvidenceTier.TIER_2_PREDICTED_ALPHAFOLD
        status = StructureSearchStatus.FOUND_PREDICTED
        best_match = tier_2_hits[0]
        disclaimers.append(DISCLAIMER_ALPHAFOLD)
    elif tier_3_hits:
        primary_tier = StructuralEvidenceTier.TIER_3_HOMOLOGY_REPOSITORY
        status = StructureSearchStatus.FOUND_HOMOLOGY_MODEL
        best_match = tier_3_hits[0]
        disclaimers.append(DISCLAIMER_HOMOLOGY_REPOSITORY)
    else:
        primary_tier = StructuralEvidenceTier.TIER_5_NO_STRUCTURE
        status = StructureSearchStatus.NO_MATCH_FOUND
        warnings.append(
            "No experimental or repository structures found. On-demand homology modeling (Tier 4) may be initiated."
        )

    # Add warnings for incomplete coverage if applicable
    if best_match and best_match.sequence_coverage_percent is not None and best_match.sequence_coverage_percent < 70.0:
        warnings.append(
            f"Best match {best_match.structure_id} covers only {best_match.sequence_coverage_percent:.1f}% of query sequence."
        )

    return StructureSearchResult(
        query_length=len(clean_seq),
        status=status,
        primary_evidence_tier=primary_tier,
        best_match=best_match,
        tier_1_experimental=tier_1_hits,
        tier_2_predicted=tier_2_hits,
        tier_3_homology=tier_3_hits,
        errors=errors,
        warnings=warnings,
        disclaimers=disclaimers,
    )
