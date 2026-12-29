"""
API Router for Structural Bioinformatics (Phase 3A).

Exposes endpoints for:
- 5-Tier Structural Evidence Hierarchy search & ranking
- Macromolecular structure (PDB & mmCIF) syntax validation
- Homology template evaluation & Needleman-Wunsch composite ranking
- On-demand homology modeling job submission & lifecycle management
- Structure persistence linked to Protein entities
"""

from __future__ import annotations

import logging
from typing import Optional, List, Dict, Any
from fastapi import APIRouter, Depends, HTTPException, Response, status
from pydantic import BaseModel, Field
from sqlalchemy.ext.asyncio import AsyncSession
from sqlalchemy import select

from app.database import get_db
from app.models import Protein, ProteinStructure
from app.bio.structure.models import (
    StructuralEvidenceTier,
    StructureSearchStatus,
    ModellingLifecycleStatus,
    StructureHit,
    StructureSearchResult,
    HomologyTemplateCandidate,
    HomologyModelJobRequest,
    HomologyModelJobResponse,
    StructureValidationResult,
    DISCLAIMER_EXPERIMENTAL,
    DISCLAIMER_ALPHAFOLD,
    DISCLAIMER_HOMOLOGY_REPOSITORY,
    DISCLAIMER_HOMOLOGY_ON_DEMAND,
)
from app.bio.structure.validation import validate_structure_content
from app.bio.structure.homology import (
    evaluate_homology_template,
    global_homology_manager,
)
from app.bio.structure.homology_v2 import (
    HomologyV2JobSubmitRequest,
    HomologyV2JobSummaryResponse,
    HomologyV2JobStatusResponse,
    HomologyV2ModellingReport,
    HomologyV2BenchmarkRequest,
    TemplatePreparationError,
    InvalidPDBIdentifierError,
    TemplateNotFoundError,
    TemplateChainNotFoundError,
    IncompatibleAlignmentError,
    global_homology_manager_v2,
)
from app.bio.structure.search import search_structures_across_tiers
from app.bio.protein import validate_protein_sequence

logger = logging.getLogger(__name__)

router = APIRouter(prefix="/structures", tags=["Structural Bioinformatics"])


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  Request / Response Schemas                                                  ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

class StructureSearchRequest(BaseModel):
    sequence: str = Field(..., description="Protein amino acid sequence")
    uniprot_accession: Optional[str] = Field(None, description="Optional UniProt accession for AlphaFold/SWISS-MODEL")


class StructureValidateRequest(BaseModel):
    content: str = Field(..., description="Raw coordinate text in PDB or mmCIF format")
    format_hint: Optional[str] = Field(None, description="Optional format hint: pdb or cif")


class TemplateEvaluateRequest(BaseModel):
    target_sequence: str = Field(..., description="Target protein sequence")
    template_sequence: str = Field(..., description="Candidate template sequence")
    template_id: str = Field(..., description="Template ID (e.g. 1CRN_A)")
    pdb_id: str = Field(..., description="4-letter PDB code")
    chain_id: Optional[str] = Field("A", description="PDB Chain ID")
    title: Optional[str] = Field("PDB Template", description="PDB Title")
    organism: Optional[str] = Field(None, description="Source organism")
    experimental_method: Optional[str] = Field("X-RAY DIFFRACTION", description="Experimental method")
    resolution_angstrom: Optional[float] = Field(None, description="Resolution in Å")


class StructurePersistRequest(BaseModel):
    protein_id: Optional[str] = Field(None, description="Optional associated Protein ID")
    structure_id: str = Field(..., description="Unique structure ID")
    evidence_tier: StructuralEvidenceTier = Field(..., description="5-tier evidence classification")
    resource: str = Field(..., description="Source resource or engine")
    is_experimental: bool = Field(False, description="True if experimentally determined")
    title: Optional[str] = Field(None, description="Structure title")
    chain_id: Optional[str] = Field("A", description="Chain ID")
    organism: Optional[str] = Field(None, description="Source organism")
    format: Optional[str] = Field("pdb", description="pdb or cif")
    resolution_angstrom: Optional[float] = Field(None)
    experimental_method: Optional[str] = Field(None)
    mean_plddt: Optional[float] = Field(None)
    qmean_score: Optional[float] = Field(None)
    sequence_identity_percent: Optional[float] = Field(None)
    sequence_coverage_percent: Optional[float] = Field(None)
    target_range: Optional[str] = Field(None)
    template_range: Optional[str] = Field(None)
    quality_rating: Optional[str] = Field("uncertain")
    structure_coordinates_text: Optional[str] = Field(None)
    structure_file_url: Optional[str] = Field(None)
    cif_file_url: Optional[str] = Field(None)
    pae_image_url: Optional[str] = Field(None)
    pae_doc_url: Optional[str] = Field(None)
    disclaimer: Optional[str] = Field(None)


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  Endpoints                                                                   ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

@router.post("/search", response_model=StructureSearchResult)
async def search_structures(req: StructureSearchRequest):
    """
    Search external macromolecular structure databases across all 5 evidence tiers:
    - Tier 1: Experimental PDB structures
    - Tier 2: AlphaFold DB predicted models
    - Tier 3: SWISS-MODEL Repository homology models
    - Tier 4: Template candidates for on-demand homology modeling
    - Tier 5: Structural absence notification
    """
    return await search_structures_across_tiers(
        sequence=req.sequence,
        uniprot_accession=req.uniprot_accession,
    )


@router.post("/validate", response_model=StructureValidationResult)
def validate_structure(req: StructureValidateRequest):
    """
    Validate macromolecular structure syntax (PDB or mmCIF), verify 3D coordinates,
    and extract chain sequences with exact residue numbering.
    """
    return validate_structure_content(
        content=req.content,
        format_hint=req.format_hint,
    )


@router.post("/homology/template-evaluate", response_model=HomologyTemplateCandidate)
def evaluate_template(req: TemplateEvaluateRequest):
    """
    Align target and candidate template sequence using BLOSUM62 Needleman-Wunsch
    and compute composite template suitability score.
    """
    val_target = validate_protein_sequence(req.target_sequence)
    if not val_target.is_valid:
        raise HTTPException(
            status_code=getattr(status, "HTTP_422_UNPROCESSABLE_CONTENT", 422),
            detail=f"Invalid target protein sequence: {val_target.errors}",
        )

    val_tmpl = validate_protein_sequence(req.template_sequence)
    if not val_tmpl.is_valid:
        raise HTTPException(
            status_code=getattr(status, "HTTP_422_UNPROCESSABLE_CONTENT", 422),
            detail=f"Invalid template protein sequence: {val_tmpl.errors}",
        )

    return evaluate_homology_template(
        target_sequence=val_target.clean_sequence,
        template_sequence=val_tmpl.clean_sequence,
        template_id=req.template_id,
        pdb_id=req.pdb_id,
        chain_id=req.chain_id or "A",
        title=req.title or "PDB Template",
        organism=req.organism,
        experimental_method=req.experimental_method or "X-RAY DIFFRACTION",
        resolution_angstrom=req.resolution_angstrom,
    )


@router.post("/homology/jobs", response_model=HomologyModelJobResponse)
async def submit_homology_job(req: HomologyModelJobRequest):
    """
    Initiate an asynchronous on-demand homology modeling job.
    Uses the requested engine ('local_homology_engine' or 'modeller')
    and updates the 9-state modeling lifecycle non-blockingly.
    """
    val_target = validate_protein_sequence(req.target_sequence)
    if not val_target.is_valid:
        raise HTTPException(
            status_code=getattr(status, "HTTP_422_UNPROCESSABLE_CONTENT", 422),
            detail=f"Invalid target protein sequence: {val_target.errors}",
        )
    clean_target = val_target.clean_sequence

    # Provide or construct candidate evaluation
    template_pdb = req.template_pdb_text or ""
    if not template_pdb.strip():
        raise HTTPException(
            status_code=status.HTTP_400_BAD_REQUEST,
            detail="Template PDB coordinate text is required to generate homology coordinates.",
        )

    # Extract template sequence from coordinates for alignment
    val_res = validate_structure_content(template_pdb, format_hint="pdb")
    if not val_res.is_valid:
        raise HTTPException(
            status_code=getattr(status, "HTTP_422_UNPROCESSABLE_CONTENT", 422),
            detail=f"Template structure invalid: {'; '.join(val_res.errors)}",
        )

    # Use first available chain sequence
    chain_id = val_res.chains[0] if val_res.chains else "A"
    tmpl_seq = val_res.chain_sequences.get(chain_id, clean_target)

    candidate = evaluate_homology_template(
        target_sequence=clean_target,
        template_sequence=tmpl_seq,
        template_id=req.template_id,
        pdb_id=req.template_id.split("_")[0] if "_" in req.template_id else req.template_id,
        chain_id=chain_id,
    )

    job_res = await global_homology_manager.create_and_run_job(
        request=req,
        template_candidate=candidate,
        template_pdb_text=template_pdb,
    )
    return job_res


@router.get("/homology/jobs/{job_id}", response_model=HomologyModelJobResponse)
def get_homology_job(job_id: str):
    """
    Retrieve current lifecycle state and generated coordinates for a homology modeling job.
    """
    job = global_homology_manager.get_job(job_id)
    if not job:
        raise HTTPException(
            status_code=status.HTTP_404_NOT_FOUND,
            detail=f"Homology modeling job '{job_id}' not found.",
        )
    return job


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  Homology Modeller V2 Endpoints (ProMod3 WSL2 Pipeline)                      ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

@router.get(
    "/homology/v2/jobs",
    response_model=List[HomologyV2JobSummaryResponse],
)
def list_homology_v2_jobs():
    """
    List lightweight summaries for all tracked and persisted V2 homology modelling jobs
    (excludes PDB coordinates, full sequences, and per-residue arrays).
    """
    return global_homology_manager_v2.list_job_summaries()


@router.post(
    "/homology/v2/jobs",
    response_model=HomologyV2JobStatusResponse,
    status_code=status.HTTP_202_ACCEPTED,
)
async def submit_homology_v2_job(req: HomologyV2JobSubmitRequest):
    """
    Submit a non-blocking V2 ProMod3 homology modelling job.
    Validates target sequence, retrieves or accepts template coordinates, extracts the selected
    protein chain, verifies BLOSUM62 alignment correspondence, and schedules ProMod3 3D modelling
    asynchronously in the background.
    """
    try:
        return await global_homology_manager_v2.submit_job(req)
    except (TemplateNotFoundError, TemplateChainNotFoundError) as e:
        raise HTTPException(
            status_code=status.HTTP_404_NOT_FOUND,
            detail=str(e),
        ) from e
    except (
        InvalidPDBIdentifierError,
        TemplatePreparationError,
        IncompatibleAlignmentError,
        ValueError,
    ) as e:
        raise HTTPException(
            status_code=getattr(status, "HTTP_422_UNPROCESSABLE_CONTENT", 422),
            detail=str(e),
        ) from e


@router.get(
    "/homology/v2/jobs/{job_id}",
    response_model=HomologyV2JobStatusResponse,
)
def get_homology_v2_job_status(job_id: str):
    """
    Retrieve current lifecycle status, progress, alignment metrics, and model availability
    for a V2 homology modelling job.
    """
    job_status = global_homology_manager_v2.get_job_status(job_id)
    if job_status is None:
        raise HTTPException(
            status_code=status.HTTP_404_NOT_FOUND,
            detail=f"Homology V2 modelling job '{job_id}' not found.",
        )
    return job_status


@router.get("/homology/v2/jobs/{job_id}/structure")
def download_homology_v2_structure(job_id: str):
    """
    Download the generated PDB coordinate file for a completed V2 homology modelling job.
    Returns HTTP 404 if the job does not exist, or HTTP 409 Conflict if modelling is not yet complete.
    """
    job_status = global_homology_manager_v2.get_job_status(job_id)
    if job_status is None:
        raise HTTPException(
            status_code=status.HTTP_404_NOT_FOUND,
            detail=f"Homology V2 modelling job '{job_id}' not found.",
        )

    if not job_status.model_available or job_status.lifecycle_status != ModellingLifecycleStatus.COMPLETED:
        raise HTTPException(
            status_code=status.HTTP_409_CONFLICT,
            detail=(
                f"Generated structure is not available: job '{job_id}' is currently in state "
                f"'{job_status.lifecycle_status.value}' ({job_status.status_message})."
            ),
        )

    with global_homology_manager_v2.pin_job(job_id):
        pdb_text = global_homology_manager_v2.get_job_model_pdb(job_id)
    if not pdb_text:
        raise HTTPException(
            status_code=status.HTTP_404_NOT_FOUND,
            detail=f"Model coordinate file for job '{job_id}' could not be found in storage.",
        )

    filename = f"{job_status.generated_structure_id or f'model_{job_id[:8]}'}.pdb"
    return Response(
        content=pdb_text,
        media_type="chemical/x-pdb",
        headers={"Content-Disposition": f'attachment; filename="{filename}"'},
    )


@router.get(
    "/homology/v2/jobs/{job_id}/report",
    response_model=HomologyV2ModellingReport,
)
def get_homology_v2_job_report(job_id: str):
    """
    Retrieve the full structured modelling report, including template preparation, alignment
    evaluation, and Biopython/geometric quality assessment results.
    """
    job_status = global_homology_manager_v2.get_job_status(job_id)
    if job_status is None:
        raise HTTPException(
            status_code=status.HTTP_404_NOT_FOUND,
            detail=f"Homology V2 modelling job '{job_id}' not found.",
        )

    report = global_homology_manager_v2.get_job_report(job_id)
    if report is None:
        raise HTTPException(
            status_code=status.HTTP_409_CONFLICT,
            detail=(
                f"Modelling report is not yet available: job '{job_id}' is currently in state "
                f"'{job_status.lifecycle_status.value}'."
            ),
        )
    return report


@router.post(
    "/homology/v2/jobs/{job_id}/benchmark",
    response_model=HomologyV2ModellingReport,
)
async def benchmark_homology_v2_job(job_id: str, req: HomologyV2BenchmarkRequest):
    """
    Execute independent model-quality assessment (QMEANDisCo/QMEAN4/6 with explicit user consent +
    OpenStructure/MolProbity stereochemistry & Ramachandran analysis) and actual structural-accuracy
    benchmarking (TM-score, lDDT, Backbone lDDT, GDT-TS, C-alpha RMSD via OpenStructure 2.12.0
    `ost compare-structures`) on an existing completed V2 homology modelling job.
    Preserves the original generated model coordinates and provenance.
    """
    try:
        return await global_homology_manager_v2.evaluate_job_quality_and_benchmark(job_id, req)
    except (LookupError, TemplateNotFoundError, TemplateChainNotFoundError) as e:
        raise HTTPException(
            status_code=status.HTTP_404_NOT_FOUND,
            detail=str(e),
        ) from e
    except RuntimeError as e:
        raise HTTPException(
            status_code=status.HTTP_409_CONFLICT,
            detail=str(e),
        ) from e
    except (InvalidPDBIdentifierError, TemplatePreparationError, ValueError) as e:
        raise HTTPException(
            status_code=getattr(status, "HTTP_422_UNPROCESSABLE_CONTENT", 422),
            detail=str(e),
        ) from e


@router.post("/persist")
async def persist_structure(
    req: StructurePersistRequest,
    db: AsyncSession = Depends(get_db),
):
    """
    Persist structural record (experimental, predicted, or homology model) in database.
    """
    # Verify protein exists if protein_id provided
    if req.protein_id:
        p = await db.get(Protein, req.protein_id)
        if not p:
            raise HTTPException(
                status_code=status.HTTP_404_NOT_FOUND,
                detail=f"Protein '{req.protein_id}' not found.",
            )

    disclaimer = req.disclaimer
    if not disclaimer:
        if req.evidence_tier == StructuralEvidenceTier.TIER_1_EXPERIMENTAL:
            disclaimer = DISCLAIMER_EXPERIMENTAL
        elif req.evidence_tier == StructuralEvidenceTier.TIER_2_PREDICTED_ALPHAFOLD:
            disclaimer = DISCLAIMER_ALPHAFOLD
        elif req.evidence_tier == StructuralEvidenceTier.TIER_3_HOMOLOGY_REPOSITORY:
            disclaimer = DISCLAIMER_HOMOLOGY_REPOSITORY
        else:
            disclaimer = DISCLAIMER_HOMOLOGY_ON_DEMAND

    struct_obj = ProteinStructure(
        protein_id=req.protein_id,
        structure_id=req.structure_id,
        evidence_tier=req.evidence_tier.value if hasattr(req.evidence_tier, "value") else str(req.evidence_tier),
        resource=req.resource,
        is_experimental=req.is_experimental,
        title=req.title,
        chain_id=req.chain_id or "A",
        organism=req.organism,
        format=req.format or "pdb",
        resolution_angstrom=req.resolution_angstrom,
        experimental_method=req.experimental_method,
        mean_plddt=req.mean_plddt,
        qmean_score=req.qmean_score,
        sequence_identity_percent=req.sequence_identity_percent,
        sequence_coverage_percent=req.sequence_coverage_percent,
        target_range=req.target_range,
        template_range=req.template_range,
        quality_rating=req.quality_rating or "uncertain",
        structure_coordinates_text=req.structure_coordinates_text,
        structure_file_url=req.structure_file_url,
        cif_file_url=req.cif_file_url,
        pae_image_url=req.pae_image_url,
        pae_doc_url=req.pae_doc_url,
        disclaimer=disclaimer,
    )

    db.add(struct_obj)
    await db.commit()
    await db.refresh(struct_obj)

    return {
        "id": struct_obj.id,
        "structure_id": struct_obj.structure_id,
        "protein_id": struct_obj.protein_id,
        "evidence_tier": struct_obj.evidence_tier,
        "is_experimental": struct_obj.is_experimental,
        "created_at": struct_obj.created_at.isoformat() if struct_obj.created_at else None,
    }


@router.get("/protein/{protein_id}")
async def get_structures_for_protein(
    protein_id: str,
    db: AsyncSession = Depends(get_db),
):
    """
    Retrieve all structural records linked to a specific Protein.
    """
    stmt = select(ProteinStructure).where(ProteinStructure.protein_id == protein_id)
    res = await db.execute(stmt)
    records = res.scalars().all()

    return [
        {
            "id": r.id,
            "structure_id": r.structure_id,
            "protein_id": r.protein_id,
            "evidence_tier": r.evidence_tier,
            "resource": r.resource,
            "is_experimental": r.is_experimental,
            "title": r.title,
            "chain_id": r.chain_id,
            "organism": r.organism,
            "format": r.format,
            "resolution_angstrom": r.resolution_angstrom,
            "experimental_method": r.experimental_method,
            "mean_plddt": r.mean_plddt,
            "qmean_score": r.qmean_score,
            "sequence_identity_percent": r.sequence_identity_percent,
            "sequence_coverage_percent": r.sequence_coverage_percent,
            "quality_rating": r.quality_rating,
            "structure_file_url": r.structure_file_url,
            "cif_file_url": r.cif_file_url,
            "pae_image_url": r.pae_image_url,
            "disclaimer": r.disclaimer,
            "created_at": r.created_at.isoformat() if r.created_at else None,
        }
        for r in records
    ]
