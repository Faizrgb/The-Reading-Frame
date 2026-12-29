"""
System health and status router.
"""

from __future__ import annotations

from fastapi import APIRouter
import Bio

from app.config import get_settings

router = APIRouter(prefix="/system", tags=["system"])
settings = get_settings()


@router.get("/health")
async def health_check():
    return {
        "status": "ok",
        "app_name": settings.APP_NAME,
        "app_version": settings.APP_VERSION,
        "environment": settings.APP_ENV,
    }


@router.get("/info")
async def system_info():
    import sys
    import platform
    return {
        "app_name": settings.APP_NAME,
        "app_version": settings.APP_VERSION,
        "environment": settings.APP_ENV,
        "python_version": sys.version,
        "platform": platform.platform(),
        "biopython_version": Bio.__version__,
        "database_url": settings.DATABASE_URL.split("///")[0] + "///[path]",  # hide path
        "limits": {
            "max_sequence_length": settings.MAX_SEQUENCE_LENGTH,
            "max_upload_size_bytes": settings.MAX_UPLOAD_SIZE_BYTES,
            "max_protein_length": settings.MAX_PROTEIN_LENGTH,
            "default_genetic_code": settings.DEFAULT_GENETIC_CODE,
            "default_min_orf_length_aa": settings.DEFAULT_MIN_ORF_LENGTH_AA,
        },
        "modules": {
            "sequence_analysis": "active",
            "translation": "active",
            "protein_analysis": "active",
            "structural_bioinformatics": "active",
            "amr_analysis": "active",
        },
    }
