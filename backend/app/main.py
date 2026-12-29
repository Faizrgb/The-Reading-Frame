"""
FastAPI application entry point — The Reading Frame V2.
"""

from __future__ import annotations

import asyncio
from contextlib import asynccontextmanager

from fastapi import FastAPI, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse

from app.config import get_settings
from app.database import init_db, close_db
from app.http_client import close_shared_http_client
from app.bio.structure.homology_v2.job_manager import global_homology_manager_v2
from app.routers import sequences, translate, proteins, history, system, amr, structures

settings = get_settings()


@asynccontextmanager
async def lifespan(app: FastAPI):
    """Initialize resources on startup and cleanly dispose on shutdown."""
    await init_db()
    await asyncio.to_thread(global_homology_manager_v2.recover_interrupted_jobs)
    await asyncio.to_thread(global_homology_manager_v2.cleanup_expired_jobs)
    await asyncio.to_thread(global_homology_manager_v2.cleanup_orphaned_temp_dirs)
    yield
    await global_homology_manager_v2.cancel_pending_jobs()
    await close_shared_http_client()
    await close_db()


app = FastAPI(
    title=settings.APP_NAME,
    version=settings.APP_VERSION,
    description=(
        "The Reading Frame — A modular bioinformatics platform for sequence analysis, "
        "DNA-to-protein translation, ORF exploration, and protein property analysis."
    ),
    lifespan=lifespan,
    docs_url="/api/docs",
    redoc_url="/api/redoc",
    openapi_url="/api/openapi.json",
)

# CORS — configurable allowed origins & regex for separately hosted frontend
app.add_middleware(
    CORSMiddleware,
    allow_origins=settings.resolved_cors_origins(),
    allow_origin_regex=settings.CORS_ORIGIN_REGEX,
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
    expose_headers=["Content-Disposition", "X-RateLimit-Limit", "X-RateLimit-Remaining", "Retry-After"],
)

# Register routers
prefix = settings.API_PREFIX
app.include_router(sequences.router, prefix=prefix)
app.include_router(translate.router, prefix=prefix)
app.include_router(proteins.router, prefix=prefix)
app.include_router(history.router, prefix=prefix)
app.include_router(system.router, prefix=prefix)
app.include_router(amr.router, prefix=prefix)
app.include_router(structures.router, prefix=prefix)


@app.exception_handler(Exception)
async def global_exception_handler(request: Request, exc: Exception):
    """Catch-all: return structured error without exposing stack traces to users."""
    if settings.DEBUG:
        import traceback
        detail = traceback.format_exc()
    else:
        detail = "An unexpected error occurred. Please try again."
    return JSONResponse(
        status_code=500,
        content={
            "error": "internal_error",
            "message": str(exc) if settings.DEBUG else "An unexpected error occurred.",
            "detail": detail if settings.DEBUG else None,
        },
    )


@app.get("/")
async def root():
    return {
        "app": settings.APP_NAME,
        "version": settings.APP_VERSION,
        "docs": "/api/docs",
        "status": "running",
    }
