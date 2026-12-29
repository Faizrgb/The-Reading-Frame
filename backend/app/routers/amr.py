"""
FastAPI Router for Antimicrobial Resistance (AMR) Analysis.
Exposes endpoints for dynamic environmental capability discovery,
asynchronous orchestrator dispatch, and multi-resource analysis.
"""

from __future__ import annotations

from typing import List, Dict, Any, Optional, Tuple
import asyncio
import hmac
import logging
import re
import time
from fastapi import APIRouter, HTTPException, Depends, Query, Request, Response
from sqlalchemy.ext.asyncio import AsyncSession

logger = logging.getLogger(__name__)

from app.config import get_settings
from app.database import get_db
from app.models_amr import (
    AMRInput,
    AnalysisManifest,
    RawSourceObservation,
    NormalizedSourceEvidence,
    ReconciledFinding,
    ScientificInterpretation,
    AMRStatusResponse,
    AMRAnalysisRequest,
    AMRAnalysisResponse,
    AMRComparisonRequest,
    AMRComparisonResponse,
)
from app.bio.amr.registry import amr_registry
from app.bio.amr.orchestrator import amr_orchestrator
from app.bio.amr.comparison import amr_comparator
from app.bio.amr.exporter import amr_export_engine
from app.bio.amr.interpretation import amr_interpretation_engine

router = APIRouter(
    prefix="/amr",
    tags=["AMR Analysis"]
)

_NUCLEOTIDE_CHARS = set("ACGTUNRYKMSWBDHV-")
_PROTEIN_CHARS = set("ACDEFGHIKLMNPQRSTVWYBZXUO*-")
_CLIENT_RATE_BUCKETS: Dict[str, List[float]] = {}
_CLIENT_ACTIVE_ANALYSES: Dict[str, int] = {}
_DEV_RATE_LIMIT_WARNED: bool = False


def _resolve_client_ip(http_request: Request, trusted_proxies: List[str]) -> str:
    """
    Resolve client IP safely. Honors CF-Connecting-IP / X-Forwarded-For ONLY when the
    immediate peer (request.client.host) is in the configured AMR_TRUSTED_PROXIES list.
    """
    peer_ip = (http_request.client.host if http_request.client else "127.0.0.1") or "127.0.0.1"
    if peer_ip in set(trusted_proxies or []):
        cf_ip = (http_request.headers.get("CF-Connecting-IP") or "").strip()
        if cf_ip:
            return cf_ip
        xff = (http_request.headers.get("X-Forwarded-For") or "").strip()
        if xff:
            first_hop = xff.split(",")[0].strip()
            if first_hop:
                return first_hop
    return peer_ip


async def _enforce_amr_security(
    http_request: Optional[Request] = None,
    response: Optional[Response] = None,
    db: Optional[AsyncSession] = None,
    enforce_rate_limit: bool = True,
) -> str:
    """
    Shared security dependency enforcing:
      1. Fail-closed production API-key authentication (hmac.compare_digest; 503 if key unset in prod).
      2. Trusted-proxy client IP extraction (CF-Connecting-IP / X-Forwarded-For only from trusted proxies).
      3. Sliding-window rate limiting: shared DB table (AMRRateLimitEvent) in production,
         process-local in development (with warning), returning X-RateLimit-* and Retry-After headers.
    Returns the resolved client IP for concurrency tracking.
    """
    global _DEV_RATE_LIMIT_WARNED
    if http_request is None:
        return "local"

    settings = get_settings()
    is_prod = str(getattr(settings, "APP_ENV", "development")).lower() in ("production", "prod")
    configured_key = getattr(settings, "AMR_API_KEY", None)
    require_auth = bool(getattr(settings, "AMR_REQUIRE_AUTH_IN_PRODUCTION", True))
    force_auth_hdr = http_request.headers.get("X-AMR-Enforce-Auth", "").lower() == "true"

    # DEF-002: Fail-closed authentication in production or when X-AMR-Enforce-Auth is active
    auth_must_run = (is_prod and require_auth) or force_auth_hdr
    if auth_must_run:
        if not configured_key:
            raise HTTPException(
                status_code=503,
                detail="AMR API authentication is required in production, but AMR_API_KEY is not configured.",
            )
        supplied = http_request.headers.get("X-AMR-API-Key")
        if not supplied:
            auth_hdr = http_request.headers.get("Authorization", "")
            if auth_hdr.lower().startswith("bearer "):
                supplied = auth_hdr[7:].strip()
        if not supplied or not hmac.compare_digest(supplied.encode("utf-8"), str(configured_key).encode("utf-8")):
            raise HTTPException(
                status_code=401,
                detail="Valid AMR API key required (supply X-AMR-API-Key or Authorization: Bearer <key>).",
            )

    trusted = list(getattr(settings, "AMR_TRUSTED_PROXIES", ["127.0.0.1", "::1"]) or [])
    client_ip = _resolve_client_ip(http_request, trusted)

    # DEF-014: Sliding-window rate limit (shared DB store in production; process-local in dev with warning)
    limit_per_min = int(getattr(settings, "AMR_RATE_LIMIT_PER_MINUTE", 60))
    if enforce_rate_limit and limit_per_min > 0:
        window_sec = 60.0
        now_epoch = time.time()
        cutoff = now_epoch - window_sec
        use_shared_db = is_prod and db is not None

        if use_shared_db:
            from sqlalchemy import delete, func, select
            from app.models import AMRRateLimitEvent

            await db.execute(delete(AMRRateLimitEvent).where(AMRRateLimitEvent.created_at_epoch < cutoff))
            cnt_res = await db.execute(
                select(func.count(AMRRateLimitEvent.id)).where(
                    AMRRateLimitEvent.client_key == client_ip,
                    AMRRateLimitEvent.created_at_epoch >= cutoff,
                )
            )
            current_count = int(cnt_res.scalar() or 0)
            if current_count >= limit_per_min:
                oldest_res = await db.execute(
                    select(func.min(AMRRateLimitEvent.created_at_epoch)).where(
                        AMRRateLimitEvent.client_key == client_ip,
                        AMRRateLimitEvent.created_at_epoch >= cutoff,
                    )
                )
                oldest = float(oldest_res.scalar() or now_epoch)
                retry_after = max(1, int(window_sec - (now_epoch - oldest)))
                raise HTTPException(
                    status_code=429,
                    detail=f"AMR rate limit exceeded ({limit_per_min} requests/minute). Please retry shortly.",
                    headers={
                        "Retry-After": str(retry_after),
                        "X-RateLimit-Limit": str(limit_per_min),
                        "X-RateLimit-Remaining": "0",
                    },
                )
            db.add(AMRRateLimitEvent(client_key=client_ip, created_at_epoch=now_epoch))
            await db.commit()
            remaining = max(0, limit_per_min - (current_count + 1))
        else:
            if not _DEV_RATE_LIMIT_WARNED:
                logger.warning(
                    "Using process-local in-memory AMR rate limiting (development mode only); "
                    "set APP_ENV=production to enable shared database-backed rate limiting."
                )
                _DEV_RATE_LIMIT_WARNED = True
            now_mono = time.monotonic()
            bucket = [t for t in _CLIENT_RATE_BUCKETS.get(client_ip, []) if (now_mono - t) < window_sec]
            if len(bucket) >= limit_per_min:
                retry_after = max(1, int(window_sec - (now_mono - bucket[0])))
                raise HTTPException(
                    status_code=429,
                    detail=f"AMR rate limit exceeded ({limit_per_min} requests/minute). Please retry shortly.",
                    headers={
                        "Retry-After": str(retry_after),
                        "X-RateLimit-Limit": str(limit_per_min),
                        "X-RateLimit-Remaining": "0",
                    },
                )
            bucket.append(now_mono)
            _CLIENT_RATE_BUCKETS[client_ip] = bucket
            remaining = max(0, limit_per_min - len(bucket))

        if response is not None:
            response.headers["X-RateLimit-Limit"] = str(limit_per_min)
            response.headers["X-RateLimit-Remaining"] = str(remaining)

    return client_ip


def _acquire_client_concurrency_slot(client_ip: str) -> None:
    """Enforce AMR_MAX_CONCURRENT_ANALYSES_PER_CLIENT across /analyze and /compare."""
    settings = get_settings()
    max_conc = int(getattr(settings, "AMR_MAX_CONCURRENT_ANALYSES_PER_CLIENT", 3))
    if max_conc <= 0:
        return
    active = _CLIENT_ACTIVE_ANALYSES.get(client_ip, 0)
    if active >= max_conc:
        raise HTTPException(
            status_code=429,
            detail=f"Too many concurrent AMR analyses for client (limit {max_conc}). Please retry once in-flight analyses finish.",
            headers={"Retry-After": "5"},
        )
    _CLIENT_ACTIVE_ANALYSES[client_ip] = active + 1


def _release_client_concurrency_slot(client_ip: str) -> None:
    active = _CLIENT_ACTIVE_ANALYSES.get(client_ip, 0)
    if active <= 1:
        _CLIENT_ACTIVE_ANALYSES.pop(client_ip, None)
    else:
        _CLIENT_ACTIVE_ANALYSES[client_ip] = active - 1


async def require_amr_security(
    http_request: Request,
    response: Response,
    db: AsyncSession = Depends(get_db),
) -> str:
    """Shared FastAPI security dependency for AMR endpoints."""
    return await _enforce_amr_security(http_request=http_request, response=response, db=db, enforce_rate_limit=True)


async def require_amr_auth_only(
    http_request: Request,
    response: Response,
    db: AsyncSession = Depends(get_db),
) -> str:
    """Auth-only security dependency for lightweight read/status endpoints."""
    return await _enforce_amr_security(http_request=http_request, response=response, db=db, enforce_rate_limit=False)


def _parse_and_validate_amr_fasta(
    sequence: str,
    input_type: Optional[str] = None,
    default_contig: str = "contig_1",
) -> Tuple[str, List[Dict[str, Any]], str]:
    """
    Validates FASTA or raw sequence input, preserving multi-contig headers, order,
    individual contig sequences, and per-contig lengths.
    Returns (preserved_fasta_text, contig_records, concatenated_upper_body_for_hash).
    """
    clean = (sequence or "").strip()
    if not clean:
        raise HTTPException(status_code=422, detail="Sequence input cannot be empty.")

    settings = get_settings()
    if len(clean) > settings.MAX_SEQUENCE_LENGTH:
        raise HTTPException(
            status_code=422,
            detail=f"Sequence length ({len(clean)}) exceeds maximum allowed ({settings.MAX_SEQUENCE_LENGTH}).",
        )

    is_protein = (input_type or "").lower().startswith("protein")
    allowed = _PROTEIN_CHARS if is_protein else _NUCLEOTIDE_CHARS
    kind = "protein" if is_protein else "nucleotide"

    contigs: List[Dict[str, Any]] = []
    seen_ids: set = set()
    cur_header: Optional[str] = None
    cur_id: Optional[str] = None
    cur_lines: List[str] = []
    has_fasta_headers = any(line.lstrip().startswith(">") for line in clean.splitlines())

    if has_fasta_headers:
        for raw_line in clean.splitlines():
            s_line = raw_line.strip()
            if not s_line:
                continue
            if s_line.startswith(">"):
                if cur_id is not None:
                    c_seq = "".join(cur_lines).replace(" ", "").upper()
                    if not c_seq:
                        raise HTTPException(
                            status_code=422,
                            detail=f"FASTA record '>{cur_id}' contains header but no sequence residues.",
                        )
                    contigs.append({
                        "id": cur_id,
                        "header": cur_header,
                        "sequence": c_seq,
                        "length": len(c_seq),
                    })
                hdr_body = s_line[1:].strip()
                if not hdr_body:
                    raise HTTPException(status_code=422, detail="Empty FASTA header '>' is not valid.")
                cid = hdr_body.split()[0]
                if cid in seen_ids:
                    raise HTTPException(
                        status_code=422,
                        detail=f"Duplicate FASTA contig header detected: '{cid}'. Each contig must have a unique identifier.",
                    )
                seen_ids.add(cid)
                cur_id = cid
                cur_header = hdr_body
                cur_lines = []
            else:
                if cur_id is None:
                    raise HTTPException(
                        status_code=422,
                        detail="Mixed raw sequence lines before first FASTA '>' header are not allowed.",
                    )
                cur_lines.append(s_line)

        if cur_id is not None:
            c_seq = "".join(cur_lines).replace(" ", "").upper()
            if not c_seq:
                raise HTTPException(
                    status_code=422,
                    detail=f"FASTA record '>{cur_id}' contains header but no sequence residues.",
                )
            contigs.append({
                "id": cur_id,
                "header": cur_header,
                "sequence": c_seq,
                "length": len(c_seq),
            })
    else:
        c_seq = "".join(line.strip() for line in clean.splitlines() if line.strip()).replace(" ", "").upper()
        if not c_seq:
            raise HTTPException(status_code=422, detail="Sequence input contains no residues.")
        contigs.append({
            "id": default_contig or "contig_1",
            "header": default_contig or "contig_1",
            "sequence": c_seq,
            "length": len(c_seq),
        })

    if not contigs:
        raise HTTPException(status_code=422, detail="FASTA input contains header(s) but no sequence residues.")

    max_contigs = int(getattr(settings, "AMR_MAX_CONTIGS", 500))
    if len(contigs) > max_contigs:
        raise HTTPException(
            status_code=422,
            detail=f"Contig count ({len(contigs)}) exceeds maximum allowed ({max_contigs}).",
        )

    for c_rec in contigs:
        invalid = {ch for ch in c_rec["sequence"] if ch not in allowed}
        if invalid:
            sample = "".join(sorted(invalid)[:5])
            raise HTTPException(
                status_code=422,
                detail=f"Invalid {kind} character(s) in contig '{c_rec['id']}': '{sample}'.",
            )

    preserved_fasta = "".join(f">{c['header']}\n{c['sequence']}\n" for c in contigs)
    total_body = "".join(c["sequence"] for c in contigs)
    return preserved_fasta, contigs, total_body


def _validate_amr_sequence_input(sequence: str, input_type: Optional[str] = None) -> str:
    """Validate FASTA or raw sequence input before dispatching to AMR engines."""
    preserved_fasta, _contigs, _body = _parse_and_validate_amr_fasta(sequence, input_type)
    return preserved_fasta


@router.get("/status", response_model=AMRStatusResponse)
async def get_amr_status(
    _client_ip: str = Depends(require_amr_auth_only),
) -> AMRStatusResponse:
    """
    Dynamically returns the environmental capability registry and status of all
    AMR analytical engines, reference databases, and structural resources.
    """
    return await amr_registry.detect_system_capabilities()


@router.post("/analyze", response_model=AMRAnalysisResponse)
async def run_amr_analysis(
    request: AMRAnalysisRequest,
    http_request: Request,
    response: Response,
    db: AsyncSession = Depends(get_db),
    client_ip: str = Depends(require_amr_security),
) -> Dict[str, Any]:
    """
    Submits a sequence for multi-engine AMR analysis against requested or applicable resources.
    Executes raw evidence capture, normalization, cross-resource reconciliation, and concordance.
    Persists the complete analysis to the database for subsequent export and retrieval.
    """
    import hashlib
    from datetime import datetime, timezone
    from app.models import AMRAnalysis

    # Validate FASTA / sequence input and preserve multi-contig structure
    preserved_fasta, contig_records, seq_body = _parse_and_validate_amr_fasta(
        request.sequence,
        request.input_type,
        default_contig=request.contig or request.sequence_id or "contig_1",
    )
    contig_headers = [c["id"] for c in contig_records]
    contig_lengths = {c["id"]: c["length"] for c in contig_records}
    seq_hash = hashlib.sha256(seq_body.encode("utf-8")).hexdigest()
    seq_id = request.sequence_id or f"seq_{seq_hash[:12]}"
    is_protein = (request.input_type or "").lower().startswith("protein")
    alphabet = "protein" if is_protein else "nucleotide"

    amr_input = AMRInput(
        sequence_id=seq_id,
        sequence_hash=seq_hash,
        input_type=request.input_type or "nucleotide_fasta",
        contig=contig_headers[0] if contig_headers else (request.contig or "contig_1"),
    )

    _acquire_client_concurrency_slot(client_ip)
    try:
        from sqlalchemy import select
        from app.models import Sequence

        result = await amr_orchestrator.analyze(
            input_data=amr_input,
            sequence_content=preserved_fasta,
            requested_resources=request.requested_resources,
            parameters=request.parameters or {},
        )

        # Deduplicate / link Sequence record for reproducibility
        existing_seq = (
            await db.execute(select(Sequence).where(Sequence.sequence_hash == seq_hash).limit(1))
        ).scalar_one_or_none()
        if existing_seq is None:
            existing_seq = Sequence(
                clean_sequence=seq_body,
                sequence_hash=seq_hash,
                length=len(seq_body),
                sequence_type="protein" if is_protein else "dna",
                fasta_id=contig_headers[0] if contig_headers else seq_id,
            )
            db.add(existing_seq)
            await db.flush()

        # Persist the analysis to the database using fast recursive Pydantic-v2 / datetime JSON conversion
        from enum import Enum as _Enum

        def _dump_item(val: Any) -> Any:
            if hasattr(val, "model_dump"):
                return val.model_dump(mode="json")
            if isinstance(val, datetime):
                return val.isoformat()
            if isinstance(val, _Enum):
                return val.value
            if isinstance(val, dict):
                return {k: _dump_item(v) for k, v in val.items()}
            if isinstance(val, list):
                return [_dump_item(v) for v in val]
            return val

        manifest_data = _dump_item(result.get("manifest")) or {}
        manifest_data["input_sequence_length"] = len(seq_body)
        manifest_data["input_contigs"] = contig_headers or [amr_input.contig]
        manifest_data["contig_lengths"] = contig_lengths
        manifest_data["input_alphabet"] = alphabet
        manifest_data["fasta_retained"] = True
        result["manifest"] = manifest_data

        raw_obs_json = [_dump_item(o) for o in (result.get("raw_observations") or [])]
        norm_ev_json = [_dump_item(e) for e in (result.get("normalized_evidence") or [])]
        reconciled_json = [_dump_item(f) for f in (result.get("reconciled_findings") or [])]
        interp_json = _dump_item(result.get("interpretation")) if result.get("interpretation") is not None else None

        analysis_id = manifest_data.get("analysis_id", f"amr_{seq_hash[:16]}")

        db_record = AMRAnalysis(
            sequence_id=existing_seq.id,
            sequence_hash=seq_hash,
            analysis_id=analysis_id,
            final_status=manifest_data.get("final_status", "COMPLETED"),
            manifest=manifest_data,
            raw_observations=raw_obs_json,
            normalized_evidence=norm_ev_json,
            reconciled_findings=reconciled_json,
            interpretation_json=interp_json,
            original_fasta=preserved_fasta,
            contig_metadata={
                "contigs": [
                    {"id": c["id"], "header": c["header"], "length": c["length"]}
                    for c in contig_records
                ],
                "contig_lengths": contig_lengths,
            },
            is_legacy=False,
            completed_at=datetime.now(timezone.utc),
        )

        db.add(db_record)
        await db.commit()

        return result
    except HTTPException:
        await db.rollback()
        raise
    except Exception as e:
        await db.rollback()
        raise HTTPException(status_code=500, detail=f"AMR Orchestration failed: {str(e)}")
    finally:
        _release_client_concurrency_slot(client_ip)


@router.get("/analysis/{analysis_id}", response_model=AMRAnalysisResponse)
async def get_amr_analysis_by_id(
    analysis_id: str,
    db: AsyncSession = Depends(get_db),
    _client_ip: str = Depends(require_amr_auth_only),
) -> Dict[str, Any]:
    """
    Retrieves a completed AMR analysis result by analysis ID.
    """
    from sqlalchemy import select
    from app.models import AMRAnalysis

    try:
        stmt = select(AMRAnalysis).where(AMRAnalysis.analysis_id == analysis_id)
        db_res = await db.execute(stmt)
        record = db_res.scalar_one_or_none()
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Database query error: {str(e)}")

    if not record:
        raise HTTPException(status_code=404, detail=f"AMR analysis '{analysis_id}' not found.")

    manifest_data = dict(record.manifest or {})
    if getattr(record, "is_legacy", False) or getattr(record, "original_fasta", None) is None:
        manifest_data.setdefault("is_legacy", True)
    return {
        "analysis_id": record.analysis_id,
        "manifest": manifest_data,
        "database_comparison": manifest_data.get("database_comparison") or [],
        "raw_observations": record.raw_observations or [],
        "normalized_evidence": record.normalized_evidence or [],
        "reconciled_findings": record.reconciled_findings or [],
        "interpretation": record.interpretation_json,
    }


@router.post("/compare", response_model=AMRComparisonResponse)
async def compare_amr_samples(
    request: AMRComparisonRequest,
    response: Response,
    db: AsyncSession = Depends(get_db),
    client_ip: str = Depends(require_amr_security),
) -> Dict[str, Any]:
    """
    Executes multi-sample comparative AMR analysis across either:
      1. A list of submitted sequence inputs (`request.sequences`), analyzed concurrently.
      2. A list of completed historical analysis IDs (`request.analysis_ids`) loaded from the database.
    Generates presence/absence matrices, mutation comparisons, Jaccard similarities,
    and core/accessory resistome partitioning.
    """
    import hashlib
    from sqlalchemy import select
    from app.models import AMRAnalysis

    settings = get_settings()
    max_seqs = int(getattr(settings, "AMR_COMPARE_MAX_SEQUENCES", 20))
    max_aids = int(getattr(settings, "AMR_COMPARE_MAX_ANALYSIS_IDS", 50))
    if request.sequences and len(request.sequences) > max_seqs:
        raise HTTPException(
            status_code=422,
            detail=f"Compare request contains {len(request.sequences)} sequences, exceeding maximum allowed ({max_seqs}).",
        )
    if request.analysis_ids and len(request.analysis_ids) > max_aids:
        raise HTTPException(
            status_code=422,
            detail=f"Compare request contains {len(request.analysis_ids)} analysis IDs, exceeding maximum allowed ({max_aids}).",
        )

    sample_results: Dict[str, List[ReconciledFinding]] = {}

    # 1. Analyze inline sequences if provided (uses identical FASTA validation & concurrency slot as /analyze)
    if request.sequences:
        validated_inputs = []
        for idx, seq_req in enumerate(request.sequences):
            preserved_fasta, contig_records, seq_body = _parse_and_validate_amr_fasta(
                seq_req.sequence,
                seq_req.input_type,
                default_contig=seq_req.contig or seq_req.sequence_id or f"contig_{idx+1}",
            )
            validated_inputs.append((idx, seq_req, preserved_fasta, contig_records, seq_body))

        _acquire_client_concurrency_slot(client_ip)
        try:
            async def _run_single(idx: int, seq_req: AMRAnalysisRequest, preserved_fasta: str, contig_records: List[Dict[str, Any]], seq_body: str):
                seq_hash = hashlib.sha256(seq_body.encode("utf-8")).hexdigest()
                sample_id = seq_req.sequence_id or f"sample_{idx+1}_{seq_hash[:8]}"
                amr_input = AMRInput(
                    sample_id=sample_id,
                    sequence_id=sample_id,
                    sequence_hash=seq_hash,
                    input_type=seq_req.input_type or "nucleotide_fasta",
                    contig=contig_records[0]["id"] if contig_records else (seq_req.contig or f"contig_{idx+1}"),
                )
                analysis_res = await amr_orchestrator.analyze(
                    input_data=amr_input,
                    sequence_content=preserved_fasta,
                    requested_resources=seq_req.requested_resources,
                    parameters=seq_req.parameters or {},
                )
                findings_data = analysis_res.get("reconciled_findings", [])
                findings = [
                    f if isinstance(f, ReconciledFinding) else ReconciledFinding(**f)
                    for f in findings_data
                ]
                return sample_id, findings

            tasks = [_run_single(*item) for item in validated_inputs]
            executed = await asyncio.gather(*tasks, return_exceptions=False)
            for sid, findings in executed:
                sample_results[sid] = findings
        finally:
            _release_client_concurrency_slot(client_ip)

    # 2. Query historical analyses if analysis_ids provided
    if request.analysis_ids:
        for aid in request.analysis_ids:
            try:
                stmt = select(AMRAnalysis).where(AMRAnalysis.analysis_id == aid)
                db_res = await db.execute(stmt)
                record = db_res.scalar_one_or_none()
                if record and record.reconciled_findings:
                    findings = [
                        f if isinstance(f, ReconciledFinding) else ReconciledFinding(**f)
                        for f in record.reconciled_findings
                    ]
                    sample_results[aid] = findings
            except Exception:
                # If database lookup fails or table uninitialized, proceed gracefully
                pass

    if not sample_results and not request.sequences and not request.analysis_ids:
        raise HTTPException(
            status_code=400,
            detail="Either 'sequences' or 'analysis_ids' must be provided for comparative analysis."
        )

    try:
        comparison_res = amr_comparator.compare_samples(sample_results=sample_results)
        return comparison_res
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"AMR Comparison failed: {str(e)}")


@router.get("/analysis/{analysis_id}/export")
async def export_amr_analysis_by_id(
    analysis_id: str,
    response: Response,
    format: str = Query("json", pattern="^(json|tsv|csv|pdf|zip)$"),
    db: AsyncSession = Depends(get_db),
    _client_ip: str = Depends(require_amr_security),
):
    """
    Exports a completed or partial AMR analysis by ID in the requested format (JSON, TSV, CSV, PDF, or ZIP).
    Uses the stored analysis record and never reruns AMR analysis.
    """
    from sqlalchemy import select
    from app.models import AMRAnalysis, Sequence

    try:
        stmt = select(AMRAnalysis).where(AMRAnalysis.analysis_id == analysis_id)
        db_res = await db.execute(stmt)
        record = db_res.scalar_one_or_none()
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Database query error: {str(e)}")

    if not record:
        raise HTTPException(status_code=404, detail=f"AMR analysis '{analysis_id}' not found.")

    original_fasta: Optional[str] = getattr(record, "original_fasta", None)
    if not original_fasta and record.sequence_id:
        seq_res = await db.execute(select(Sequence).where(Sequence.id == record.sequence_id))
        seq_obj = seq_res.scalar_one_or_none()
        if seq_obj and seq_obj.clean_sequence:
            hdr = seq_obj.fasta_id or analysis_id
            original_fasta = f">{hdr}\n{seq_obj.clean_sequence}\n"

    manifest = AnalysisManifest(**record.manifest) if record.manifest else None
    raw_obs = [RawSourceObservation(**o) for o in (record.raw_observations or [])]
    norm_ev = [NormalizedSourceEvidence(**e) for e in (record.normalized_evidence or [])]
    reconciled = [ReconciledFinding(**f) for f in (record.reconciled_findings or [])]

    # Reuse stored interpretation when available; generate only if absent
    if record.interpretation_json:
        interpretation = ScientificInterpretation(**record.interpretation_json)
    else:
        interpretation = amr_interpretation_engine.generate_interpretation(
            reconciled_findings=reconciled,
            normalized_evidence=norm_ev,
            manifest=manifest,
        )

    export_resp = await asyncio.to_thread(
        _generate_export_response,
        format=format,
        analysis_id=analysis_id,
        manifest=manifest,
        raw_obs=raw_obs,
        norm_ev=norm_ev,
        reconciled=reconciled,
        interpretation=interpretation,
        original_fasta=original_fasta,
        sequence_hash=record.sequence_hash,
    )
    for hdr_k, hdr_v in response.headers.items():
        if hdr_k.lower() not in export_resp.headers:
            export_resp.headers[hdr_k] = hdr_v
    return export_resp


@router.get("/analysis/{analysis_id}/export/zip")
async def export_amr_analysis_zip_by_id(
    analysis_id: str,
    response: Response,
    db: AsyncSession = Depends(get_db),
    _client_ip: str = Depends(require_amr_security),
):
    """
    Convenience endpoint returning the complete AMR analysis ZIP archive for an existing analysis ID.
    """
    return await export_amr_analysis_by_id(
        analysis_id=analysis_id, response=response, format="zip", db=db, _client_ip=_client_ip
    )


@router.post("/export")
async def export_amr_analysis_payload(
    payload: Dict[str, Any],
    response: Response,
    format: str = Query("json", pattern="^(json|tsv|csv|pdf|zip)$"),
    _client_ip: str = Depends(require_amr_security),
):
    """
    Exports an AMR analysis payload directly without requiring prior database persistence.
    """
    try:
        analysis_id = payload.get("analysis_id", "amr_export")
        manifest_data = payload.get("manifest")
        manifest = AnalysisManifest(**manifest_data) if manifest_data else None
        raw_obs = [RawSourceObservation(**o) for o in payload.get("raw_observations", [])]
        norm_ev = [NormalizedSourceEvidence(**e) for e in payload.get("normalized_evidence", [])]
        reconciled = [ReconciledFinding(**f) for f in payload.get("reconciled_findings", [])]
    except Exception as exc:
        raise HTTPException(status_code=422, detail=f"Invalid AMR export payload: {exc}") from exc

    interp_data = payload.get("interpretation")
    if interp_data:
        interpretation = ScientificInterpretation(**interp_data)
    else:
        interpretation = amr_interpretation_engine.generate_interpretation(
            reconciled_findings=reconciled,
            normalized_evidence=norm_ev,
            manifest=manifest,
        )

    export_resp = await asyncio.to_thread(
        _generate_export_response,
        format=format,
        analysis_id=analysis_id,
        manifest=manifest,
        raw_obs=raw_obs,
        norm_ev=norm_ev,
        reconciled=reconciled,
        interpretation=interpretation,
        original_fasta=payload.get("sequence"),
        sequence_hash=payload.get("sequence_hash"),
    )
    for hdr_k, hdr_v in response.headers.items():
        if hdr_k.lower() not in export_resp.headers:
            export_resp.headers[hdr_k] = hdr_v
    return export_resp


def _generate_export_response(
    format: str,
    analysis_id: str,
    manifest: Optional[AnalysisManifest],
    raw_obs: List[RawSourceObservation],
    norm_ev: List[NormalizedSourceEvidence],
    reconciled: List[ReconciledFinding],
    interpretation: Optional[ScientificInterpretation],
    original_fasta: Optional[str] = None,
    sequence_hash: Optional[str] = None,
) -> Response:
    """Helper method to format and return export responses."""
    raw_id = str(analysis_id or "amr_export").splitlines()[0] if analysis_id else "amr_export"
    safe_id = re.sub(r"[^A-Za-z0-9_-]+", "_", raw_id).strip("_")[:64] or "amr_export"
    fmt = format.lower()
    if fmt == "zip":
        zip_bytes = amr_export_engine.export_zip(
            analysis_id=analysis_id,
            manifest=manifest,
            raw_observations=raw_obs,
            normalized_evidence=norm_ev,
            reconciled_findings=reconciled,
            interpretation=interpretation,
            original_fasta=original_fasta,
            sequence_hash=sequence_hash,
        )
        return Response(
            content=zip_bytes,
            media_type="application/zip",
            headers={"Content-Disposition": f'attachment; filename="{safe_id}_amr_export.zip"'},
        )
    if fmt == "json":
        content = amr_export_engine.export_json(
            manifest=manifest,
            raw_observations=raw_obs,
            normalized_evidence=norm_ev,
            reconciled_findings=reconciled,
            interpretation=interpretation,
        )
        return Response(
            content=content,
            media_type="application/json",
            headers={"Content-Disposition": f'attachment; filename="{safe_id}_amr_report.json"'},
        )
    elif fmt == "tsv":
        content = amr_export_engine.export_tsv(
            reconciled_findings=reconciled,
            normalized_evidence=norm_ev,
            manifest=manifest,
        )
        return Response(
            content=content,
            media_type="text/tab-separated-values",
            headers={"Content-Disposition": f'attachment; filename="{safe_id}_amr_matrix.tsv"'},
        )
    elif fmt == "csv":
        content = amr_export_engine.export_csv(
            reconciled_findings=reconciled,
            normalized_evidence=norm_ev,
            manifest=manifest,
        )
        return Response(
            content=content,
            media_type="text/csv",
            headers={"Content-Disposition": f'attachment; filename="{safe_id}_amr_matrix.csv"'},
        )
    elif fmt == "pdf":
        pdf_bytes = amr_export_engine.export_pdf(
            manifest=manifest,
            reconciled_findings=reconciled,
            interpretation=interpretation,
            normalized_evidence=norm_ev,
            raw_observations=raw_obs,
        )
        return Response(
            content=pdf_bytes,
            media_type="application/pdf",
            headers={"Content-Disposition": f'attachment; filename="{safe_id}_amr_report.pdf"'},
        )
    else:
        raise HTTPException(status_code=400, detail=f"Unsupported export format: {format}")


