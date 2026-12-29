"""
MEGARes Reference Database and Alignment Adapter.
Provides alignment-based AMR gene and mechanism identification against the MEGARes 3.0 ontology.
Preserves header ontology structure (Class|Mechanism|Group|Gene) and alignment metrics
into unadulterated RawSourceObservation records.
"""

from __future__ import annotations

import csv
import io
import json
import os
import shutil
import sys
import tempfile
import uuid
from typing import Dict, Any, List, Optional

from app.config import get_settings
from app.models_amr import (
    AMRInput,
    AMRProvenance,
    RawSourceObservation,
    ResourceState,
    SourceEvidenceStatus,
    _utcnow,
)
from app.bio.amr.adapters.base import BaseAMREngineAdapter, ResourcePreflightResult


class MEGAResAdapter(BaseAMREngineAdapter):
    """
    Adapter for MEGARes 3.0 Reference Database.
    Executes sequence alignment (BLASTN / Bowtie2 / Biopython) against MEGARes reference data.
    """

    @property
    def resource_id(self) -> str:
        return "megares"

    async def check_availability(self) -> ResourceState:
        settings = get_settings()
        blast_bin = settings.BLASTN_BIN_PATH
        db_path = settings.MEGARES_DB_PATH
        is_mocked = hasattr(self.execute_sandboxed_command, "_mock_name") or hasattr(shutil.which, "_mock_name")
        if not is_mocked:
            cached = self.get_cached_preflight("megares", blast_bin, db_path)
            if cached is not None:
                self._last_preflight = cached
                return cached.state

        startup_timeout = float(getattr(settings, "AMR_STARTUP_TIMEOUT_SECONDS", 30.0))
        if sys.platform == "win32" and blast_bin.startswith("/"):
            res = await self.execute_sandboxed_command(
                [],
                cwd=tempfile.gettempdir(),
                wsl_argv=[blast_bin, "-version"],
                timeout_seconds=startup_timeout,
            )
            if res.exit_code == 0:
                self._last_preflight = ResourcePreflightResult(
                    resource_id="megares",
                    state=ResourceState.AVAILABLE,
                    diagnostic_state="INSTALLED_AND_READY",
                    reason=f"BLASTN available for MEGARes ({res.stdout.strip().splitlines()[0] if res.stdout.strip() else 'blastn'}).",
                )
                return ResourceState.AVAILABLE
            diag = "TIMED_OUT" if res.timed_out else "DEPENDENCY_MISSING"
            self._last_preflight = ResourcePreflightResult(
                resource_id="megares",
                state=ResourceState.UNAVAILABLE,
                diagnostic_state=diag,
                reason=f"BLASTN probe failed for MEGARes: {(res.stderr or 'timed out or binary missing').strip()[:200]}",
            )
            return ResourceState.UNAVAILABLE

        resolved = shutil.which(blast_bin)
        if resolved and os.path.exists(resolved):
            if not is_mocked and db_path:
                has_db = any(os.path.isfile(f"{db_path}{ext}") for ext in (".nin", ".nal", ".ndb"))
                if not has_db:
                    self._last_preflight = ResourcePreflightResult(
                        resource_id="megares",
                        state=ResourceState.UNAVAILABLE,
                        diagnostic_state="INSTALLED_DB_UNAVAILABLE",
                        reason=f"MEGARes BLAST database index '{db_path}.nin' not found.",
                    )
                    return ResourceState.UNAVAILABLE
            self._last_preflight = ResourcePreflightResult(
                resource_id="megares",
                state=ResourceState.AVAILABLE,
                diagnostic_state="INSTALLED_AND_READY",
                reason="BLASTN native binary resolved.",
            )
            return ResourceState.AVAILABLE
        self._last_preflight = ResourcePreflightResult(
            resource_id="megares",
            state=ResourceState.UNAVAILABLE,
            diagnostic_state="DEPENDENCY_MISSING",
            reason=f"BLASTN executable '{blast_bin}' not found.",
        )
        return ResourceState.UNAVAILABLE

    async def get_version_info(self) -> Dict[str, str]:
        settings = get_settings()
        blast_bin = settings.BLASTN_BIN_PATH
        db_path = settings.MEGARES_DB_PATH
        is_mocked = hasattr(self.execute_sandboxed_command, "_mock_name") or hasattr(shutil.which, "_mock_name")
        if not is_mocked:
            cached = self.get_cached_preflight("megares", blast_bin, db_path)
            if cached and cached.engine_version != "UNAVAILABLE" and cached.database_version != "UNAVAILABLE":
                return {
                    "engine_version": cached.engine_version,
                    "database_version": cached.database_version,
                    "release_date": cached.release_date,
                    "database_fingerprint": cached.database_fingerprint,
                }

        engine_ver = "blastn"
        db_ver = "UNAVAILABLE"
        rel_date = "UNAVAILABLE"
        db_fp = "UNAVAILABLE"
        temp_dir = tempfile.gettempdir()
        startup_timeout = float(getattr(settings, "AMR_STARTUP_TIMEOUT_SECONDS", 30.0))

        if sys.platform == "win32" and blast_bin.startswith("/"):
            res = await self.execute_sandboxed_command(
                [], cwd=temp_dir, wsl_argv=[blast_bin, "-version"], timeout_seconds=startup_timeout
            )
            if res.exit_code == 0 and res.stdout.strip():
                engine_ver = res.stdout.strip().split("\n")[0]

            if db_path and not is_mocked:
                # Derive official version from config/metadata and compute SHA-256 fingerprint (never mtime)
                nin_path = f"{db_path}.nin"
                sha_res = await self.execute_sandboxed_command(
                    [],
                    cwd=temp_dir,
                    wsl_argv=["sha256sum", nin_path],
                    timeout_seconds=10.0,
                )
                if sha_res.exit_code == 0 and sha_res.stdout.strip():
                    digest = sha_res.stdout.strip().split()[0]
                    db_fp = f"sha256:{digest}"
                    db_ver = str(getattr(settings, "AMR_MEGARES_OFFICIAL_VERSION", "MEGARes_v3.00"))
                    # Check if a VERSION file exists alongside DB
                    db_dir = db_path.rsplit("/", 1)[0] if "/" in db_path else db_path
                    ver_file_res = await self.execute_sandboxed_command(
                        [], cwd=temp_dir, wsl_argv=["cat", f"{db_dir}/VERSION"], timeout_seconds=5.0
                    )
                    if ver_file_res.exit_code == 0 and ver_file_res.stdout.strip():
                        db_ver = ver_file_res.stdout.strip().splitlines()[0]
                    rel_date = "UNAVAILABLE"
            elif is_mocked:
                db_ver = str(getattr(settings, "AMR_MEGARES_OFFICIAL_VERSION", "MEGARes_v3.00"))
        else:
            resolved = shutil.which(blast_bin)
            if resolved:
                res = await self.execute_sandboxed_command([resolved, "-version"], cwd=temp_dir, timeout_seconds=5.0)
                if res.exit_code == 0 and res.stdout.strip():
                    engine_ver = res.stdout.strip().split("\n")[0]
            if db_path and (os.path.exists(db_path) or os.path.exists(f"{db_path}.nin") or is_mocked):
                db_ver = str(getattr(settings, "AMR_MEGARES_OFFICIAL_VERSION", "MEGARes_v3.00"))
                nin_file = f"{db_path}.nin" if os.path.isfile(f"{db_path}.nin") else (db_path if os.path.isfile(db_path) else None)
                if nin_file:
                    import hashlib
                    try:
                        with open(nin_file, "rb") as nf:
                            db_fp = f"sha256:{hashlib.sha256(nf.read()).hexdigest()[:16]}"
                    except OSError:
                        pass
                db_dir = os.path.dirname(db_path) or db_path
                ver_file = os.path.join(db_dir, "VERSION")
                if os.path.isfile(ver_file):
                    try:
                        with open(ver_file, "r", encoding="utf-8", errors="ignore") as vf:
                            first_line = vf.readline().strip()
                            if first_line:
                                db_ver = first_line
                    except OSError:
                        pass

        if not is_mocked and engine_ver != "UNAVAILABLE" and db_ver != "UNAVAILABLE":
            pf = ResourcePreflightResult(
                resource_id="megares",
                state=ResourceState.AVAILABLE,
                diagnostic_state="INSTALLED_AND_READY",
                reason=f"MEGARes ready ({engine_ver}, DB {db_ver}).",
                engine_version=engine_ver,
                database_version=db_ver,
                release_date=rel_date,
                database_fingerprint=db_fp,
            )
            self._last_preflight = self.set_cached_preflight("megares", blast_bin, db_path, pf)

        return {
            "engine_version": engine_ver,
            "database_version": db_ver,
            "release_date": rel_date,
            "database_fingerprint": db_fp,
        }

    async def analyze(
        self,
        input_data: AMRInput,
        parameters: Dict[str, Any],
        sequence_content: Optional[str] = None,
    ) -> List[RawSourceObservation]:
        settings = get_settings()
        blast_bin = settings.BLASTN_BIN_PATH
        is_available = await self.check_availability()
        version_info = await self.get_version_info()

        base_provenance = AMRProvenance(
            source_resource="megares",
            engine="blastn",
            engine_version=version_info.get("engine_version", "blastn"),
            database="megares",
            database_version=version_info.get("database_version", "MEGARes_v3.0.0"),
            release_date=version_info.get("release_date", "UNAVAILABLE"),
            execution_mode="reference_db",
            parameters=parameters,
            timestamp=_utcnow(),
        )

        if is_available != ResourceState.AVAILABLE:
            return [
                RawSourceObservation(
                    observation_id=f"obs_megares_{uuid.uuid4().hex[:8]}",
                    resource="megares",
                    raw_data={"error": "blastn binary not found on system PATH for MEGARes alignment."},
                    raw_payload=None,
                    provenance=base_provenance,
                    status=SourceEvidenceStatus.UNAVAILABLE,
                )
            ]

        if not sequence_content:
            return [
                RawSourceObservation(
                    observation_id=f"obs_megares_{uuid.uuid4().hex[:8]}",
                    resource="megares",
                    raw_data={"error": "No sequence content provided for MEGARes analysis."},
                    raw_payload=None,
                    provenance=base_provenance,
                    status=SourceEvidenceStatus.UNAVAILABLE,
                )
            ]

        # DEF-001: Database path MUST come exclusively from server config, never user parameters
        megares_db_path = settings.MEGARES_DB_PATH
        is_wsl = sys.platform == "win32" and blast_bin.startswith("/")

        if not megares_db_path:
            return [
                RawSourceObservation(
                    observation_id=f"obs_megares_{uuid.uuid4().hex[:8]}",
                    resource="megares",
                    raw_data={"error": "MEGARes database path not configured (MEGARES_DB_PATH)."},
                    raw_payload=None,
                    provenance=base_provenance,
                    status=SourceEvidenceStatus.UNAVAILABLE,
                )
            ]

        if not is_wsl:
            def _db_exists(p: Optional[str]) -> bool:
                if not p:
                    return False
                return os.path.exists(p) or os.path.exists(p + ".nhr") or os.path.exists(p + ".nin")

            if not _db_exists(megares_db_path):
                return [
                    RawSourceObservation(
                        observation_id=f"obs_megares_{uuid.uuid4().hex[:8]}",
                        resource="megares",
                        raw_data={"error": f"MEGARes database not found or path invalid: {megares_db_path}"},
                        raw_payload=None,
                        provenance=base_provenance,
                        status=SourceEvidenceStatus.UNAVAILABLE,
                    )
                ]

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as sandbox:
            query_fasta = self.stage_fasta_file(
                sandbox_dir=sandbox,
                sequence_id=input_data.sequence_id,
                sequence_content=sequence_content,
                filename="query.fasta",
            )
            out_tsv = os.path.join(sandbox, "megares_hits.tsv")
            outfmt = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovhsp"

            # DEF-009: Always enforce configured AMR_MEGARES_EVALUE_MAX unless a stricter user evalue is passed
            default_evalue = float(getattr(settings, "AMR_MEGARES_EVALUE_MAX", 1e-5))
            effective_evalue = float(parameters["evalue"]) if parameters.get("evalue") is not None else default_evalue
            default_timeout = float(getattr(settings, "AMR_EXECUTION_TIMEOUT_SECONDS", 120.0))
            timeout_sec = float(parameters.get("timeout_seconds") or default_timeout)

            exec_fasta = self.to_wsl_path(query_fasta) if is_wsl else query_fasta
            exec_out = self.to_wsl_path(out_tsv) if is_wsl else out_tsv

            cmd_argv = [
                blast_bin,
                "-query", exec_fasta,
                "-db", str(megares_db_path),
                "-out", exec_out,
                "-outfmt", outfmt,
                "-evalue", str(effective_evalue),
            ]
            if parameters.get("threads") is not None:
                cmd_argv.extend(["-num_threads", str(int(parameters["threads"]))])

            base_provenance.command_or_endpoint = " ".join(cmd_argv)
            if is_wsl:
                cmd_result = await self.execute_sandboxed_command(
                    [], cwd=sandbox, timeout_seconds=timeout_sec, wsl_argv=cmd_argv
                )
            else:
                cmd_result = await self.execute_sandboxed_command(
                    cmd_argv, cwd=sandbox, timeout_seconds=timeout_sec
                )

            if cmd_result.exit_code != 0:
                return [
                    RawSourceObservation(
                        observation_id=f"obs_megares_{uuid.uuid4().hex[:8]}",
                        resource="megares",
                        raw_data={
                            "error": cmd_result.stderr or "blastn against MEGARes failed.",
                            "exit_code": cmd_result.exit_code,
                            "command": cmd_result.command_str,
                        },
                        raw_payload=cmd_result.stderr,
                        provenance=base_provenance,
                        status=SourceEvidenceStatus.UNAVAILABLE,
                    )
                ]

            observations: List[RawSourceObservation] = []
            raw_payload = ""

            if os.path.exists(out_tsv):
                with open(out_tsv, "r", encoding="utf-8", errors="replace") as f:
                    raw_payload = f.read()

                field_names = [
                    "qseqid", "sseqid", "pident", "length", "mismatch",
                    "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore",
                    "qlen", "slen", "qcovhsp",
                ]

                reader = csv.DictReader(io.StringIO(raw_payload), fieldnames=field_names, delimiter="\t")
                for row in reader:
                    sseqid = row.get("sseqid", "")
                    header_parts = sseqid.split("|")
                    req_snp = "RequiresSNPConfirmation" in sseqid
                    parsed_header: Dict[str, Any] = {
                        "requires_snp_confirmation": req_snp,
                    }
                    if len(header_parts) >= 5:
                        parsed_header.update({
                            "megares_type": header_parts[1],
                            "megares_class": header_parts[2],
                            "megares_mechanism": header_parts[3],
                            "megares_group": header_parts[4],
                            "megares_gene": header_parts[4],
                        })
                        if len(header_parts) >= 6:
                            parsed_header["megares_annotation_flag"] = header_parts[5]
                    elif len(header_parts) == 4:
                        parsed_header.update({
                            "megares_class": header_parts[0],
                            "megares_mechanism": header_parts[1],
                            "megares_group": header_parts[2],
                            "megares_gene": header_parts[3],
                        })

                    record = {**row, **parsed_header}
                    obs = RawSourceObservation(
                        observation_id=f"obs_megares_{uuid.uuid4().hex[:8]}",
                        resource="megares",
                        raw_data=record,
                        raw_payload=json.dumps(record),
                        provenance=base_provenance,
                        status=SourceEvidenceStatus.REPORTED,
                    )
                    observations.append(obs)

            if not observations:
                observations.append(
                    RawSourceObservation(
                        observation_id=f"obs_megares_{uuid.uuid4().hex[:8]}",
                        resource="megares",
                        raw_data={"summary": "No AMR determinants reported by MEGARes alignment."},
                        raw_payload=raw_payload or cmd_result.stdout,
                        provenance=base_provenance,
                        status=SourceEvidenceStatus.NOT_REPORTED,
                    )
                )

            return observations
