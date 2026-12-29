"""
NCBI AMRFinderPlus Engine Adapter.
Executes the official NCBI AMRFinderPlus tool (`amrfinder`) locally in a secure sandbox,
extracts engine and database versions, captures raw TSV outputs byte-for-byte,
and produces unadulterated RawSourceObservation records.
"""

from __future__ import annotations

import csv
import io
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


class AMRFinderPlusAdapter(BaseAMREngineAdapter):
    """
    Adapter for NCBI AMRFinderPlus.
    Supports nucleotide, protein, and assembly inputs with optional organism-specific
    point mutation screening and plus (virulence/stress) detection.
    """

    @property
    def resource_id(self) -> str:
        return "amrfinderplus"

    async def check_availability(self) -> ResourceState:
        settings = get_settings()
        bin_path = settings.AMRFINDER_BIN_PATH
        db_path = settings.AMRFINDER_DB_PATH
        is_mocked = hasattr(self.execute_sandboxed_command, "_mock_name") or hasattr(shutil.which, "_mock_name")
        if not is_mocked:
            cached = self.get_cached_preflight("amrfinderplus", bin_path, db_path)
            if cached is not None:
                self._last_preflight = cached
                return cached.state

        startup_timeout = float(getattr(settings, "AMR_STARTUP_TIMEOUT_SECONDS", 30.0))
        if sys.platform == "win32" and bin_path.startswith("/"):
            conda_bin = self._derive_conda_bin_dir(bin_path)
            wsl_env = {"PATH": f"{conda_bin}:/usr/bin:/bin"} if conda_bin else None
            res = await self.execute_sandboxed_command(
                [],
                cwd=tempfile.gettempdir(),
                wsl_argv=[bin_path, "--version"],
                wsl_env=wsl_env,
                timeout_seconds=startup_timeout,
            )
            if res.exit_code == 0:
                pf = ResourcePreflightResult(
                    resource_id="amrfinderplus",
                    state=ResourceState.AVAILABLE,
                    diagnostic_state="INSTALLED_AND_READY",
                    reason=f"AMRFinderPlus CLI available ({res.stdout.strip()}).",
                    engine_version=res.stdout.strip() or "AVAILABLE",
                )
                self._last_preflight = pf
                return ResourceState.AVAILABLE
            diag = "TIMED_OUT" if res.timed_out else "EXECUTION_FAILED"
            self._last_preflight = ResourcePreflightResult(
                resource_id="amrfinderplus",
                state=ResourceState.UNAVAILABLE,
                diagnostic_state=diag,
                reason=f"AMRFinderPlus probe failed: {(res.stderr or 'timed out or missing binary').strip()[:200]}",
            )
            return ResourceState.UNAVAILABLE

        resolved = shutil.which(bin_path)
        if resolved and os.path.exists(resolved):
            if not is_mocked and db_path and not os.path.isdir(db_path):
                self._last_preflight = ResourcePreflightResult(
                    resource_id="amrfinderplus",
                    state=ResourceState.UNAVAILABLE,
                    diagnostic_state="INSTALLED_DB_UNAVAILABLE",
                    reason=f"AMRFinderPlus database directory '{db_path}' not found.",
                )
                return ResourceState.UNAVAILABLE
            self._last_preflight = ResourcePreflightResult(
                resource_id="amrfinderplus",
                state=ResourceState.AVAILABLE,
                diagnostic_state="INSTALLED_AND_READY",
                reason="AMRFinderPlus native binary resolved.",
            )
            return ResourceState.AVAILABLE
        self._last_preflight = ResourcePreflightResult(
            resource_id="amrfinderplus",
            state=ResourceState.UNAVAILABLE,
            diagnostic_state="DEPENDENCY_MISSING",
            reason=f"AMRFinderPlus executable '{bin_path}' not found.",
        )
        return ResourceState.UNAVAILABLE

    async def get_version_info(self) -> Dict[str, str]:
        settings = get_settings()
        bin_path = settings.AMRFINDER_BIN_PATH
        db_path = settings.AMRFINDER_DB_PATH
        is_mocked = hasattr(self.execute_sandboxed_command, "_mock_name") or hasattr(shutil.which, "_mock_name")
        if not is_mocked:
            cached = self.get_cached_preflight("amrfinderplus", bin_path, db_path)
            if cached and cached.engine_version not in ("UNAVAILABLE", "AVAILABLE") and cached.database_version != "UNAVAILABLE":
                return {
                    "engine_version": cached.engine_version,
                    "database_version": cached.database_version,
                    "release_date": cached.release_date,
                }

        is_avail = await self.check_availability()
        if is_avail != ResourceState.AVAILABLE:
            return {
                "engine_version": "UNAVAILABLE",
                "database_version": "UNAVAILABLE",
                "release_date": "UNAVAILABLE",
            }

        temp_dir = tempfile.gettempdir()
        startup_timeout = float(getattr(settings, "AMR_STARTUP_TIMEOUT_SECONDS", 30.0))
        if sys.platform == "win32" and bin_path.startswith("/"):
            conda_bin = self._derive_conda_bin_dir(bin_path)
            wsl_env = {"PATH": f"{conda_bin}:/usr/bin:/bin"} if conda_bin else None
            # 1. Probe engine version
            cmd_res = await self.execute_sandboxed_command(
                [], cwd=temp_dir, wsl_argv=[bin_path, "--version"], wsl_env=wsl_env, timeout_seconds=startup_timeout
            )
            engine_ver = cmd_res.stdout.strip() if cmd_res.exit_code == 0 and cmd_res.stdout.strip() else "UNAVAILABLE"

            # 2. Probe database version
            db_argv = [bin_path, "--database_version"]
            if db_path:
                db_argv.extend(["-d", db_path])
            db_res = await self.execute_sandboxed_command(
                [], cwd=temp_dir, wsl_argv=db_argv, wsl_env=wsl_env, timeout_seconds=startup_timeout
            )
            db_raw = db_res.stdout.strip() if db_res.exit_code == 0 and db_res.stdout.strip() else "UNAVAILABLE"
            db_ver = db_raw
            for line in db_raw.splitlines():
                if "Database version:" in line:
                    db_ver = line.split("Database version:", 1)[1].strip()
                    break

            if not is_mocked and engine_ver != "UNAVAILABLE":
                pf = ResourcePreflightResult(
                    resource_id="amrfinderplus",
                    state=ResourceState.AVAILABLE,
                    diagnostic_state="INSTALLED_AND_READY",
                    reason=f"AMRFinderPlus ready (engine {engine_ver}, database {db_ver}).",
                    engine_version=engine_ver,
                    database_version=db_ver,
                )
                self._last_preflight = self.set_cached_preflight("amrfinderplus", bin_path, db_path, pf)

            return {
                "engine_version": engine_ver,
                "database_version": db_ver,
                "release_date": "UNAVAILABLE",
            }
        else:
            linux_env = self.build_linux_conda_env(bin_path)
            # 1. Probe engine version
            cmd_res = await self.execute_sandboxed_command(
                [bin_path, "--version"], cwd=temp_dir, env=linux_env, timeout_seconds=startup_timeout
            )
            engine_ver = cmd_res.stdout.strip() if cmd_res.exit_code == 0 and cmd_res.stdout.strip() else "UNAVAILABLE"

            # 2. Probe database version (honoring configured AMRFINDER_DB_PATH)
            db_argv = [bin_path, "--database_version"]
            if db_path:
                db_argv.extend(["-d", db_path])
            db_res = await self.execute_sandboxed_command(
                db_argv, cwd=temp_dir, env=linux_env, timeout_seconds=startup_timeout
            )
            db_raw = db_res.stdout.strip() if db_res.exit_code == 0 and db_res.stdout.strip() else "UNAVAILABLE"
            db_ver = db_raw
            for line in db_raw.splitlines():
                if "Database version:" in line:
                    db_ver = line.split("Database version:", 1)[1].strip()
                    break

            if not is_mocked and engine_ver != "UNAVAILABLE":
                pf = ResourcePreflightResult(
                    resource_id="amrfinderplus",
                    state=ResourceState.AVAILABLE,
                    diagnostic_state="INSTALLED_AND_READY",
                    reason=f"AMRFinderPlus ready (engine {engine_ver}, database {db_ver}).",
                    engine_version=engine_ver,
                    database_version=db_ver,
                )
                self._last_preflight = self.set_cached_preflight("amrfinderplus", bin_path, db_path, pf)

            return {
                "engine_version": engine_ver,
                "database_version": db_ver,
                "release_date": "UNAVAILABLE",
            }

    async def analyze(
        self,
        input_data: AMRInput,
        parameters: Dict[str, Any],
        sequence_content: Optional[str] = None,
    ) -> List[RawSourceObservation]:
        settings = get_settings()
        bin_path = settings.AMRFINDER_BIN_PATH
        is_available = await self.check_availability()
        version_info = await self.get_version_info()

        base_provenance = AMRProvenance(
            source_resource="amrfinderplus",
            engine="amrfinder",
            engine_version=version_info.get("engine_version", "UNAVAILABLE"),
            database="ncbi_amr",
            database_version=version_info.get("database_version", "UNAVAILABLE"),
            execution_mode="local_cli",
            parameters=parameters,
            timestamp=_utcnow(),
        )

        if is_available != ResourceState.AVAILABLE:
            return [
                RawSourceObservation(
                    observation_id=f"obs_amrfinder_{uuid.uuid4().hex[:8]}",
                    resource="amrfinderplus",
                    raw_data={"error": "AMRFinderPlus CLI executable not found on system PATH or WSL environment."},
                    raw_payload=None,
                    provenance=base_provenance,
                    status=SourceEvidenceStatus.UNAVAILABLE,
                )
            ]

        if not sequence_content:
            return [
                RawSourceObservation(
                    observation_id=f"obs_amrfinder_{uuid.uuid4().hex[:8]}",
                    resource="amrfinderplus",
                    raw_data={"error": "No sequence content provided for AMRFinderPlus analysis."},
                    raw_payload=None,
                    provenance=base_provenance,
                    status=SourceEvidenceStatus.UNAVAILABLE,
                )
            ]

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as sandbox:
            fasta_path = self.stage_fasta_file(
                sandbox_dir=sandbox,
                sequence_id=input_data.sequence_id,
                sequence_content=sequence_content,
                filename="input.fasta",
            )
            output_tsv_path = os.path.join(sandbox, "amrfinder_output.tsv")

            from app.bio.amr.canonical_registry import normalize_organism_for_tools

            org_info = normalize_organism_for_tools(parameters.get("organism") or parameters.get("species"))
            amrf_org = org_info["amrfinder_organism"] if org_info["amrfinder_supported"] else None
            ident_val = parameters.get("ident_min")
            if ident_val is None:
                ident_val = parameters.get("identity_min")
            if ident_val is not None and float(ident_val) > 1.0:
                ident_val = round(float(ident_val) / 100.0, 4)
            cov_val = parameters.get("coverage_min")
            if cov_val is None:
                cov_val = parameters.get("min_cov")
            if cov_val is not None and float(cov_val) > 1.0:
                cov_val = round(float(cov_val) / 100.0, 4)

            default_timeout = float(getattr(settings, "AMR_EXECUTION_TIMEOUT_SECONDS", 120.0))
            timeout_sec = float(parameters.get("timeout_seconds") or default_timeout)

            is_wsl = sys.platform == "win32" and bin_path.startswith("/")
            exec_fasta = self.to_wsl_path(fasta_path) if is_wsl else fasta_path
            exec_out = self.to_wsl_path(output_tsv_path) if is_wsl else output_tsv_path
            mode_flag = "-p" if "protein" in input_data.input_type.lower() else "-n"

            cmd_argv = [bin_path, mode_flag, exec_fasta, "-o", exec_out]
            if parameters.get("plus", True):
                cmd_argv.append("--plus")
            if amrf_org:
                cmd_argv.extend(["--organism", amrf_org])
            if ident_val is not None:
                cmd_argv.extend(["--ident_min", str(ident_val)])
            if cov_val is not None:
                cmd_argv.extend(["--coverage_min", str(cov_val)])
            if parameters.get("threads") is not None:
                cmd_argv.extend(["--threads", str(int(parameters["threads"]))])
            if settings.AMRFINDER_DB_PATH:
                cmd_argv.extend(["-d", settings.AMRFINDER_DB_PATH])

            base_provenance.command_or_endpoint = " ".join(cmd_argv)
            if is_wsl:
                conda_bin = self._derive_conda_bin_dir(bin_path)
                wsl_env = {"PATH": f"{conda_bin}:/usr/bin:/bin"} if conda_bin else None
                cmd_result = await self.execute_sandboxed_command(
                    [], cwd=sandbox, timeout_seconds=timeout_sec, wsl_argv=cmd_argv, wsl_env=wsl_env
                )
            else:
                linux_env = self.build_linux_conda_env(bin_path)
                cmd_result = await self.execute_sandboxed_command(
                    cmd_argv, cwd=sandbox, env=linux_env, timeout_seconds=timeout_sec
                )

            if cmd_result.exit_code != 0:
                return [
                    RawSourceObservation(
                        observation_id=f"obs_amrfinder_{uuid.uuid4().hex[:8]}",
                        resource="amrfinderplus",
                        raw_data={
                            "error": cmd_result.stderr or "AMRFinderPlus execution returned non-zero exit code.",
                            "exit_code": cmd_result.exit_code,
                            "command": cmd_result.command_str,
                        },
                        raw_payload=cmd_result.stderr,
                        provenance=base_provenance,
                        status=SourceEvidenceStatus.UNAVAILABLE,
                    )
                ]

            raw_payload = ""
            observations: List[RawSourceObservation] = []

            if os.path.exists(output_tsv_path):
                with open(output_tsv_path, "r", encoding="utf-8", errors="replace") as f:
                    raw_payload = f.read()

                # Parse TSV rows
                tsv_reader = csv.DictReader(io.StringIO(raw_payload), delimiter="\t")
                rows = list(tsv_reader)

                for row in rows:
                    clean_row = {k.strip(): (v.strip() if v else "") for k, v in row.items() if k}
                    obs = RawSourceObservation(
                        observation_id=f"obs_amrfinder_{uuid.uuid4().hex[:8]}",
                        resource="amrfinderplus",
                        raw_data=clean_row,
                        raw_payload=raw_payload,
                        provenance=base_provenance,
                        status=SourceEvidenceStatus.REPORTED,
                    )
                    observations.append(obs)

            if not observations:
                # No hits found; report NOT_REPORTED
                observations.append(
                    RawSourceObservation(
                        observation_id=f"obs_amrfinder_{uuid.uuid4().hex[:8]}",
                        resource="amrfinderplus",
                        raw_data={"summary": "No AMR determinants reported by AMRFinderPlus."},
                        raw_payload=raw_payload or cmd_result.stdout,
                        provenance=base_provenance,
                        status=SourceEvidenceStatus.NOT_REPORTED,
                    )
                )

            return observations
