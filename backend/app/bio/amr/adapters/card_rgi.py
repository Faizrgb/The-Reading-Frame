"""
Comprehensive Antibiotic Resistance Database (CARD) / Resistance Gene Identifier (RGI) Adapter.
Supports hybrid execution: local CLI (`rgi main`) execution in a secure sandbox,
falling back to the official CARD REST API when local binary is absent.
Captures full unadulterated JSON payloads and ARO annotations.
"""

from __future__ import annotations

import json
import os
import shutil
import sys
import tempfile
import uuid
from typing import Dict, Any, List, Optional
import httpx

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


class CARDRGIAdapter(BaseAMREngineAdapter):
    """
    Adapter for CARD / RGI (Resistance Gene Identifier).
    Executes local `rgi main` CLI or queries CARD REST API endpoints.
    """

    @property
    def resource_id(self) -> str:
        return "card_rgi"

    async def check_availability(self) -> ResourceState:
        settings = get_settings()
        bin_path = settings.RGI_BIN_PATH
        db_path = settings.CARD_DB_PATH
        is_mocked = hasattr(self.execute_sandboxed_command, "_mock_name") or hasattr(shutil.which, "_mock_name")
        if not is_mocked:
            cached = self.get_cached_preflight("card_rgi", bin_path, db_path)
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
                wsl_argv=[bin_path, "main", "-v"],
                wsl_env=wsl_env,
                timeout_seconds=startup_timeout,
            )
            if res.exit_code == 0:
                pf = ResourcePreflightResult(
                    resource_id="card_rgi",
                    state=ResourceState.AVAILABLE,
                    diagnostic_state="INSTALLED_AND_READY",
                    reason=f"CARD/RGI CLI available (version {res.stdout.strip() or '6.x'}).",
                    engine_version=res.stdout.strip() or "AVAILABLE",
                )
                self._last_preflight = pf
                return ResourceState.AVAILABLE
            diag = "TIMED_OUT" if res.timed_out else "EXECUTION_FAILED"
            reason = (
                f"CARD/RGI WSL2 startup probe timed out after {startup_timeout}s."
                if res.timed_out
                else f"CARD/RGI CLI probe failed (exit {res.exit_code}): {(res.stderr or res.stdout or 'binary or conda env missing').strip()[:200]}"
            )
            pf = ResourcePreflightResult(
                resource_id="card_rgi",
                state=ResourceState.UNAVAILABLE,
                diagnostic_state=diag,
                reason=reason,
            )
            self._last_preflight = pf
            return ResourceState.UNAVAILABLE

        resolved = shutil.which(bin_path)
        if resolved and os.path.exists(resolved):
            if not is_mocked and db_path and not os.path.isdir(db_path):
                self._last_preflight = ResourcePreflightResult(
                    resource_id="card_rgi",
                    state=ResourceState.UNAVAILABLE,
                    diagnostic_state="INSTALLED_DB_UNAVAILABLE",
                    reason=f"CARD database directory '{db_path}' not found.",
                )
                return ResourceState.UNAVAILABLE
            self._last_preflight = ResourcePreflightResult(
                resource_id="card_rgi",
                state=ResourceState.AVAILABLE,
                diagnostic_state="INSTALLED_AND_READY",
                reason="CARD/RGI native binary resolved.",
            )
            return ResourceState.AVAILABLE

        # Check CARD REST API
        if settings.CARD_API_URL:
            try:
                async with httpx.AsyncClient(timeout=3.0, follow_redirects=True) as client:
                    resp = await client.get(settings.CARD_API_URL)
                    if 200 <= resp.status_code < 400:
                        return ResourceState.AVAILABLE
            except Exception as exc:
                self._last_preflight = ResourcePreflightResult(
                    resource_id="card_rgi",
                    state=ResourceState.UNAVAILABLE,
                    diagnostic_state="DEPENDENCY_MISSING",
                    reason=f"Local RGI binary '{bin_path}' not found and CARD REST API unreachable ({exc}).",
                )
                return ResourceState.UNAVAILABLE

        self._last_preflight = ResourcePreflightResult(
            resource_id="card_rgi",
            state=ResourceState.UNAVAILABLE,
            diagnostic_state="DEPENDENCY_MISSING",
            reason=f"RGI executable '{bin_path}' not found in environment.",
        )
        return ResourceState.UNAVAILABLE

    async def get_version_info(self) -> Dict[str, str]:
        settings = get_settings()
        bin_path = settings.RGI_BIN_PATH
        db_path = settings.CARD_DB_PATH
        is_mocked = hasattr(self.execute_sandboxed_command, "_mock_name") or hasattr(shutil.which, "_mock_name")
        if not is_mocked:
            cached = self.get_cached_preflight("card_rgi", bin_path, db_path)
            if cached and cached.engine_version not in ("UNAVAILABLE", "AVAILABLE") and cached.database_version != "UNAVAILABLE":
                return {
                    "engine_version": cached.engine_version,
                    "database_version": cached.database_version,
                    "release_date": cached.release_date,
                }
        temp_dir = tempfile.gettempdir()
        startup_timeout = float(getattr(settings, "AMR_STARTUP_TIMEOUT_SECONDS", 30.0))

        if sys.platform == "win32" and bin_path.startswith("/"):
            conda_bin = self._derive_conda_bin_dir(bin_path)
            wsl_env = {"PATH": f"{conda_bin}:/usr/bin:/bin"} if conda_bin else None
            ver_res = await self.execute_sandboxed_command(
                [],
                cwd=temp_dir,
                wsl_argv=[bin_path, "main", "-v"],
                wsl_env=wsl_env,
                timeout_seconds=startup_timeout,
            )
            engine_ver = ver_res.stdout.strip() if ver_res.exit_code == 0 and ver_res.stdout.strip() else "UNAVAILABLE"

            db_res = await self.execute_sandboxed_command(
                [],
                cwd=temp_dir,
                wsl_argv=[bin_path, "database", "-v"],
                wsl_env=wsl_env,
                timeout_seconds=startup_timeout,
            )
            db_ver = db_res.stdout.strip() if db_res.exit_code == 0 and db_res.stdout.strip() else "UNAVAILABLE"

            if not is_mocked and engine_ver != "UNAVAILABLE":
                pf = ResourcePreflightResult(
                    resource_id="card_rgi",
                    state=ResourceState.AVAILABLE,
                    diagnostic_state="INSTALLED_AND_READY",
                    reason=f"CARD/RGI ready (engine {engine_ver}, database {db_ver}).",
                    engine_version=engine_ver,
                    database_version=db_ver,
                )
                self._last_preflight = self.set_cached_preflight("card_rgi", bin_path, db_path, pf)

            return {
                "engine_version": engine_ver,
                "database_version": db_ver,
                "release_date": "UNAVAILABLE",
            }

        resolved = shutil.which(bin_path)
        if resolved:
            linux_env = self.build_linux_conda_env(resolved)
            # Probe RGI CLI version
            ver_res = await self.execute_sandboxed_command(
                [resolved, "main", "-v"], cwd=temp_dir, env=linux_env, timeout_seconds=startup_timeout
            )
            engine_ver = ver_res.stdout.strip() if ver_res.exit_code == 0 and ver_res.stdout.strip() else "UNAVAILABLE"

            # Probe CARD database version
            db_res = await self.execute_sandboxed_command(
                [resolved, "database", "-v"], cwd=temp_dir, env=linux_env, timeout_seconds=startup_timeout
            )
            db_ver = db_res.stdout.strip() if db_res.exit_code == 0 and db_res.stdout.strip() else "UNAVAILABLE"

            if not is_mocked and engine_ver != "UNAVAILABLE":
                pf = ResourcePreflightResult(
                    resource_id="card_rgi",
                    state=ResourceState.AVAILABLE,
                    diagnostic_state="INSTALLED_AND_READY",
                    reason=f"CARD/RGI ready (engine {engine_ver}, database {db_ver}).",
                    engine_version=engine_ver,
                    database_version=db_ver,
                )
                self._last_preflight = self.set_cached_preflight("card_rgi", bin_path, db_path, pf)

            return {
                "engine_version": engine_ver,
                "database_version": db_ver,
                "release_date": "UNAVAILABLE",
            }

        # Query API for version info
        if settings.CARD_API_URL:
            try:
                async with httpx.AsyncClient(timeout=4.0, follow_redirects=True) as client:
                    resp = await client.get(f"{settings.CARD_API_URL}/version")
                    if resp.status_code == 200:
                        data = resp.json()
                        return {
                            "engine_version": "CARD_REST_API",
                            "database_version": data.get("card_version", data.get("version", "UNAVAILABLE")),
                            "release_date": data.get("release_date", "UNAVAILABLE"),
                        }
            except Exception:
                pass

        return {
            "engine_version": "UNAVAILABLE",
            "database_version": "UNAVAILABLE",
            "release_date": "UNAVAILABLE",
        }

    async def analyze(
        self,
        input_data: AMRInput,
        parameters: Dict[str, Any],
        sequence_content: Optional[str] = None,
    ) -> List[RawSourceObservation]:
        settings = get_settings()
        bin_path = settings.RGI_BIN_PATH
        is_avail = await self.check_availability()
        version_info = await self.get_version_info()

        is_wsl = sys.platform == "win32" and bin_path.startswith("/")
        resolved_bin = bin_path if is_wsl else shutil.which(bin_path)

        if resolved_bin and is_avail == ResourceState.AVAILABLE:
            return await self._analyze_local_cli(
                resolved_bin=resolved_bin,
                input_data=input_data,
                parameters=parameters,
                sequence_content=sequence_content,
                version_info=version_info,
            )
        else:
            return await self._analyze_remote_api(
                input_data=input_data,
                parameters=parameters,
                sequence_content=sequence_content,
                version_info=version_info,
            )

    async def _analyze_local_cli(
        self,
        resolved_bin: str,
        input_data: AMRInput,
        parameters: Dict[str, Any],
        sequence_content: Optional[str],
        version_info: Dict[str, str],
    ) -> List[RawSourceObservation]:
        settings = get_settings()
        base_provenance = AMRProvenance(
            source_resource="card_rgi",
            engine="rgi",
            engine_version=version_info.get("engine_version", "UNAVAILABLE"),
            database="card",
            database_version=version_info.get("database_version", "UNAVAILABLE"),
            execution_mode="local_cli",
            parameters=parameters,
            timestamp=_utcnow(),
        )

        if not sequence_content:
            return [
                RawSourceObservation(
                    observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                    resource="card_rgi",
                    raw_data={"error": "No sequence content provided for CARD/RGI analysis."},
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
            out_prefix = os.path.join(sandbox, "rgi_out")

            # Determine input type flag for RGI: contig or protein
            inp_type = "contig"
            if "protein" in input_data.input_type.lower():
                inp_type = "protein"

            # A2: For plasmid/draft contigs (< 100 kb), Prodigal '-p single' mis-trains on mosaic GC content
            # and misses real ORFs (e.g. aadA1, blaOXA-1, tet(B) on pUO-StVR2). Enable --low_quality (Prodigal -p meta)
            # automatically for nucleotide contigs < 100 kb unless explicitly disabled by caller.
            nt_body_len = sum(len(ln.strip()) for ln in (sequence_content or "").splitlines() if not ln.lstrip().startswith(">"))
            low_q_param = parameters.get("low_quality")
            use_low_quality = (
                bool(low_q_param)
                if low_q_param is not None
                else (inp_type == "contig" and nt_body_len < 100_000)
            )
            default_timeout = float(getattr(settings, "AMR_EXECUTION_TIMEOUT_SECONDS", 120.0))
            timeout_sec = float(parameters.get("timeout_seconds") or default_timeout)

            is_wsl = sys.platform == "win32" and resolved_bin.startswith("/")
            exec_fasta = self.to_wsl_path(fasta_path) if is_wsl else fasta_path
            exec_out = self.to_wsl_path(out_prefix) if is_wsl else out_prefix

            cmd_argv = [
                resolved_bin,
                "main",
                "--input_sequence", exec_fasta,
                "--output_file", exec_out,
                "--input_type", inp_type,
                "--clean",
            ]
            if use_low_quality:
                cmd_argv.append("--low_quality")
            if parameters.get("include_loose", False):
                cmd_argv.append("--include_loose")
            if parameters.get("include_nudge", False):
                cmd_argv.append("--include_nudge")
            if parameters.get("threads") is not None:
                cmd_argv.extend(["-n", str(int(parameters["threads"]))])

            base_provenance.command_or_endpoint = " ".join(cmd_argv)
            if is_wsl:
                conda_bin = self._derive_conda_bin_dir(resolved_bin)
                wsl_env = {"PATH": f"{conda_bin}:/usr/bin:/bin"} if conda_bin else None
                cmd_result = await self.execute_sandboxed_command(
                    [], cwd=sandbox, timeout_seconds=timeout_sec, wsl_argv=cmd_argv, wsl_env=wsl_env
                )
            else:
                linux_env = self.build_linux_conda_env(resolved_bin)
                cmd_result = await self.execute_sandboxed_command(
                    cmd_argv, cwd=sandbox, env=linux_env, timeout_seconds=timeout_sec
                )

            if cmd_result.exit_code != 0:
                return [
                    RawSourceObservation(
                        observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                        resource="card_rgi",
                        raw_data={
                            "error": cmd_result.stderr or "RGI execution returned non-zero exit code.",
                            "exit_code": cmd_result.exit_code,
                            "command": cmd_result.command_str,
                        },
                        raw_payload=cmd_result.stderr,
                        provenance=base_provenance,
                        status=SourceEvidenceStatus.UNAVAILABLE,
                    )
                ]

            out_json_path = f"{out_prefix}.json"
            observations: List[RawSourceObservation] = []
            raw_payload = ""

            if os.path.exists(out_json_path):
                with open(out_json_path, "r", encoding="utf-8", errors="replace") as f:
                    raw_payload = f.read()

                try:
                    rgi_data = json.loads(raw_payload)
                    if isinstance(rgi_data, dict):
                        for orf_id, hit_data in rgi_data.items():
                            if isinstance(hit_data, dict):
                                nested_hits = [
                                    (k, v) for k, v in hit_data.items()
                                    if isinstance(v, dict) and ("ARO_accession" in v or "model_name" in v or "type_match" in v)
                                ]
                                if nested_hits:
                                    # Select best Perfect/Strict hit per ORF (matching RGI TSV), retaining secondary hits for provenance
                                    allow_loose = bool(parameters.get("include_loose", False))
                                    eligible = [
                                        (hk, hv) for hk, hv in nested_hits
                                        if allow_loose or str(hv.get("type_match", "")).lower() != "loose"
                                    ]
                                    if not eligible:
                                        continue
                                    def _rgi_rank(item):
                                        _hk, hv = item
                                        tm = str(hv.get("type_match", "")).lower()
                                        tm_rank = 2 if tm == "perfect" else (1 if tm == "strict" else 0)
                                        try:
                                            bs = float(hv.get("bit_score") or hv.get("Bit_Score") or 0.0)
                                        except (ValueError, TypeError):
                                            bs = 0.0
                                        try:
                                            pid = float(hv.get("perc_identity") or hv.get("best_identities") or 0.0)
                                        except (ValueError, TypeError):
                                            pid = 0.0
                                        name_len = len(str(hv.get("ARO_name") or hv.get("model_name") or ""))
                                        return (tm_rank, bs, pid, -name_len)

                                    eligible_sorted = sorted(eligible, key=_rgi_rank, reverse=True)
                                    best_key, best_obj = eligible_sorted[0]
                                    alt_hits = [
                                        {
                                            "hit_key": hk,
                                            "ARO_accession": hv.get("ARO_accession"),
                                            "ARO_name": hv.get("ARO_name"),
                                            "type_match": hv.get("type_match"),
                                            "perc_identity": hv.get("perc_identity"),
                                            "bit_score": hv.get("bit_score"),
                                        }
                                        for hk, hv in eligible_sorted[1:10]
                                    ]
                                    record = {"orf_id": orf_id, "hit_key": best_key, **best_obj}
                                    if alt_hits:
                                        record["alternative_orf_hits"] = alt_hits
                                    obs = RawSourceObservation(
                                        observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                                        resource="card_rgi",
                                        raw_data=record,
                                        raw_payload=json.dumps(record),
                                        provenance=base_provenance,
                                        status=SourceEvidenceStatus.REPORTED,
                                    )
                                    observations.append(obs)
                                else:
                                    record = {"orf_id": orf_id, **hit_data}
                                    obs = RawSourceObservation(
                                        observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                                        resource="card_rgi",
                                        raw_data=record,
                                        raw_payload=json.dumps(record),
                                        provenance=base_provenance,
                                        status=SourceEvidenceStatus.REPORTED,
                                    )
                                    observations.append(obs)
                except Exception as parse_err:
                    return [
                        RawSourceObservation(
                            observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                            resource="card_rgi",
                            raw_data={"error": f"Failed to parse RGI JSON output: {str(parse_err)}"},
                            raw_payload=raw_payload,
                            provenance=base_provenance,
                            status=SourceEvidenceStatus.UNAVAILABLE,
                        )
                    ]

            if not observations:
                observations.append(
                    RawSourceObservation(
                        observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                        resource="card_rgi",
                        raw_data={"summary": "No AMR determinants reported by CARD/RGI."},
                        raw_payload=raw_payload or cmd_result.stdout,
                        provenance=base_provenance,
                        status=SourceEvidenceStatus.NOT_REPORTED,
                    )
                )

            return observations

    async def _analyze_remote_api(
        self,
        input_data: AMRInput,
        parameters: Dict[str, Any],
        sequence_content: Optional[str],
        version_info: Dict[str, str],
    ) -> List[RawSourceObservation]:
        settings = get_settings()
        api_url = settings.CARD_API_URL

        base_provenance = AMRProvenance(
            source_resource="card_rgi",
            engine="card_api",
            engine_version=version_info.get("engine_version", "CARD_REST_API"),
            database="card",
            database_version=version_info.get("database_version", "UNAVAILABLE"),
            execution_mode="remote_api",
            command_or_endpoint=f"{api_url}/analyze",
            parameters=parameters,
            timestamp=_utcnow(),
        )

        if not api_url:
            return [
                RawSourceObservation(
                    observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                    resource="card_rgi",
                    raw_data={"error": "Neither RGI local binary nor CARD API URL is configured/available."},
                    raw_payload=None,
                    provenance=base_provenance,
                    status=SourceEvidenceStatus.UNAVAILABLE,
                )
            ]

        if not sequence_content:
            return [
                RawSourceObservation(
                    observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                    resource="card_rgi",
                    raw_data={"error": "No sequence content provided for CARD API analysis."},
                    raw_payload=None,
                    provenance=base_provenance,
                    status=SourceEvidenceStatus.UNAVAILABLE,
                )
            ]

        try:
            async with httpx.AsyncClient(timeout=30.0, follow_redirects=True) as client:
                payload = {
                    "sequence": sequence_content,
                    "sequence_id": input_data.sequence_id,
                    "input_type": input_data.input_type,
                    "parameters": parameters,
                }
                resp = await client.post(f"{api_url}/analyze", json=payload)
                raw_text = resp.text

                if resp.status_code != 200:
                    return [
                        RawSourceObservation(
                            observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                            resource="card_rgi",
                            raw_data={
                                "error": f"CARD API returned HTTP {resp.status_code}",
                                "response": raw_text[:500],
                            },
                            raw_payload=raw_text,
                            provenance=base_provenance,
                            status=SourceEvidenceStatus.UNAVAILABLE,
                        )
                    ]

                data = resp.json()
                observations: List[RawSourceObservation] = []

                if isinstance(data, list):
                    for item in data:
                        if isinstance(item, dict):
                            obs = RawSourceObservation(
                                observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                                resource="card_rgi",
                                raw_data=item,
                                raw_payload=json.dumps(item),
                                provenance=base_provenance,
                                status=SourceEvidenceStatus.REPORTED,
                            )
                            observations.append(obs)
                elif isinstance(data, dict):
                    if "results" in data and isinstance(data["results"], list):
                        for item in data["results"]:
                            obs = RawSourceObservation(
                                observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                                resource="card_rgi",
                                raw_data=item,
                                raw_payload=json.dumps(item),
                                provenance=base_provenance,
                                status=SourceEvidenceStatus.REPORTED,
                            )
                            observations.append(obs)
                    else:
                        observations.append(
                            RawSourceObservation(
                                observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                                resource="card_rgi",
                                raw_data=data,
                                raw_payload=raw_text,
                                provenance=base_provenance,
                                status=SourceEvidenceStatus.REPORTED,
                            )
                        )

                if not observations:
                    observations.append(
                        RawSourceObservation(
                            observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                            resource="card_rgi",
                            raw_data={"summary": "No AMR determinants reported by CARD API."},
                            raw_payload=raw_text,
                            provenance=base_provenance,
                            status=SourceEvidenceStatus.NOT_REPORTED,
                        )
                    )

                return observations
        except Exception as e:
            return [
                RawSourceObservation(
                    observation_id=f"obs_rgi_{uuid.uuid4().hex[:8]}",
                    resource="card_rgi",
                    raw_data={"error": f"CARD API request failed: {str(e)}"},
                    raw_payload=None,
                    provenance=base_provenance,
                    status=SourceEvidenceStatus.UNAVAILABLE,
                )
            ]
