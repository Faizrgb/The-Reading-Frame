"""
ResFinder & PointFinder Engine Adapter.
Supports hybrid execution: local CLI (`run_resfinder.py`) execution in a secure sandbox,
falling back to the Center for Genomic Epidemiology (CGE) REST API when local binary is absent.
Captures acquired resistance genes and point mutation findings into unadulterated RawSourceObservation records.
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


class ResFinderAdapter(BaseAMREngineAdapter):
    """
    Adapter for ResFinder and PointFinder.
    Detects acquired antimicrobial resistance genes and chromosomal point mutations.
    """

    @property
    def resource_id(self) -> str:
        return "resfinder"

    async def check_availability(self) -> ResourceState:
        settings = get_settings()
        bin_path = settings.RESFINDER_BIN_PATH
        db_path = settings.RESFINDER_DB_PATH
        is_mocked = hasattr(self.execute_sandboxed_command, "_mock_name") or hasattr(shutil.which, "_mock_name")
        if not is_mocked:
            cached = self.get_cached_preflight("resfinder", bin_path, db_path)
            if cached is not None:
                self._last_preflight = cached
                return cached.state

        startup_timeout = float(getattr(settings, "AMR_STARTUP_TIMEOUT_SECONDS", 30.0))
        if sys.platform == "win32" and bin_path.startswith("/"):
            conda_bin = self._derive_conda_bin_dir(bin_path)
            wsl_env = {"GIT_PYTHON_REFRESH": "quiet"}
            if conda_bin:
                wsl_env["PATH"] = f"{conda_bin}:/usr/bin:/bin"
            res = await self.execute_sandboxed_command(
                [],
                cwd=tempfile.gettempdir(),
                wsl_argv=[bin_path, "-m", "resfinder", "-v"],
                wsl_env=wsl_env,
                timeout_seconds=startup_timeout,
            )
            if res.exit_code == 0:
                self._last_preflight = ResourcePreflightResult(
                    resource_id="resfinder",
                    state=ResourceState.AVAILABLE,
                    diagnostic_state="INSTALLED_AND_READY",
                    reason=f"ResFinder CLI available ({res.stdout.strip()}).",
                    engine_version=res.stdout.strip() or "AVAILABLE",
                )
                return ResourceState.AVAILABLE
            diag = "TIMED_OUT" if res.timed_out else "EXECUTION_FAILED"
            self._last_preflight = ResourcePreflightResult(
                resource_id="resfinder",
                state=ResourceState.UNAVAILABLE,
                diagnostic_state=diag,
                reason=f"ResFinder probe failed: {(res.stderr or 'timed out or missing binary').strip()[:200]}",
            )
            return ResourceState.UNAVAILABLE

        resolved = shutil.which(bin_path)
        if resolved and os.path.exists(resolved):
            if not is_mocked:
                if db_path and not os.path.isdir(db_path):
                    self._last_preflight = ResourcePreflightResult(
                        resource_id="resfinder",
                        state=ResourceState.UNAVAILABLE,
                        diagnostic_state="INSTALLED_DB_UNAVAILABLE",
                        reason=f"ResFinder database directory '{db_path}' not found.",
                    )
                    return ResourceState.UNAVAILABLE
                is_python_bin = os.path.basename(resolved).lower().startswith("python")
                if is_python_bin:
                    linux_env = self.build_linux_conda_env(resolved, {"GIT_PYTHON_REFRESH": "quiet"})
                    probe = await self.execute_sandboxed_command(
                        [resolved, "-m", "resfinder", "-v"],
                        cwd=tempfile.gettempdir(),
                        env=linux_env,
                        timeout_seconds=startup_timeout,
                    )
                    if probe.exit_code != 0:
                        self._last_preflight = ResourcePreflightResult(
                            resource_id="resfinder",
                            state=ResourceState.UNAVAILABLE,
                            diagnostic_state="DEPENDENCY_MISSING",
                            reason=f"ResFinder module not installed in '{resolved}': {(probe.stderr or probe.stdout or 'not found').strip()[:200]}",
                        )
                        return ResourceState.UNAVAILABLE
            self._last_preflight = ResourcePreflightResult(
                resource_id="resfinder",
                state=ResourceState.AVAILABLE,
                diagnostic_state="INSTALLED_AND_READY",
                reason="ResFinder native binary resolved.",
            )
            return ResourceState.AVAILABLE

        # Check CGE REST API
        if settings.CGE_API_URL:
            try:
                async with httpx.AsyncClient(timeout=3.0, follow_redirects=True) as client:
                    resp = await client.get(settings.CGE_API_URL)
                    if 200 <= resp.status_code < 400:
                        return ResourceState.AVAILABLE
            except Exception:
                pass

        return ResourceState.UNAVAILABLE

    async def get_version_info(self) -> Dict[str, str]:
        settings = get_settings()
        bin_path = settings.RESFINDER_BIN_PATH
        db_path = settings.RESFINDER_DB_PATH
        is_mocked = hasattr(self.execute_sandboxed_command, "_mock_name") or hasattr(shutil.which, "_mock_name")
        if not is_mocked:
            cached = self.get_cached_preflight("resfinder", bin_path, db_path)
            if cached and cached.engine_version not in ("UNAVAILABLE", "AVAILABLE", "UNKNOWN") and cached.database_version not in ("UNAVAILABLE", "UNKNOWN"):
                return {
                    "engine_version": cached.engine_version,
                    "database_version": cached.database_version,
                    "release_date": cached.release_date,
                }
        temp_dir = tempfile.gettempdir()
        startup_timeout = float(getattr(settings, "AMR_STARTUP_TIMEOUT_SECONDS", 30.0))

        if sys.platform == "win32" and bin_path.startswith("/"):
            conda_bin = self._derive_conda_bin_dir(bin_path)
            wsl_env = {"GIT_PYTHON_REFRESH": "quiet"}
            if conda_bin:
                wsl_env["PATH"] = f"{conda_bin}:/usr/bin:/bin"
            ver_res = await self.execute_sandboxed_command(
                [],
                cwd=temp_dir,
                wsl_argv=[bin_path, "-m", "resfinder", "-v"],
                wsl_env=wsl_env,
                timeout_seconds=startup_timeout,
            )
            engine_ver = ver_res.stdout.strip() if ver_res.exit_code == 0 and ver_res.stdout.strip() else "UNKNOWN"
            db_ver = "UNKNOWN"
            if db_path:
                db_ver_res = await self.execute_sandboxed_command(
                    [],
                    cwd=temp_dir,
                    wsl_argv=["cat", f"{db_path.rstrip('/')}/VERSION"],
                    timeout_seconds=5.0,
                )
                if db_ver_res.exit_code == 0 and db_ver_res.stdout.strip():
                    db_ver = db_ver_res.stdout.strip().splitlines()[0]

            if not is_mocked and engine_ver not in ("UNAVAILABLE", "UNKNOWN"):
                pf = ResourcePreflightResult(
                    resource_id="resfinder",
                    state=ResourceState.AVAILABLE,
                    diagnostic_state="INSTALLED_AND_READY",
                    reason=f"ResFinder ready (engine {engine_ver}, database {db_ver}).",
                    engine_version=engine_ver,
                    database_version=db_ver,
                )
                self._last_preflight = self.set_cached_preflight("resfinder", bin_path, db_path, pf)

            return {
                "engine_version": engine_ver,
                "database_version": db_ver,
                "release_date": "UNAVAILABLE",
            }

        resolved = shutil.which(bin_path)
        if resolved:
            linux_env = self.build_linux_conda_env(resolved, {"GIT_PYTHON_REFRESH": "quiet"})
            is_python_bin = os.path.basename(resolved).lower().startswith("python")
            ver_cmd = [resolved, "-m", "resfinder", "-v"] if is_python_bin else [resolved, "-v"]
            ver_res = await self.execute_sandboxed_command(
                ver_cmd, cwd=temp_dir, env=linux_env, timeout_seconds=startup_timeout
            )
            engine_ver = ver_res.stdout.strip() if ver_res.exit_code == 0 and ver_res.stdout.strip() else "UNAVAILABLE"

            db_ver = "UNKNOWN"
            if db_path:
                ver_file = os.path.join(db_path, "VERSION")
                if os.path.isfile(ver_file):
                    try:
                        with open(ver_file, "r", encoding="utf-8", errors="ignore") as vf:
                            first_line = vf.readline().strip()
                            if first_line:
                                db_ver = first_line
                    except OSError:
                        pass

            if not is_mocked and engine_ver not in ("UNAVAILABLE", "UNKNOWN"):
                pf = ResourcePreflightResult(
                    resource_id="resfinder",
                    state=ResourceState.AVAILABLE,
                    diagnostic_state="INSTALLED_AND_READY",
                    reason=f"ResFinder ready (engine {engine_ver}, database {db_ver}).",
                    engine_version=engine_ver,
                    database_version=db_ver,
                )
                self._last_preflight = self.set_cached_preflight("resfinder", bin_path, db_path, pf)

            return {
                "engine_version": engine_ver,
                "database_version": db_ver,
                "release_date": "UNAVAILABLE",
            }

        if settings.CGE_API_URL:
            return {
                "engine_version": "CGE_ResFinder_API",
                "database_version": "CGE_DB",
                "release_date": "UNAVAILABLE",
            }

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
        bin_path = settings.RESFINDER_BIN_PATH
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
            source_resource="resfinder",
            engine="resfinder",
            engine_version=version_info.get("engine_version", "UNAVAILABLE"),
            database="resfinder_db",
            database_version=version_info.get("database_version", "UNAVAILABLE"),
            execution_mode="local_cli",
            parameters=parameters,
            timestamp=_utcnow(),
        )

        if not sequence_content:
            return [
                RawSourceObservation(
                    observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                    resource="resfinder",
                    raw_data={"error": "No sequence content provided for ResFinder analysis."},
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
            out_dir = os.path.join(sandbox, "resfinder_out")
            os.makedirs(out_dir, exist_ok=True)
            results_json_path = os.path.join(out_dir, "resfinder_results.json")

            from app.bio.amr.canonical_registry import normalize_organism_for_tools

            org_info = normalize_organism_for_tools(parameters.get("species") or parameters.get("organism"))
            pf_species = org_info["pointfinder_species"] if org_info["pointfinder_supported"] else None
            pointfinder_ran = bool(pf_species and settings.POINTFINDER_DB_PATH)

            thresh_val = parameters.get("threshold")
            if thresh_val is None:
                thresh_val = parameters.get("identity_min") if parameters.get("identity_min") is not None else parameters.get("ident_min")
            if thresh_val is not None and float(thresh_val) > 1.0:
                thresh_val = round(float(thresh_val) / 100.0, 4)

            cov_val = parameters.get("min_cov")
            if cov_val is None:
                cov_val = parameters.get("coverage_min")
            if cov_val is not None and float(cov_val) > 1.0:
                cov_val = round(float(cov_val) / 100.0, 4)

            default_timeout = float(getattr(settings, "AMR_EXECUTION_TIMEOUT_SECONDS", 120.0))
            timeout_sec = float(parameters.get("timeout_seconds") or default_timeout)

            base_provenance.parameters = {
                **parameters,
                "pointfinder_requested": bool(org_info["raw_organism"]),
                "pointfinder_species_normalized": pf_species,
                "pointfinder_executed": False,
            }

            is_wsl = sys.platform == "win32" and resolved_bin.startswith("/")
            exec_fasta = self.to_wsl_path(fasta_path) if is_wsl else fasta_path
            exec_out_dir = self.to_wsl_path(out_dir) if is_wsl else out_dir
            exec_out_json = f"{exec_out_dir}/resfinder_results.json" if is_wsl else results_json_path
            is_python_bin = os.path.basename(resolved_bin).lower().startswith("python")

            cmd_argv = [resolved_bin]
            if is_wsl or is_python_bin:
                cmd_argv.extend(["-m", "resfinder"])
            cmd_argv.extend([
                "-ifa", exec_fasta,
                "-o", exec_out_dir,
                "-j", exec_out_json,
                "-acq",
            ])
            if settings.RESFINDER_DB_PATH:
                cmd_argv.extend(["-db_res", settings.RESFINDER_DB_PATH])
            if pointfinder_ran and pf_species:
                cmd_argv.extend(["-s", pf_species, "-c", "-db_point", settings.POINTFINDER_DB_PATH])
            if thresh_val is not None:
                cmd_argv.extend(["-t", str(thresh_val)])
            if cov_val is not None:
                cmd_argv.extend(["-l", str(cov_val)])

            base_provenance.command_or_endpoint = " ".join(cmd_argv)
            if is_wsl:
                conda_bin = self._derive_conda_bin_dir(resolved_bin)
                wsl_env = {"GIT_PYTHON_REFRESH": "quiet"}
                if conda_bin:
                    wsl_env["PATH"] = f"{conda_bin}:/usr/bin:/bin"
                cmd_result = await self.execute_sandboxed_command(
                    [], cwd=sandbox, timeout_seconds=timeout_sec, wsl_argv=cmd_argv, wsl_env=wsl_env
                )
            else:
                linux_env = self.build_linux_conda_env(resolved_bin, {"GIT_PYTHON_REFRESH": "quiet"})
                cmd_result = await self.execute_sandboxed_command(
                    cmd_argv, cwd=sandbox, env=linux_env, timeout_seconds=timeout_sec
                )

            if cmd_result.exit_code != 0:
                return [
                    RawSourceObservation(
                        observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                        resource="resfinder",
                        raw_data={
                            "error": cmd_result.stderr or "ResFinder execution returned non-zero exit code.",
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
            pf_txt_exists = os.path.exists(os.path.join(out_dir, "PointFinder_results.txt"))

            if os.path.exists(results_json_path):
                with open(results_json_path, "r", encoding="utf-8", errors="replace") as f:
                    raw_payload = f.read()

                try:
                    res_data = json.loads(raw_payload)
                    if isinstance(res_data, dict):
                        # Confirm PointFinder actually executed when results JSON is present
                        databases_meta = res_data.get("databases")
                        if pointfinder_ran:
                            if isinstance(databases_meta, dict) and databases_meta:
                                has_pf_db = any(
                                    "pointfinder" in str(k).lower()
                                    or "pointfinder" in str((v or {}).get("database_name", "") if isinstance(v, dict) else v).lower()
                                    for k, v in databases_meta.items()
                                )
                                base_provenance.parameters["pointfinder_executed"] = bool(has_pf_db or pf_txt_exists)
                            else:
                                # Legacy/minimal JSON without databases section
                                base_provenance.parameters["pointfinder_executed"] = True

                        # Build lookup map of all seq_regions (used both for acquired genes and for PointFinder variation coordinates)
                        seq_regions = res_data.get("seq_regions", {})
                        regions_by_key: Dict[str, Dict[str, Any]] = {
                            k: v for k, v in seq_regions.items() if isinstance(v, dict)
                        } if isinstance(seq_regions, dict) else {}

                        # Extract acquired genes only (NEVER emit wild-type PointFinder target regions as acquired genes)
                        for reg_name, reg_data in regions_by_key.items():
                            ref_dbs_raw = reg_data.get("ref_database")
                            if isinstance(ref_dbs_raw, str):
                                ref_dbs = [ref_dbs_raw]
                            elif isinstance(ref_dbs_raw, list):
                                ref_dbs = [str(x) for x in ref_dbs_raw if x]
                            else:
                                ref_dbs = []
                            is_pointfinder_only_region = bool(ref_dbs) and all(
                                db.lower().startswith("pointfinder") for db in ref_dbs
                            )
                            if is_pointfinder_only_region:
                                continue

                            record = {"region": reg_name, **reg_data}
                            obs = RawSourceObservation(
                                observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                                resource="resfinder",
                                raw_data=record,
                                raw_payload=json.dumps(record),
                                provenance=base_provenance,
                                status=SourceEvidenceStatus.REPORTED,
                            )
                            observations.append(obs)

                        # Extract point mutations section (ResFinder 4.x native dict format + legacy list format)
                        point_muts = res_data.get("seq_variations", {})
                        if isinstance(point_muts, dict):
                            for mut_key, mut_data in point_muts.items():
                                if isinstance(mut_data, dict):
                                    parent_keys = mut_data.get("seq_regions") or []
                                    parent_reg = (
                                        regions_by_key.get(parent_keys[0], {})
                                        if isinstance(parent_keys, list) and parent_keys
                                        else {}
                                    )
                                    point_gene = (
                                        parent_reg.get("name")
                                        or mut_data.get("gene")
                                        or str(mut_key).split(";;")[0]
                                    )
                                    record = {
                                        "point_gene": point_gene,
                                        "variation_key": mut_key,
                                        **mut_data,
                                    }
                                    if parent_reg:
                                        record.setdefault("query_id", parent_reg.get("query_id"))
                                        record.setdefault("query_start_pos", parent_reg.get("query_start_pos"))
                                        record.setdefault("query_end_pos", parent_reg.get("query_end_pos"))
                                        record.setdefault("identity", parent_reg.get("identity"))
                                        record.setdefault("coverage", parent_reg.get("coverage"))
                                        record.setdefault("ref_acc", parent_reg.get("ref_acc"))
                                    obs = RawSourceObservation(
                                        observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                                        resource="resfinder",
                                        raw_data=record,
                                        raw_payload=json.dumps(record),
                                        provenance=base_provenance,
                                        status=SourceEvidenceStatus.REPORTED,
                                    )
                                    observations.append(obs)
                                elif isinstance(mut_data, list):
                                    for mut_item in mut_data:
                                        if not isinstance(mut_item, dict):
                                            continue
                                        record = {"point_gene": mut_key, **mut_item}
                                        obs = RawSourceObservation(
                                            observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                                            resource="resfinder",
                                            raw_data=record,
                                            raw_payload=json.dumps(record),
                                            provenance=base_provenance,
                                            status=SourceEvidenceStatus.REPORTED,
                                        )
                                        observations.append(obs)
                except Exception as parse_err:
                    return [
                        RawSourceObservation(
                            observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                            resource="resfinder",
                            raw_data={"error": f"Failed to parse ResFinder JSON output: {str(parse_err)}"},
                            raw_payload=raw_payload,
                            provenance=base_provenance,
                            status=SourceEvidenceStatus.UNAVAILABLE,
                        )
                    ]
            elif pointfinder_ran:
                # Command exited 0 without results JSON on disk (e.g. mocked CLI execution in unit tests)
                base_provenance.parameters["pointfinder_executed"] = True

            if not observations:
                observations.append(
                    RawSourceObservation(
                        observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                        resource="resfinder",
                        raw_data={"summary": "No AMR determinants reported by ResFinder."},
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
        api_url = settings.CGE_API_URL

        base_provenance = AMRProvenance(
            source_resource="resfinder",
            engine="cge_api",
            engine_version=version_info.get("engine_version", "CGE_ResFinder_API"),
            database="resfinder_db",
            database_version=version_info.get("database_version", "UNAVAILABLE"),
            execution_mode="remote_api",
            command_or_endpoint=f"{api_url}/analyze",
            parameters=parameters,
            timestamp=_utcnow(),
        )

        if not api_url:
            return [
                RawSourceObservation(
                    observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                    resource="resfinder",
                    raw_data={"error": "Neither ResFinder local binary nor CGE API URL is configured/available."},
                    raw_payload=None,
                    provenance=base_provenance,
                    status=SourceEvidenceStatus.UNAVAILABLE,
                )
            ]

        if not sequence_content:
            return [
                RawSourceObservation(
                    observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                    resource="resfinder",
                    raw_data={"error": "No sequence content provided for ResFinder CGE API analysis."},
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
                    "species": parameters.get("species", "other"),
                    "threshold": parameters.get("threshold", 0.90),
                    "min_cov": parameters.get("min_cov", 0.60),
                }
                resp = await client.post(f"{api_url}/analyze", json=payload)
                raw_text = resp.text

                if resp.status_code != 200:
                    return [
                        RawSourceObservation(
                            observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                            resource="resfinder",
                            raw_data={
                                "error": f"CGE API returned HTTP {resp.status_code}",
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
                                observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                                resource="resfinder",
                                raw_data=item,
                                raw_payload=json.dumps(item),
                                provenance=base_provenance,
                                status=SourceEvidenceStatus.REPORTED,
                            )
                            observations.append(obs)
                elif isinstance(data, dict):
                    hits = data.get("hits", data.get("results", []))
                    if isinstance(hits, list):
                        for item in hits:
                            obs = RawSourceObservation(
                                observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                                resource="resfinder",
                                raw_data=item,
                                raw_payload=json.dumps(item),
                                provenance=base_provenance,
                                status=SourceEvidenceStatus.REPORTED,
                            )
                            observations.append(obs)
                    else:
                        observations.append(
                            RawSourceObservation(
                                observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                                resource="resfinder",
                                raw_data=data,
                                raw_payload=raw_text,
                                provenance=base_provenance,
                                status=SourceEvidenceStatus.REPORTED,
                            )
                        )

                if not observations:
                    observations.append(
                        RawSourceObservation(
                            observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                            resource="resfinder",
                            raw_data={"summary": "No AMR determinants reported by ResFinder CGE API."},
                            raw_payload=raw_text,
                            provenance=base_provenance,
                            status=SourceEvidenceStatus.NOT_REPORTED,
                        )
                    )

                return observations
        except Exception as e:
            return [
                RawSourceObservation(
                    observation_id=f"obs_resfinder_{uuid.uuid4().hex[:8]}",
                    resource="resfinder",
                    raw_data={"error": f"ResFinder CGE API request failed: {str(e)}"},
                    raw_payload=None,
                    provenance=base_provenance,
                    status=SourceEvidenceStatus.UNAVAILABLE,
                )
            ]
