"""
Base Engine Adapter and Sandbox Environment for AMR Analytical Tools.
Provides secure temporary file staging, asynchronous subprocess execution with timeouts,
and unadulterated RawSourceObservation generation.
"""

from __future__ import annotations

import asyncio
import logging
import os
import subprocess
import time
from abc import ABC, abstractmethod
from dataclasses import dataclass
from typing import Dict, Any, List, Optional

from app.models_amr import (
    AMRInput,
    RawSourceObservation,
    ResourceState,
)

logger = logging.getLogger(__name__)


@dataclass
class CommandResult:
    """Encapsulates the execution result of a sandboxed subprocess command."""
    command: List[str]
    command_str: str
    exit_code: int
    stdout: str
    stderr: str
    duration_seconds: float
    timed_out: bool = False


@dataclass
class ResourcePreflightResult:
    """Lightweight preflight diagnostic result with version & health metadata."""
    resource_id: str
    state: ResourceState
    diagnostic_state: str  # INSTALLED_AND_READY, INSTALLED_DB_UNAVAILABLE, DB_INCOMPATIBLE, DEPENDENCY_MISSING, TIMED_OUT, EXECUTION_FAILED
    reason: str
    engine_version: str = "UNAVAILABLE"
    database_version: str = "UNAVAILABLE"
    release_date: str = "UNAVAILABLE"
    database_fingerprint: str = "UNAVAILABLE"
    checked_at_monotonic: float = 0.0


# Configurable TTL cache keyed by (resource_id, bin_path, db_path) so config changes invalidate it automatically
_PREFLIGHT_CACHE: Dict[tuple, ResourcePreflightResult] = {}
_SUBPROCESS_SEMAPHORES: Dict[int, asyncio.Semaphore] = {}


def _get_subprocess_semaphore() -> asyncio.Semaphore:
    """Return an event-loop-scoped Semaphore enforcing AMR_MAX_CONCURRENT_SUBPROCESSES."""
    from app.config import get_settings
    loop_id = id(asyncio.get_running_loop())
    sem = _SUBPROCESS_SEMAPHORES.get(loop_id)
    if sem is None:
        limit = max(1, int(getattr(get_settings(), "AMR_MAX_CONCURRENT_SUBPROCESSES", 4)))
        sem = asyncio.Semaphore(limit)
        _SUBPROCESS_SEMAPHORES[loop_id] = sem
    return sem


def clear_preflight_cache() -> None:
    """Invalidate all cached resource preflight health checks."""
    _PREFLIGHT_CACHE.clear()


class BaseAMREngineAdapter(ABC):
    """
    Abstract Base Class for AMR Engine Adapters.
    Every adapter implements this interface to integrate into the AMR Orchestrator.
    Adheres strictly to the No-Biological-Hardcoding rule: adapters handle software
    execution, command formatting, API polling, and raw payload capture only.
    """

    _last_preflight: Optional[ResourcePreflightResult] = None

    @staticmethod
    def get_cached_preflight(
        resource_id: str,
        bin_path: Optional[str],
        db_path: Optional[str],
        ttl_seconds: Optional[float] = None,
    ) -> Optional[ResourcePreflightResult]:
        from app.config import get_settings
        ttl = ttl_seconds if ttl_seconds is not None else float(getattr(get_settings(), "AMR_PREFLIGHT_CACHE_TTL_SECONDS", 300))
        if ttl <= 0:
            return None
        key = (resource_id, str(bin_path or ""), str(db_path or ""))
        entry = _PREFLIGHT_CACHE.get(key)
        if entry and (time.monotonic() - entry.checked_at_monotonic) <= ttl:
            return entry
        return None

    @staticmethod
    def set_cached_preflight(
        resource_id: str,
        bin_path: Optional[str],
        db_path: Optional[str],
        result: ResourcePreflightResult,
    ) -> ResourcePreflightResult:
        result.checked_at_monotonic = time.monotonic()
        key = (resource_id, str(bin_path or ""), str(db_path or ""))
        _PREFLIGHT_CACHE[key] = result
        return result

    def get_last_preflight_reason(self) -> str:
        if self._last_preflight and self._last_preflight.reason:
            return self._last_preflight.reason
        return "Resource availability check did not succeed."

    def get_last_preflight_state(self) -> str:
        if self._last_preflight and self._last_preflight.diagnostic_state:
            return self._last_preflight.diagnostic_state
        return "UNAVAILABLE"

    @property
    @abstractmethod
    def resource_id(self) -> str:
        """Unique resource identifier matching capability registry (e.g. 'amrfinderplus', 'card_rgi')."""
        pass

    @abstractmethod
    async def check_availability(self) -> ResourceState:
        """
        Dynamically verifies whether the resource is available (local binary in PATH or API reachable).
        Returns ResourceState.AVAILABLE, ResourceState.UNAVAILABLE, etc.
        """
        pass

    @abstractmethod
    async def get_version_info(self) -> Dict[str, str]:
        """
        Retrieves version metadata from the engine/database.
        Returns dict containing 'engine_version', 'database_version', 'release_date', etc.
        """
        pass

    @abstractmethod
    async def analyze(
        self,
        input_data: AMRInput,
        parameters: Dict[str, Any],
        sequence_content: Optional[str] = None,
    ) -> List[RawSourceObservation]:
        """
        Executes the analysis locally via sandboxed CLI or remotely via REST API.
        Returns a list of unadulterated RawSourceObservation objects preserving raw outputs.
        """
        pass

    @staticmethod
    def stage_fasta_file(
        sandbox_dir: str,
        sequence_id: str,
        sequence_content: str,
        filename: str = "input.fasta",
    ) -> str:
        """
        Safely writes input sequence content to a staged FASTA file inside the sandbox.
        Ensures valid FASTA header and formatting.
        """
        file_path = os.path.join(sandbox_dir, filename)
        cleaned_content = sequence_content.strip()
        if not cleaned_content.startswith(">"):
            header = f">{sequence_id}\n"
            content = f"{header}{cleaned_content}\n"
        else:
            content = f"{cleaned_content}\n"

        with open(file_path, "w", encoding="utf-8") as f:
            f.write(content)
        return file_path

    @staticmethod
    def to_wsl_path(win_path: str) -> str:
        """
        Converts a Windows path to a WSL path for execution bridge.
        """
        import sys
        if sys.platform != "win32":
            return win_path

        p = os.path.abspath(win_path).replace("\\", "/")
        if len(p) >= 2 and p[1] == ":":
            drive = p[0].lower()
            return f"/mnt/{drive}{p[2:]}"
        return p

    @staticmethod
    def _get_wsl_distro() -> str:
        """Return the WSL distribution name from settings."""
        from app.config import get_settings
        return get_settings().WSL_DISTRO_NAME

    @staticmethod
    def _derive_conda_bin_dir(bin_path: str) -> str | None:
        """
        Derive the conda environment's bin directory from a configured binary path.
        e.g. '/opt/conda/envs/myenv/bin/rgi' -> '/opt/conda/envs/myenv/bin'
        Returns None if the path doesn't look like a conda env binary.
        """
        if "/envs/" in bin_path and "/bin/" in bin_path:
            return bin_path.rsplit("/bin/", 1)[0] + "/bin"
        # If it's a direct bin path like /usr/bin/blastn, return its directory
        parent = bin_path.rsplit("/", 1)[0] if "/" in bin_path else None
        return parent

    @staticmethod
    def build_linux_conda_env(
        bin_path: str,
        extra: Optional[Dict[str, str]] = None,
    ) -> Dict[str, str]:
        """Build an environment dict prepending the tool's conda/bin directory to PATH on native Linux."""
        env: Dict[str, str] = dict(extra or {})
        conda_bin = BaseAMREngineAdapter._derive_conda_bin_dir(bin_path)
        if conda_bin:
            existing_path = os.environ.get("PATH", "/usr/local/bin:/usr/bin:/bin")
            if conda_bin not in existing_path.split(os.pathsep):
                env["PATH"] = f"{conda_bin}{os.pathsep}{existing_path}"
        return env

    @staticmethod
    def _run_subprocess_sync(
        exec_args: List[str],
        cwd: str,
        exec_env: Dict[str, str],
        timeout_seconds: float,
    ) -> CommandResult:
        """
        Synchronous subprocess execution using subprocess.run.
        Used as a fallback when the asyncio event loop does not support subprocess
        creation (e.g. SelectorEventLoop on Windows inside uvicorn --reload).
        """
        command_str = " ".join(exec_args)
        start_time = time.monotonic()
        try:
            result = subprocess.run(
                exec_args,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                cwd=cwd,
                env=exec_env,
                timeout=timeout_seconds,
            )
            duration = time.monotonic() - start_time
            return CommandResult(
                command=exec_args,
                command_str=command_str,
                exit_code=result.returncode,
                stdout=result.stdout.decode("utf-8", errors="replace"),
                stderr=result.stderr.decode("utf-8", errors="replace"),
                duration_seconds=duration,
                timed_out=False,
            )
        except subprocess.TimeoutExpired:
            duration = time.monotonic() - start_time
            return CommandResult(
                command=exec_args,
                command_str=command_str,
                exit_code=-1,
                stdout="",
                stderr=f"Command timed out after {timeout_seconds} seconds.",
                duration_seconds=duration,
                timed_out=True,
            )
        except Exception as e:
            duration = time.monotonic() - start_time
            return CommandResult(
                command=exec_args,
                command_str=command_str,
                exit_code=-1,
                stdout="",
                stderr=f"Failed to execute command: {str(e)}",
                duration_seconds=duration,
                timed_out=False,
            )

    @staticmethod
    def build_wsl_exec_args(
        wsl_argv: List[str],
        wsl_env: Optional[Dict[str, str]] = None,
    ) -> List[str]:
        """
        Build a safe argv array for WSL execution WITHOUT invoking bash -c or any shell.
        Uses `wsl.exe -d <distro> -- env KEY=VAL ... <binary> <arg1> <arg2> ...`.
        """
        distro = BaseAMREngineAdapter._get_wsl_distro()
        prefix: List[str] = ["wsl.exe", "-d", distro, "--"]
        if wsl_env:
            prefix.append("env")
            for k, v in wsl_env.items():
                prefix.append(f"{k}={v}")
        return prefix + [str(a) for a in wsl_argv]

    @staticmethod
    async def execute_sandboxed_command(
        args: List[str],
        cwd: str,
        timeout_seconds: float = 60.0,
        env: Optional[Dict[str, str]] = None,
        wsl_argv: Optional[List[str]] = None,
        wsl_env: Optional[Dict[str, str]] = None,
    ) -> CommandResult:
        """
        Asynchronously executes a command within the specified sandbox directory,
        enforcing timeout limits and capturing all stdout/stderr output.
        When `wsl_argv` is provided on Windows, invokes WSL directly via argv array
        without any shell (`bash -c` is never used).
        """
        import sys
        start_time = time.monotonic()

        if wsl_argv and sys.platform == "win32":
            exec_args = BaseAMREngineAdapter.build_wsl_exec_args(wsl_argv, wsl_env=wsl_env)
            command_str = " ".join(str(a) for a in wsl_argv)
        else:
            exec_args = [str(a) for a in args]
            command_str = " ".join(exec_args)

        exec_env = os.environ.copy()
        if env:
            exec_env.update(env)

        sem = _get_subprocess_semaphore()
        async with sem:
            # On Windows, detect if the current event loop supports subprocess creation.
            # SelectorEventLoop (used by uvicorn --reload) raises NotImplementedError.
            if sys.platform == "win32":
                loop = asyncio.get_running_loop()
                loop_name = type(loop).__name__
                if "Selector" in loop_name:
                    logger.debug(
                        "Event loop is %s (no subprocess support); falling back to "
                        "thread-pool subprocess execution for: %s",
                        loop_name, command_str,
                    )
                    return await loop.run_in_executor(
                        None,
                        BaseAMREngineAdapter._run_subprocess_sync,
                        exec_args, cwd, exec_env, timeout_seconds,
                    )

            try:
                process = await asyncio.create_subprocess_exec(
                    *exec_args,
                    stdout=asyncio.subprocess.PIPE,
                    stderr=asyncio.subprocess.PIPE,
                    cwd=cwd,
                    env=exec_env,
                )

                try:
                    stdout_bytes, stderr_bytes = await asyncio.wait_for(
                        process.communicate(),
                        timeout=timeout_seconds,
                    )
                    duration = time.monotonic() - start_time
                    stdout_str = stdout_bytes.decode("utf-8", errors="replace")
                    stderr_str = stderr_bytes.decode("utf-8", errors="replace")

                    return CommandResult(
                        command=exec_args,
                        command_str=command_str,
                        exit_code=process.returncode if process.returncode is not None else -1,
                        stdout=stdout_str,
                        stderr=stderr_str,
                        duration_seconds=duration,
                        timed_out=False,
                    )
                except asyncio.TimeoutError:
                    try:
                        process.kill()
                        await process.wait()
                    except ProcessLookupError:
                        pass
                    duration = time.monotonic() - start_time
                    return CommandResult(
                        command=exec_args,
                        command_str=command_str,
                        exit_code=-1,
                        stdout="",
                        stderr=f"Command timed out after {timeout_seconds} seconds.",
                        duration_seconds=duration,
                        timed_out=True,
                    )
            except NotImplementedError:
                # Fallback: event loop doesn't support subprocess (e.g. SelectorEventLoop on Windows)
                logger.warning(
                    "asyncio.create_subprocess_exec raised NotImplementedError; "
                    "falling back to thread-pool subprocess for: %s", command_str,
                )
                loop = asyncio.get_running_loop()
                return await loop.run_in_executor(
                    None,
                    BaseAMREngineAdapter._run_subprocess_sync,
                    exec_args, cwd, exec_env, timeout_seconds,
                )
            except Exception as e:
                duration = time.monotonic() - start_time
                return CommandResult(
                    command=exec_args,
                    command_str=command_str,
                    exit_code=-1,
                    stdout="",
                    stderr=f"Failed to execute command: {str(e)}",
                    duration_seconds=duration,
                    timed_out=False,
                )
