"""
ProMod3 modeling engine adapter for The Reading Frame V2 (Homology Modeller V2).
Handles execution of ProMod3 via WSL2 with robust chain extraction, alignment correspondence checks,
proper FASTA generation, and safe temporary file cleanup.
"""

import os
import sys
import time
import subprocess
import logging
import shutil
import tempfile
from typing import Tuple, Optional, List
from pathlib import Path

from app.config import get_settings
from app.bio.structure.models import StructureQualityMetrics
from app.bio.structure.homology import BaseModellingEngine, HomologyTemplateCandidate
from app.bio.structure.validation import validate_structure_content, THREE_TO_ONE

logger = logging.getLogger(__name__)


class ProMod3Engine(BaseModellingEngine):
    """
    Homology modeling engine using ProMod3 installed in WSL2.
    """

    def __init__(
        self,
        wsl_distro: Optional[str] = None,
        conda_env_path: Optional[str] = None,
        work_dir: Optional[str] = None,
        cleanup_on_success: bool = True
    ):
        settings = get_settings()
        self.wsl_distro = wsl_distro or getattr(settings, "WSL_DISTRO_NAME", "Ubuntu-24.04")
        self.conda_env_path = conda_env_path or getattr(
            settings, "PROMOD3_CONDA_ENV_PATH", "/opt/rf_tools/env"
        )
        self._use_wsl = (sys.platform == "win32")
        self._work_dir = work_dir or os.path.join(tempfile.gettempdir(), "rf_homology_v2")
        self.cleanup_on_success = cleanup_on_success
        self._resolved_env_cache: Optional[str] = None
        self._availability_cache: Optional[Tuple[float, bool]] = None
        os.makedirs(self._work_dir, exist_ok=True)

    @property
    def name(self) -> str:
        return "promod3_v2"

    def _resolve_wsl_conda_env_path(self) -> str:
        """
        Return the conda environment prefix path with leading '~' expanded if present,
        without invoking a shell. Executes natively on Linux/macOS and via WSL2 on Windows.
        """
        if self._resolved_env_cache is not None:
            return self._resolved_env_cache
        env_path = self.conda_env_path.strip().rstrip("/")
        if env_path == "~" or env_path.startswith("~/"):
            if self._use_wsl:
                res = subprocess.run(
                    ["wsl.exe", "-d", self.wsl_distro, "--", "printenv", "HOME"],
                    capture_output=True,
                    text=True,
                    timeout=10,
                    shell=False,
                )
                wsl_home = res.stdout.strip().rstrip("/") if res.returncode == 0 else ""
                if wsl_home:
                    env_path = wsl_home + env_path[1:]
            else:
                env_path = os.path.expanduser(env_path).rstrip("/")
        self._resolved_env_cache = env_path
        return env_path

    def _get_pm_executable(self) -> str:
        """Return the POSIX path to the ProMod3 `pm` binary."""
        return f"{self._resolve_wsl_conda_env_path()}/bin/pm"

    def build_exec_command(self, tool_argv: List[str]) -> List[str]:
        """Build an argv array for native Linux execution or direct WSL2 execution on Windows (no shell)."""
        argv = [str(a) for a in tool_argv]
        if self._use_wsl:
            return ["wsl.exe", "-d", self.wsl_distro, "--", *argv]
        return argv

    def to_exec_path(self, local_path: str) -> str:
        """Return an execution-environment path (WSL /mnt/<drive> path on Windows, native POSIX path on Linux)."""
        if self._use_wsl:
            return self._win_to_wsl_path(local_path)
        return os.path.abspath(local_path)

    def _build_availability_command(self) -> List[str]:
        """Construct the direct argument list for checking ProMod3 availability (no bash -c)."""
        pm_bin = self._get_pm_executable()
        return self.build_exec_command([pm_bin, "help"])

    def _build_model_command(self, exec_fasta: str, exec_tpl: str, exec_model: str) -> List[str]:
        """Construct the direct argument list for `pm build-model` without shell interpolation."""
        pm_bin = self._get_pm_executable()
        return self.build_exec_command([
            pm_bin,
            "build-model",
            "-f",
            exec_fasta,
            "-p",
            exec_tpl,
            "-o",
            exec_model,
        ])

    def is_available(self) -> bool:
        """Check if WSL and ProMod3 are reachable (cached for 5 minutes)."""
        now = time.monotonic()
        if self._availability_cache is not None:
            expires_at, cached_ok = self._availability_cache
            if now < expires_at:
                return cached_ok
        try:
            cmd = self._build_availability_command()
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=10, shell=False)
            ok = result.returncode == 0 and "build-model" in result.stdout
            self._availability_cache = (now + 300.0, ok)
            return ok
        except Exception as e:
            logger.warning(f"ProMod3Engine availability check failed: {e}")
            self._availability_cache = (now + 30.0, False)
            return False

    def _win_to_wsl_path(self, win_path: str) -> str:
        """Convert a Windows path to a WSL path (e.g., C:\\path -> /mnt/c/path)."""
        p = Path(win_path).absolute()
        drive = p.drive.lower().replace(":", "")
        parts = p.parts[1:]
        wsl_p = f"/mnt/{drive}/" + "/".join(parts)
        return wsl_p.replace("\\", "/")

    def _extract_chain_pdb(self, template_pdb_text: str, target_chain_id: str) -> str:
        """
        Extract only the specified protein chain from a PDB coordinate text.
        Preserves standard headers, polymer ATOM records (and modified amino-acid HETATMs in THREE_TO_ONE)
        for the requested chain, TER, and END, while excluding solvent (HOH) and non-peptide ligands.
        Raises ValueError if the requested chain does not exist in the structure.
        """
        if not target_chain_id:
            target_chain_id = "A"

        target_chain_id = target_chain_id.strip()
        lines = template_pdb_text.splitlines()
        extracted_lines: List[str] = []
        atom_matched = False
        observed_chains: set[str] = set()

        for line in lines:
            rec_type = line[:6].strip()
            if rec_type in ("ATOM", "HETATM"):
                if len(line) >= 54:
                    res_name = line[17:20].strip().upper()
                    # Keep standard ATOM records and modified amino-acid HETATMs (e.g. MSE); skip solvent/ligands
                    if rec_type == "HETATM" and res_name not in THREE_TO_ONE:
                        continue
                    alt_loc = line[16].strip() if len(line) > 16 else ""
                    if alt_loc not in ("", "A", "1"):
                        continue
                    chain_char = line[21].strip()
                    observed_chains.add(chain_char)
                    if chain_char == target_chain_id:
                        extracted_lines.append(line)
                        atom_matched = True
            elif rec_type in ("HEADER", "TITLE", "REMARK", "EXPDTA", "COMPND"):
                extracted_lines.append(line)
            elif rec_type in ("TER", "END"):
                if atom_matched and rec_type == "TER":
                    extracted_lines.append(f"TER   {len(extracted_lines)+1:5d}      {target_chain_id}")
                    atom_matched = False

        if not extracted_lines or not any(l[:6].strip() in ("ATOM", "HETATM") for l in extracted_lines):
            # Only allow blank-chain fallback when the PDB has unlabelled chain column ("")
            if observed_chains == {""}:
                fallback_lines = []
                for line in lines:
                    rec_type = line[:6].strip()
                    if rec_type in ("ATOM", "HETATM") and len(line) >= 54:
                        res_name = line[17:20].strip().upper()
                        if rec_type == "HETATM" and res_name not in THREE_TO_ONE:
                            continue
                        new_line = line[:21] + target_chain_id[0] + line[22:]
                        fallback_lines.append(new_line)
                        atom_matched = True
                    elif rec_type in ("HEADER", "TITLE", "REMARK", "EXPDTA", "COMPND"):
                        fallback_lines.append(line)
                if atom_matched:
                    fallback_lines.append("END")
                    return "\n".join(fallback_lines) + "\n"

            avail = ", ".join(sorted(c for c in observed_chains if c)) or "none"
            raise ValueError(
                f"Requested chain '{target_chain_id}' was not found in template PDB (available chains: {avail})."
            )

        extracted_lines.append("END")
        return "\n".join(extracted_lines) + "\n"

    def build_model(
        self,
        target_sequence: str,
        template_candidate: HomologyTemplateCandidate,
        template_pdb_text: str,
    ) -> Tuple[str, StructureQualityMetrics]:
        """
        Execute ProMod3 build-model pipeline in WSL with robust chain extraction and alignment validation.
        """
        job_id = os.urandom(4).hex()
        run_dir = os.path.join(self._work_dir, job_id)
        os.makedirs(run_dir, exist_ok=True)

        try:
            # 1. Extract selected chain from template PDB
            chain_id = template_candidate.chain_id or "A"
            single_chain_pdb = self._extract_chain_pdb(template_pdb_text, chain_id)

            # 2. Validate extracted chain PDB and get its sequence
            val_res = validate_structure_content(single_chain_pdb, format_hint="pdb")
            if not val_res.is_valid:
                raise ValueError(f"Extracted template chain structure is invalid: {'; '.join(val_res.errors)}")

            chain_seqs = val_res.chain_sequences
            if chain_id not in chain_seqs and len(chain_seqs) == 1:
                # If requested chain ID wasn't found but exactly one chain was extracted under a different ID
                actual_chain = list(chain_seqs.keys())[0]
                chain_id = actual_chain

            extracted_template_seq = chain_seqs.get(chain_id, "")
            if not extracted_template_seq:
                raise ValueError(f"No sequence found for chain '{chain_id}' in extracted template structure.")

            # 3. Validate alignment correspondence
            aln_target = template_candidate.aligned_target_sequence
            aln_template = template_candidate.aligned_template_sequence

            if not aln_target or not aln_template or len(aln_target) != len(aln_template):
                raise ValueError("Invalid or malformed target-template alignment sequences.")

            ungapped_aln_template = aln_template.replace("-", "")
            if ungapped_aln_template != extracted_template_seq:
                raise ValueError(
                    f"Aligned template sequence ({len(ungapped_aln_template)} aa) does not match "
                    f"coordinate-bearing chain '{chain_id}' sequence ({len(extracted_template_seq)} aa)."
                )

            # 4. Prepare files
            fasta_path = os.path.join(run_dir, "aln.fasta")
            tpl_pdb_path = os.path.join(run_dir, "template.pdb")
            model_pdb_path = os.path.join(run_dir, "model.pdb")

            # Official ProMod3 FASTA naming format: structure-chain identifier (e.g., template.A)
            # The structure file is named template.pdb, so the identifier in FASTA is template.<chain_id>
            # ProMod3 expects the target sequence to be named "target" and template to be named "template.<chain_id>"
            struct_chain_id = f"template.{chain_id}"

            with open(fasta_path, "w") as f:
                f.write(f">target\n{aln_target}\n")
                f.write(f">{struct_chain_id}\n{aln_template}\n")

            with open(tpl_pdb_path, "w") as f:
                f.write(single_chain_pdb)

            # 5. Convert paths for execution environment (WSL on Windows, native POSIX on Linux)
            exec_fasta = self.to_exec_path(fasta_path)
            exec_tpl = self.to_exec_path(tpl_pdb_path)
            exec_model = self.to_exec_path(model_pdb_path)

            # 6. Construct ProMod3 command via direct argument list (no shell / no bash -c)
            cmd = self._build_model_command(exec_fasta, exec_tpl, exec_model)

            logger.info(f"Executing ProMod3: {' '.join(cmd)}")
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=300, shell=False)

            if result.returncode != 0:
                logger.error(f"ProMod3 failed with return code {result.returncode}")
                logger.error(f"Stderr: {result.stderr}")
                logger.error(f"Stdout: {result.stdout}")
                raise RuntimeError(f"ProMod3 execution failed: {result.stderr}")

            # 7. Read result
            if not os.path.exists(model_pdb_path):
                raise FileNotFoundError(f"ProMod3 finished but {model_pdb_path} was not created.")

            with open(model_pdb_path, "r") as f:
                model_pdb_text = f.read()

            # Validate generated model PDB syntax
            model_val = validate_structure_content(model_pdb_text, format_hint="pdb")
            if not model_val.is_valid:
                logger.warning(f"Generated model structure validation warnings/errors: {model_val.errors}")

            # 8. Quality metrics (strict adherence: no pseudo-pLDDT)
            quality = StructureQualityMetrics(
                mean_plddt=None,
                sequence_identity=template_candidate.sequence_identity_percent,
                sequence_coverage=template_candidate.sequence_coverage_percent,
                experimental_method=f"HOMOLOGY MODEL (ProMod3 via {template_candidate.template_id})",
                quality_rating="medium" if template_candidate.sequence_identity_percent > 30 else "low",
            )

            return model_pdb_text, quality

        finally:
            # Cleanup temporary run directory if configured
            if self.cleanup_on_success:
                try:
                    shutil.rmtree(run_dir, ignore_errors=True)
                except Exception as e:
                    logger.warning(f"Failed to clean up temporary directory {run_dir}: {e}")
