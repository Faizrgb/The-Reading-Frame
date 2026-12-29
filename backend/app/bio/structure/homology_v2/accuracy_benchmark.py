"""
Phase 2 — Independent Model-Quality Assessment & Actual Structural-Accuracy Benchmarking
for Homology Modeller V2 (The Reading Frame V2).

Implements:
1. Official SWISS-MODEL QMEAN Web Service API integration (`https://swissmodel.expasy.org/qmean/submit/`)
   with mandatory explicit user consent (`qmean_user_consent=True`) for QMEANDisCo (global + per-residue),
   QMEAN4, and QMEAN6.
2. Stereochemical, Ramachandran (phi/psi/omega), C-beta deviation, and MolProbity assessment via
   OpenStructure 2.12.0 (`CheckStereoChemistry`, `FilterClashes`), local `phenix.molprobity` (where installed),
   and Biopython dihedral analysis.
3. Actual 3D structural-accuracy benchmarking against experimental reference structures (PDB or mmCIF)
   using OpenStructure 2.12.0 (`ost compare-structures`):
   - TM-score (via OpenStructure's integrated US-align engine, `--tm-score`)
   - Global and per-residue all-atom lDDT (`--lddt`, `--local-lddt`)
   - Global and per-residue C-alpha backbone lDDT (`--bb-lddt`, `--bb-local-lddt`)
   - GDT-TS and GDT-HA (`--rigid-scores`)
   - C-alpha RMSD after rigid Kabsch superposition (`--rigid-scores`)
   - Sequence-aligned residue-to-residue mapping (never assuming residue numbers match),
     handling expression tags, missing residues, insertion codes, and ligand-bound context.
"""

from __future__ import annotations

import os
import io
import json
import math
import time
import shutil
import asyncio
import logging
import tempfile
import subprocess
from typing import Optional, List, Dict, Tuple, Any

import httpx
from Bio.PDB import PDBParser
from Bio.PDB.vectors import calc_dihedral

from app.http_client import get_shared_http_client, rcsb_pdb_cache
from app.bio.structure.adapters import RCSBAdapter
from app.bio.structure.validation import validate_structure_content, THREE_TO_ONE
from app.bio.structure.homology_v2.promod3_engine import ProMod3Engine
from app.bio.structure.homology_v2.template_selection import (
    TemplatePreparationError,
    TemplateNotFoundError,
    validate_pdb_id,
    validate_chain_id,
    prepare_template_structure,
)
from app.bio.structure.homology_v2.schemas import (
    ResidueQualityAndAccuracyPoint,
    QMEANAssessmentReport,
    MolProbityAndStereochemistryReport,
    IndependentModelQualityReport,
    StructuralAccuracyBenchmarkReport,
    HomologyV2BenchmarkRequest,
)

logger = logging.getLogger(__name__)

_SOLVENT_RESNAMES = {"HOH", "WAT", "DOD", "H2O", "SOL"}
_QMEAN_SUBMIT_URL = "https://swissmodel.expasy.org/qmean/submit/"


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  1. Ligand Extraction & Reference Context Diagnostics                        ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def extract_ligands_from_structure_text(
    raw_text: str,
    target_chain_id: Optional[str] = None,
) -> Tuple[List[str], Dict[str, str]]:
    """
    Scan raw PDB or mmCIF coordinate text for bound non-water, non-peptide HETATM ligands.
    Returns (sorted_unique_ligand_codes, dict_of_ligand_code_to_chemical_name).
    """
    if not raw_text or not raw_text.strip():
        return [], {}

    ligands: set[str] = set()
    hetnam_map: Dict[str, str] = {}
    req_chain = target_chain_id.strip() if target_chain_id else None

    for line in raw_text.splitlines():
        rec = line[:6].strip()
        if rec == "HETNAM" and len(line) >= 16:
            het_id = line[11:14].strip().upper()
            desc = line[15:].strip()
            if het_id:
                hetnam_map[het_id] = (hetnam_map.get(het_id, "") + " " + desc).strip()
        elif rec == "HETATM" and len(line) >= 54:
            res_name = line[17:20].strip().upper()
            chain_char = line[21].strip()
            if not res_name or res_name in _SOLVENT_RESNAMES or res_name in THREE_TO_ONE:
                continue
            if req_chain is None or not chain_char or chain_char == req_chain:
                ligands.add(res_name)
        elif line.startswith("HETATM ") and "_atom_site" not in raw_text[:500]:
            pass
        elif line.strip().startswith("HETATM"):
            # mmCIF _atom_site row fallback
            tokens = line.split()
            if len(tokens) >= 6:
                for tok in tokens[1:7]:
                    up = tok.upper()
                    if len(up) == 3 and up.isalnum() and up not in _SOLVENT_RESNAMES and up not in THREE_TO_ONE:
                        ligands.add(up)
                        break

    return sorted(ligands), hetnam_map


def _extract_pdb_header_metadata(
    raw_text: str,
) -> Tuple[Optional[str], Optional[str], Optional[float]]:
    """
    Extract (title, experimental_method, resolution_angstrom) from standard PDB
    TITLE, EXPDTA, and REMARK 2 RESOLUTION records.
    """
    if not raw_text:
        return None, None, None
    title_parts: List[str] = []
    exp_method: Optional[str] = None
    resolution: Optional[float] = None

    for line in raw_text.splitlines():
        rec = line[:6].strip()
        if rec == "TITLE":
            frag = line[10:].strip()
            if frag:
                title_parts.append(frag)
        elif rec == "EXPDTA":
            frag = line[10:].strip()
            if frag:
                exp_method = frag.rstrip(";").strip()
        elif line.startswith("REMARK   2 RESOLUTION.") and "ANGSTROM" in line.upper():
            tokens = line[22:].strip().split()
            if tokens:
                try:
                    val = float(tokens[0])
                    if math.isfinite(val) and val > 0:
                        resolution = round(val, 3)
                except ValueError:
                    pass
        elif rec == "ATOM":
            break

    full_title = " ".join(title_parts).strip() or None
    return full_title, exp_method, resolution


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  2. Backbone Dihedrals (Phi/Psi/Omega), Ramachandran & C-beta Deviations     ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def _classify_ramachandran_region(res_name: str, is_pre_pro: bool, phi: float, psi: float) -> str:
    """
    Classify (phi, psi) in degrees [-180, 180] into 'favored', 'allowed', or 'outlier'
    following MolProbity / Lovell et al. (2003) general, glycine, proline, and pre-proline contours.
    """
    rname = res_name.strip().upper()

    if rname == "GLY":
        # Glycine is achiral at CA and has symmetric favored basins
        in_alpha_l = (-140.0 <= phi <= -35.0) and (-75.0 <= psi <= 45.0)
        in_alpha_r = (35.0 <= phi <= 140.0) and (-45.0 <= psi <= 75.0)
        in_beta_l = (-180.0 <= phi <= -45.0) and (90.0 <= psi <= 180.0 or -180.0 <= psi <= -135.0)
        in_beta_r = (45.0 <= phi <= 180.0) and (135.0 <= psi <= 180.0 or -180.0 <= psi <= -90.0)
        if in_alpha_l or in_alpha_r or in_beta_l or in_beta_r:
            return "favored"
        in_allowed = (
            (-180.0 <= phi <= -20.0 and -180.0 <= psi <= 180.0)
            or (20.0 <= phi <= 180.0 and -180.0 <= psi <= 180.0)
        )
        return "allowed" if in_allowed else "outlier"

    if rname == "PRO":
        # Proline phi is constrained by the pyrrolidine ring near -65° ± 25°
        in_pro_alpha = (-95.0 <= phi <= -35.0) and (-65.0 <= psi <= 30.0)
        in_pro_polypro = (-95.0 <= phi <= -40.0) and (105.0 <= psi <= 180.0)
        if in_pro_alpha or in_pro_polypro:
            return "favored"
        in_pro_allowed = (-115.0 <= phi <= -25.0) and (-95.0 <= psi <= 55.0 or 80.0 <= psi <= 180.0 or -180.0 <= psi <= -150.0)
        return "allowed" if in_pro_allowed else "outlier"

    if is_pre_pro:
        in_pp_alpha = (-135.0 <= phi <= -40.0) and (-65.0 <= psi <= 30.0)
        in_pp_beta = (-175.0 <= phi <= -50.0) and (85.0 <= psi <= 180.0)
        if in_pp_alpha or in_pp_beta:
            return "favored"
        in_pp_allowed = (-180.0 <= phi <= -30.0) and (-95.0 <= psi <= 60.0 or 60.0 <= psi <= 180.0 or -180.0 <= psi <= -140.0)
        return "allowed" if in_pp_allowed else "outlier"

    # General non-Gly, non-Pro, non-prePro residues
    in_gen_alpha = (-140.0 <= phi <= -40.0) and (-70.0 <= psi <= 35.0)
    in_gen_beta = (-180.0 <= phi <= -45.0) and (85.0 <= psi <= 180.0 or -180.0 <= psi <= -145.0)
    in_gen_l_alpha = (40.0 <= phi <= 75.0) and (10.0 <= psi <= 65.0)
    if in_gen_alpha or in_gen_beta or in_gen_l_alpha:
        return "favored"

    in_gen_allowed = (
        (-180.0 <= phi <= -25.0 and -110.0 <= psi <= 65.0)
        or (-180.0 <= phi <= -30.0 and (65.0 <= psi <= 180.0 or -180.0 <= psi <= -125.0))
        or (25.0 <= phi <= 95.0 and -15.0 <= psi <= 90.0)
    )
    return "allowed" if in_gen_allowed else "outlier"


def _compute_cbeta_deviation_angstrom(res) -> Optional[float]:
    """
    Compute C-beta deviation (Å) between observed CB and ideal tetrahedral CB reconstructed
    from backbone N, CA, C coordinates (Lovell et al. 2003). Returns None for GLY or missing atoms.
    """
    res_name = res.get_resname().strip().upper()
    if res_name == "GLY":
        return None
    if not ("N" in res and "CA" in res and "C" in res and "CB" in res):
        return None
    try:
        v_n = res["N"].get_vector()
        v_ca = res["CA"].get_vector()
        v_c = res["C"].get_vector()
        v_cb_obs = res["CB"].get_vector()

        ca_n = (v_n - v_ca).normalized()
        ca_c = (v_c - v_ca).normalized()
        # Ideal tetrahedral CB direction from N-CA and C-CA
        bisector = (ca_n + ca_c).normalized()
        perp = (ca_n ** ca_c).normalized()
        # Tetrahedral geometry: ~1.53 Å bond length, angle projections
        ideal_dir = (-math.cos(math.radians(54.75)) * bisector + math.sin(math.radians(54.75)) * perp).normalized()
        v_cb_ideal = v_ca + (ideal_dir * 1.53)
        diff = v_cb_obs - v_cb_ideal
        return float(diff.norm())
    except Exception:
        return None


def analyze_dihedrals_and_cbeta(
    model_pdb_text: str,
    chain_id: str = "A",
) -> Tuple[Dict[str, Any], Dict[int, Dict[str, Any]]]:
    """
    Compute phi, psi, omega dihedrals, Ramachandran regions, cis-non-proline bonds,
    and C-beta deviations across the generated model.
    """
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("model_dihedral", io.StringIO(model_pdb_text))
    models = list(structure.get_models())
    if not models:
        return {}, {}

    chains = list(models[0].get_chains())
    primary_chain = next(
        (c for c in chains if (c.id.strip() or "A") == chain_id),
        chains[0] if chains else None,
    )
    if primary_chain is None:
        return {}, {}

    residues = [r for r in primary_chain.get_residues() if r.id[0] == " "]
    n_res = len(residues)

    favored_cnt = 0
    allowed_cnt = 0
    outlier_cnt = 0
    eval_cnt = 0
    outlier_labels: List[str] = []
    cis_non_pro_cnt = 0
    cis_non_pro_labels: List[str] = []
    cbeta_dev_cnt = 0

    per_res_map: Dict[int, Dict[str, Any]] = {}

    for idx, res in enumerate(residues):
        res_num = int(res.id[1])
        ins_code = res.id[2].strip()
        res_name = res.get_resname().strip().upper()
        one_letter = THREE_TO_ONE.get(res_name, "X")

        phi_deg: Optional[float] = None
        psi_deg: Optional[float] = None
        omega_deg: Optional[float] = None
        rama_region = "terminal"
        violations: List[str] = []

        # Phi: C(i-1) - N(i) - CA(i) - C(i)
        if idx > 0:
            prev_res = residues[idx - 1]
            if int(prev_res.id[1]) == res_num - 1 and all(k in prev_res for k in ("C", "CA")) and all(k in res for k in ("N", "CA", "C")):
                try:
                    phi_rad = calc_dihedral(
                        prev_res["C"].get_vector(),
                        res["N"].get_vector(),
                        res["CA"].get_vector(),
                        res["C"].get_vector(),
                    )
                    phi_deg = round(math.degrees(phi_rad), 2)
                except Exception:
                    phi_deg = None

                # Omega: CA(i-1) - C(i-1) - N(i) - CA(i)
                try:
                    omega_rad = calc_dihedral(
                        prev_res["CA"].get_vector(),
                        prev_res["C"].get_vector(),
                        res["N"].get_vector(),
                        res["CA"].get_vector(),
                    )
                    omega_deg = round(math.degrees(omega_rad), 2)
                    if abs(omega_deg) < 30.0 and res_name != "PRO":
                        cis_non_pro_cnt += 1
                        lbl = f"{res_name}{res_num}{ins_code} (omega={omega_deg:.1f}°)"
                        cis_non_pro_labels.append(lbl)
                        violations.append(f"Cis non-proline peptide bond (omega={omega_deg:.1f}°)")
                except Exception:
                    omega_deg = None

        # Psi: N(i) - CA(i) - C(i) - N(i+1)
        if idx < n_res - 1:
            next_res = residues[idx + 1]
            if int(next_res.id[1]) == res_num + 1 and all(k in res for k in ("N", "CA", "C")) and "N" in next_res:
                try:
                    psi_rad = calc_dihedral(
                        res["N"].get_vector(),
                        res["CA"].get_vector(),
                        res["C"].get_vector(),
                        next_res["N"].get_vector(),
                    )
                    psi_deg = round(math.degrees(psi_rad), 2)
                except Exception:
                    psi_deg = None

        if phi_deg is not None and psi_deg is not None:
            is_pre_pro = (idx < n_res - 1) and (residues[idx + 1].get_resname().strip().upper() == "PRO")
            rama_region = _classify_ramachandran_region(res_name, is_pre_pro, phi_deg, psi_deg)
            eval_cnt += 1
            if rama_region == "favored":
                favored_cnt += 1
            elif rama_region == "allowed":
                allowed_cnt += 1
            else:
                outlier_cnt += 1
                lbl = f"{res_name}{res_num}{ins_code} (phi={phi_deg:.1f}°, psi={psi_deg:.1f}°)"
                outlier_labels.append(lbl)
                violations.append(f"Ramachandran outlier (phi={phi_deg:.1f}°, psi={psi_deg:.1f}°)")

        cb_dev = _compute_cbeta_deviation_angstrom(res)
        if cb_dev is not None and cb_dev >= 0.25:
            cbeta_dev_cnt += 1
            violations.append(f"C-beta deviation ({cb_dev:.2f} Å >= 0.25 Å)")

        per_res_map[res_num] = {
            "residue_number": res_num,
            "insertion_code": ins_code,
            "chain_id": primary_chain.id.strip() or "A",
            "amino_acid": one_letter,
            "phi_degrees": phi_deg,
            "psi_degrees": psi_deg,
            "omega_degrees": omega_deg,
            "ramachandran_region": rama_region,
            "has_stereochemical_violation": len(violations) > 0,
            "violation_details": violations,
        }

    fav_pct = round((favored_cnt / eval_cnt) * 100.0, 2) if eval_cnt > 0 else None
    all_pct = round((allowed_cnt / eval_cnt) * 100.0, 2) if eval_cnt > 0 else None
    out_pct = round((outlier_cnt / eval_cnt) * 100.0, 2) if eval_cnt > 0 else None

    summary = {
        "ramachandran_evaluated_residues": eval_cnt,
        "ramachandran_favored_count": favored_cnt,
        "ramachandran_allowed_count": allowed_cnt,
        "ramachandran_outlier_count": outlier_cnt,
        "ramachandran_favored_percent": fav_pct,
        "ramachandran_allowed_percent": all_pct,
        "ramachandran_outlier_percent": out_pct,
        "ramachandran_outliers": outlier_labels,
        "cis_non_proline_count": cis_non_pro_cnt,
        "cis_non_proline_residues": cis_non_pro_labels,
        "cbeta_deviations_count": cbeta_dev_cnt,
    }
    return summary, per_res_map


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  3. OpenStructure Stereochemistry & Local Phenix MolProbity Assessment       ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

_OST_STEREO_SCRIPT = """
import sys, json, ost, ost.io, ost.mol.alg as alg

pdb_path = sys.argv[1]
out_path = sys.argv[2]

ent = ost.io.LoadPDB(pdb_path, fault_tolerant=True)
src = ent.Select("aname!=OXT")

_, clash_info = alg.FilterClashes(src, alg.DefaultClashingDistances())
_, stereo_4 = alg.CheckStereoChemistry(
    src,
    alg.DefaultBondStereoChemicalParams(),
    alg.DefaultAngleStereoChemicalParams(),
    4.0,
    4.0,
)
_, stereo_12 = alg.CheckStereoChemistry(
    src,
    alg.DefaultBondStereoChemicalParams(),
    alg.DefaultAngleStereoChemicalParams(),
    12.0,
    12.0,
)

bond_v_list = []
res_violations = {}
for bv in stereo_4.GetBondViolationList():
    a1 = bv.GetFirstAtom()
    a2 = bv.GetSecondAtom()
    rnum = a1.GetResNum().GetNum()
    res_obj = src.FindResidue(a1.GetChainName(), a1.GetResNum())
    rname = res_obj.GetName() if res_obj.IsValid() else "RES"
    desc = f"{a1.GetChainName()}:{rname}{rnum} ({a1.GetAtomName()}-{a2.GetAtomName()})"
    bond_v_list.append(desc)
    res_violations.setdefault(str(rnum), []).append(f"Bond length outlier {a1.GetAtomName()}-{a2.GetAtomName()}")

angle_v_list = []
for av in stereo_4.GetAngleViolationList():
    a1 = av.GetFirstAtom()
    a2 = av.GetSecondAtom()
    a3 = av.GetThirdAtom()
    rnum = a2.GetResNum().GetNum()
    res_obj = src.FindResidue(a2.GetChainName(), a2.GetResNum())
    rname = res_obj.GetName() if res_obj.IsValid() else "RES"
    desc = f"{a2.GetChainName()}:{rname}{rnum} ({a1.GetAtomName()}-{a2.GetAtomName()}-{a3.GetAtomName()})"
    angle_v_list.append(desc)
    res_violations.setdefault(str(rnum), []).append(f"Bond angle outlier {a1.GetAtomName()}-{a2.GetAtomName()}-{a3.GetAtomName()}")

for cl in clash_info.GetClashList():
    a1 = cl.GetFirstAtom()
    a2 = cl.GetSecondAtom()
    r1 = a1.GetResNum().GetNum()
    r2 = a2.GetResNum().GetNum()
    res_violations.setdefault(str(r1), []).append(f"Clash {a1.GetAtomName()}..{r2}.{a2.GetAtomName()}")

phenix_scores = None
try:
    import promod3.modelling as pm3_mod
    phenix_scores = pm3_mod.RunMolProbity(pdb_path)
except Exception:
    phenix_scores = None

payload = {
    "ost_clashes_count": int(clash_info.GetClashCount()),
    "ost_average_clash_offset_angstrom": round(float(clash_info.GetAverageOffset()), 4),
    "ost_bonds_evaluated": int(stereo_4.GetBondCount()),
    "ost_bad_bonds_count_4sigma": int(stereo_4.GetBadBondCount()),
    "ost_bad_bonds_count_12sigma": int(stereo_12.GetBadBondCount()),
    "ost_avg_bond_z_score": round(float(stereo_4.GetAvgZscoreBonds()), 4),
    "ost_angles_evaluated": int(stereo_4.GetAngleCount()),
    "ost_bad_angles_count_4sigma": int(stereo_4.GetBadAngleCount()),
    "ost_bad_angles_count_12sigma": int(stereo_12.GetBadAngleCount()),
    "ost_avg_angle_z_score": round(float(stereo_4.GetAvgZscoreAngles()), 4),
    "ost_bond_violations": bond_v_list[:25],
    "ost_angle_violations": angle_v_list[:25],
    "res_violations": res_violations,
    "phenix_scores": phenix_scores,
}
with open(out_path, "w", encoding="utf-8") as f:
    json.dump(payload, f)
"""


def run_molprobity_and_stereochemistry_assessment(
    model_pdb_text: str,
    chain_id: str = "A",
    engine: Optional[ProMod3Engine] = None,
) -> Tuple[MolProbityAndStereochemistryReport, Dict[int, Dict[str, Any]]]:
    """
    Perform backbone dihedral (Ramachandran, omega, C-beta deviation) analysis in Biopython
    and execute OpenStructure 2.12.0 `CheckStereoChemistry` + `FilterClashes` (and `phenix.molprobity`
    if installed) in WSL2.
    """
    dihedral_summary, per_res_map = analyze_dihedrals_and_cbeta(model_pdb_text, chain_id=chain_id)
    pm_engine = engine or ProMod3Engine()

    run_dir = tempfile.mkdtemp(prefix="rf_stereo_")
    try:
        pdb_path = os.path.join(run_dir, "model.pdb")
        script_path = os.path.join(run_dir, "run_stereo.py")
        out_path = os.path.join(run_dir, "stereo_out.json")

        with open(pdb_path, "w", encoding="utf-8") as f:
            f.write(model_pdb_text)
        with open(script_path, "w", encoding="utf-8") as f:
            f.write(_OST_STEREO_SCRIPT)

        exec_pdb = pm_engine.to_exec_path(pdb_path)
        exec_script = pm_engine.to_exec_path(script_path)
        exec_out = pm_engine.to_exec_path(out_path)
        py_bin = f"{pm_engine._resolve_wsl_conda_env_path()}/bin/python"

        cmd = pm_engine.build_exec_command([py_bin, exec_script, exec_pdb, exec_out])
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=45, shell=False)

        ost_data: Dict[str, Any] = {}
        ost_ok = False
        if res.returncode == 0 and os.path.isfile(out_path):
            with open(out_path, "r", encoding="utf-8") as f:
                ost_data = json.load(f)
            ost_ok = True
        else:
            logger.warning(f"OpenStructure stereochemistry check returned {res.returncode}: {res.stderr}")

        res_violations = ost_data.get("res_violations") or {}
        for rnum_str, v_list in res_violations.items():
            try:
                rnum = int(rnum_str)
            except ValueError:
                continue
            if rnum in per_res_map:
                per_res_map[rnum]["has_stereochemical_violation"] = True
                per_res_map[rnum]["violation_details"].extend(v_list)

        phenix_scores = ost_data.get("phenix_scores")
        phenix_ok = isinstance(phenix_scores, dict) and "MolProbity score" in phenix_scores

        mp_score = float(phenix_scores["MolProbity score"]) if phenix_ok else None
        mp_clash = float(phenix_scores["Clashscore"]) if (phenix_ok and "Clashscore" in phenix_scores) else None
        rot_out = float(phenix_scores["Rotamer outliers"]) if (phenix_ok and "Rotamer outliers" in phenix_scores) else None
        rms_bonds = float(phenix_scores["RMS(bonds)"]) if (phenix_ok and "RMS(bonds)" in phenix_scores) else None
        rms_angles = float(phenix_scores["RMS(angles)"]) if (phenix_ok and "RMS(angles)" in phenix_scores) else None

        rama_fav = (
            float(phenix_scores["Ramachandran favored"])
            if (phenix_ok and "Ramachandran favored" in phenix_scores)
            else dihedral_summary.get("ramachandran_favored_percent")
        )
        rama_out = (
            float(phenix_scores["Ramachandran outliers"])
            if (phenix_ok and "Ramachandran outliers" in phenix_scores)
            else dihedral_summary.get("ramachandran_outlier_percent")
        )
        cb_dev = (
            int(phenix_scores["C-beta deviations"])
            if (phenix_ok and "C-beta deviations" in phenix_scores)
            else dihedral_summary.get("cbeta_deviations_count")
        )

        if phenix_ok:
            status = "completed_phenix"
            msg = (
                f"Completed full Phenix MolProbity & OpenStructure stereochemical validation "
                f"(MolProbity score {mp_score:.2f}, Clashscore {mp_clash:.2f}, "
                f"Ramachandran favored {rama_fav:.1f}%)."
            )
        elif ost_ok:
            status = "completed_openstructure_and_dihedrals"
            cis_cnt = dihedral_summary.get("cis_non_proline_count", 0)
            cis_note = (
                f" Flagged {cis_cnt} non-proline cis-peptide bond(s): "
                f"{', '.join(dihedral_summary.get('cis_non_proline_residues', [])[:5])}."
                if cis_cnt > 0
                else ""
            )
            msg = (
                f"Completed OpenStructure 2.12.0 stereochemistry & Biopython backbone dihedral validation "
                f"(approximate Ramachandran bounding-box favored {rama_fav:.1f}%, outliers {rama_out:.1f}%, "
                f"OST clashes {ost_data.get('ost_clashes_count', 0)}, "
                f"4-sigma bond violations {ost_data.get('ost_bad_bonds_count_4sigma', 0)}, "
                f"4-sigma angle violations {ost_data.get('ost_bad_angles_count_4sigma', 0)}).{cis_note} "
                "Local phenix.molprobity binary is not installed, so Phenix-specific composite MolProbity score, "
                "Clashscore, RMS(bonds/angles), and rotamer outlier % are marked unavailable (None, never 0)."
            )
        else:
            status = "completed_dihedrals_only"
            msg = (
                f"Completed Biopython backbone dihedral & C-beta validation "
                f"(approximate Ramachandran bounding-box favored {rama_fav}%). "
                "OpenStructure and Phenix MolProbity stereochemistry are unavailable."
            )

        report = MolProbityAndStereochemistryReport(
            status=status,
            status_message=msg,
            phenix_molprobity_available=phenix_ok,
            openstructure_stereo_available=ost_ok,
            molprobity_score=mp_score,
            molprobity_clashscore=mp_clash,
            rotamer_outliers_percent=rot_out,
            cbeta_deviations_count=cb_dev,
            rms_bonds_angstrom=rms_bonds,
            rms_angles_degrees=rms_angles,
            ramachandran_evaluated_residues=dihedral_summary.get("ramachandran_evaluated_residues", 0),
            ramachandran_favored_count=dihedral_summary.get("ramachandran_favored_count", 0),
            ramachandran_allowed_count=dihedral_summary.get("ramachandran_allowed_count", 0),
            ramachandran_outlier_count=dihedral_summary.get("ramachandran_outlier_count", 0),
            ramachandran_favored_percent=rama_fav,
            ramachandran_allowed_percent=dihedral_summary.get("ramachandran_allowed_percent"),
            ramachandran_outlier_percent=rama_out,
            ramachandran_outliers=dihedral_summary.get("ramachandran_outliers", []),
            cis_non_proline_count=dihedral_summary.get("cis_non_proline_count", 0),
            cis_non_proline_residues=dihedral_summary.get("cis_non_proline_residues", []),
            ost_clashes_count=ost_data.get("ost_clashes_count") if ost_ok else None,
            ost_average_clash_offset_angstrom=ost_data.get("ost_average_clash_offset_angstrom") if ost_ok else None,
            ost_bonds_evaluated=ost_data.get("ost_bonds_evaluated") if ost_ok else None,
            ost_bad_bonds_count_4sigma=ost_data.get("ost_bad_bonds_count_4sigma") if ost_ok else None,
            ost_bad_bonds_count_12sigma=ost_data.get("ost_bad_bonds_count_12sigma") if ost_ok else None,
            ost_avg_bond_z_score=ost_data.get("ost_avg_bond_z_score") if ost_ok else None,
            ost_angles_evaluated=ost_data.get("ost_angles_evaluated") if ost_ok else None,
            ost_bad_angles_count_4sigma=ost_data.get("ost_bad_angles_count_4sigma") if ost_ok else None,
            ost_bad_angles_count_12sigma=ost_data.get("ost_bad_angles_count_12sigma") if ost_ok else None,
            ost_avg_angle_z_score=ost_data.get("ost_avg_angle_z_score") if ost_ok else None,
            ost_bond_violations=ost_data.get("ost_bond_violations", []),
            ost_angle_violations=ost_data.get("ost_angle_violations", []),
        )
        return report, per_res_map
    finally:
        shutil.rmtree(run_dir, ignore_errors=True)


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  4. Official SWISS-MODEL QMEAN Web Service API Client                        ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def _parse_qmean_result_json(
    data: Dict[str, Any],
    results_json_url: Optional[str],
    user_consent: bool,
) -> QMEANAssessmentReport:
    """Parse an official SWISS-MODEL QMEAN JSON payload into a QMEANAssessmentReport."""
    raw_status = str(data.get("status") or "").upper()
    project_name = data.get("project_name")
    method = data.get("method")
    qmean_ver = data.get("qmean_version")
    smtl_ver = data.get("smtl_version")
    results_page = data.get("results_page")

    if raw_status in ("QUEUEING", "RUNNING", "PENDING"):
        return QMEANAssessmentReport(
            status="running",
            status_message=(
                f"SWISS-MODEL QMEAN job is currently {raw_status} on remote SIB server. "
                f"Poll results_json_url ('{results_json_url}') to retrieve final scores."
            ),
            user_consent_granted=user_consent,
            project_name=project_name,
            method=method,
            qmean_version=qmean_ver,
            smtl_version=smtl_ver,
            results_json_url=results_json_url,
            results_page_url=results_page,
        )

    if raw_status != "COMPLETED":
        return QMEANAssessmentReport(
            status="failed",
            status_message=f"SWISS-MODEL QMEAN service returned status '{raw_status or 'UNKNOWN'}'.",
            user_consent_granted=user_consent,
            project_name=project_name,
            method=method,
            qmean_version=qmean_ver,
            smtl_version=smtl_ver,
            results_json_url=results_json_url,
            results_page_url=results_page,
        )

    models_dict = data.get("models") or {}
    first_model = next(iter(models_dict.values()), {}) if isinstance(models_dict, dict) else {}
    scores = (first_model.get("scores") or {}) if isinstance(first_model, dict) else {}
    g_scores = (scores.get("global_scores") or {}) if isinstance(scores, dict) else {}
    l_scores = (scores.get("local_scores") or {}) if isinstance(scores, dict) else {}

    def _f(key: str) -> Optional[float]:
        val = g_scores.get(key)
        if isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val)):
            return round(float(val), 4)
        return None

    per_res_qmeandisco: Dict[int, float] = {}
    if isinstance(l_scores, dict) and l_scores:
        first_chain_scores = next(iter(l_scores.values()), None)
        if isinstance(first_chain_scores, list):
            for idx, val in enumerate(first_chain_scores, start=1):
                if isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val)):
                    per_res_qmeandisco[idx] = round(float(val), 4)
        elif isinstance(first_chain_scores, dict):
            for k, val in first_chain_scores.items():
                try:
                    rnum = int(str(k).split(".")[0])
                except ValueError:
                    continue
                if isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val)):
                    per_res_qmeandisco[rnum] = round(float(val), 4)

    qd_global = _f("avg_local_score")
    qd_err = _f("avg_local_score_error")
    q4_norm = _f("qmean4_norm_score")
    q4_z = _f("qmean4_z_score")
    q6_norm = _f("qmean6_norm_score")
    q6_z = _f("qmean6_z_score")

    return QMEANAssessmentReport(
        status="completed",
        status_message=(
            f"SWISS-MODEL QMEAN ({method or 'QMEANDisCo'} v{qmean_ver or '4.6.0'}) completed: "
            f"QMEANDisCo Global = {qd_global} ± {qd_err}, QMEAN4 = {q4_norm} (Z = {q4_z}), "
            f"QMEAN6 = {q6_norm} (Z = {q6_z})."
        ),
        user_consent_granted=user_consent,
        project_name=project_name,
        method=method,
        qmean_version=qmean_ver,
        smtl_version=smtl_ver,
        results_json_url=results_json_url,
        results_page_url=results_page,
        qmeandisco_global=qd_global,
        qmeandisco_error=qd_err,
        qmean4_norm_score=q4_norm,
        qmean4_z_score=q4_z,
        qmean6_norm_score=q6_norm,
        qmean6_z_score=q6_z,
        torsion_z_score=_f("torsion_z_score"),
        cbeta_z_score=_f("cbeta_z_score"),
        interaction_z_score=_f("interaction_z_score"),
        packing_z_score=_f("packing_z_score"),
        ss_agreement_z_score=_f("ss_agreement_z_score"),
        acc_agreement_z_score=_f("acc_agreement_z_score"),
        per_residue_qmeandisco=per_res_qmeandisco,
    )


async def run_qmean_web_assessment(
    model_pdb_text: str,
    run_qmean: bool = False,
    user_consent: bool = False,
    email: Optional[str] = None,
    project_name: str = "ReadingFrameV2_QualityAssessment",
    method: str = "qmeandisco",
    existing_result_url: Optional[str] = None,
    poll_timeout_seconds: float = 45.0,
    client: Optional[httpx.AsyncClient] = None,
) -> QMEANAssessmentReport:
    """
    Submit or retrieve QMEANDisCo, QMEAN4, and QMEAN6 scores from the official SWISS-MODEL QMEAN API.
    Enforces explicit user consent (`user_consent=True`) before any external structure upload.
    """
    if not run_qmean and not existing_result_url:
        return QMEANAssessmentReport(
            status="not_requested",
            status_message="External SWISS-MODEL QMEAN assessment was not requested for this run.",
            user_consent_granted=False,
        )

    if not user_consent:
        return QMEANAssessmentReport(
            status="consent_required",
            status_message=(
                "External upload to the SWISS-MODEL QMEAN server was blocked because explicit user consent "
                "was not granted (qmean_user_consent=True is required before transmitting structure coordinates externally)."
            ),
            user_consent_granted=False,
        )

    clean_method = (method or "qmeandisco").strip().lower()
    if clean_method not in ("qmeandisco", "qmean", "qmeanbrane"):
        clean_method = "qmeandisco"

    res_url = existing_result_url.strip() if existing_result_url and existing_result_url.strip() else None
    contact_email = (email or "").strip()
    if not res_url:
        # Never invent or fall back to a default email address; require a valid user-supplied email.
        at_idx = contact_email.find("@")
        domain_part = contact_email[at_idx + 1 :] if at_idx > 0 else ""
        if (
            not contact_email
            or " " in contact_email
            or at_idx <= 0
            or "." not in domain_part
            or domain_part.startswith(".")
            or domain_part.endswith(".")
        ):
            return QMEANAssessmentReport(
                status="email_required",
                status_message=(
                    "External upload to the SWISS-MODEL QMEAN server was blocked because a valid user-supplied "
                    "email address is required by SWISS-MODEL before submitting coordinates externally."
                ),
                user_consent_granted=True,
            )

    async def _execute(c: httpx.AsyncClient) -> QMEANAssessmentReport:
        nonlocal res_url
        try:
            if not res_url:
                resp = await c.post(
                    _QMEAN_SUBMIT_URL,
                    data={
                        "project_name": project_name,
                        "email": contact_email,
                        "method": clean_method,
                    },
                    files={"structure": ("model.pdb", model_pdb_text, "chemical/x-pdb")},
                    timeout=20.0,
                )
                if resp.status_code != 200:
                    return QMEANAssessmentReport(
                        status="failed",
                        status_message=f"SWISS-MODEL QMEAN submission returned HTTP {resp.status_code}: {resp.text[:300]}",
                        user_consent_granted=True,
                    )
                submit_data = resp.json()
                res_url = submit_data.get("results_json")
                if not res_url:
                    return QMEANAssessmentReport(
                        status="failed",
                        status_message="SWISS-MODEL QMEAN submission succeeded but did not return a results_json URL.",
                        user_consent_granted=True,
                    )
                if str(submit_data.get("status", "")).upper() == "COMPLETED":
                    return _parse_qmean_result_json(submit_data, res_url, True)

            t_start = time.monotonic()
            last_json: Dict[str, Any] = {}
            while True:
                poll_resp = await c.get(res_url, timeout=15.0)
                if poll_resp.status_code != 200:
                    return QMEANAssessmentReport(
                        status="failed",
                        status_message=f"Polling SWISS-MODEL QMEAN result URL returned HTTP {poll_resp.status_code}.",
                        user_consent_granted=True,
                        results_json_url=res_url,
                    )
                last_json = poll_resp.json()
                st = str(last_json.get("status") or "").upper()
                if st in ("COMPLETED", "FAILED"):
                    return _parse_qmean_result_json(last_json, res_url, True)
                if (time.monotonic() - t_start) >= poll_timeout_seconds:
                    return _parse_qmean_result_json(last_json, res_url, True)
                await asyncio.sleep(3.0)
        except Exception as e:
            return QMEANAssessmentReport(
                status="unavailable",
                status_message=f"SWISS-MODEL QMEAN service unreachable or timed out: {e}",
                user_consent_granted=True,
                results_json_url=res_url,
            )

    if client:
        return await _execute(client)
    c = await get_shared_http_client()
    return await _execute(c)


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  5. Actual Structural-Accuracy Benchmarking (`ost compare-structures`)       ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def _parse_ost_rnum_key(rnum_str: str) -> Tuple[Optional[int], str]:
    """
    Parse OpenStructure residue number string '<num>.<inscode>' (e.g. '42.' or '42.A' or '-1.').
    Returns (int_res_num, ins_code).
    """
    if not rnum_str or "." not in rnum_str:
        try:
            return int(rnum_str), ""
        except ValueError:
            return None, ""
    num_part, ins_part = rnum_str.split(".", 1)
    try:
        return int(num_part), ins_part.strip()
    except ValueError:
        return None, ""


async def run_openstructure_accuracy_benchmark(
    model_pdb_text: str,
    template_pdb_id: Optional[str] = None,
    reference_pdb_id: Optional[str] = None,
    reference_chain_id: Optional[str] = "A",
    reference_structure_text: Optional[str] = None,
    reference_format_hint: Optional[str] = None,
    allow_template_as_reference: bool = False,
    rcsb_adapter: Optional[RCSBAdapter] = None,
    client: Optional[httpx.AsyncClient] = None,
    engine: Optional[ProMod3Engine] = None,
) -> StructuralAccuracyBenchmarkReport:
    """
    Benchmark a generated 3D homology model against an experimental reference structure
    using OpenStructure 2.12.0 (`ost compare-structures`):
      - TM-score (`--tm-score`, US-align integration)
      - Global and per-residue lDDT (`--lddt`, `--local-lddt`)
      - Global and per-residue backbone lDDT (`--bb-lddt`, `--bb-local-lddt`)
      - GDT-TS and GDT-HA (`--rigid-scores`)
      - C-alpha RMSD after rigid Kabsch superposition (`--rigid-scores`)
    """
    has_ref_text = bool(reference_structure_text and reference_structure_text.strip())
    has_ref_id = bool(reference_pdb_id and reference_pdb_id.strip())

    if not has_ref_text and not has_ref_id:
        return StructuralAccuracyBenchmarkReport(
            status="no_reference_supplied",
            status_message=(
                "No experimental reference structure was supplied. Actual TM-score, lDDT, GDT-TS, and RMSD "
                "require a verified experimental reference structure and are never fabricated."
            ),
        )

    clean_ref_id = validate_pdb_id(reference_pdb_id, allow_custom=has_ref_text)
    req_ref_chain = validate_chain_id(reference_chain_id)

    # Blind benchmark safeguard: never allow the modelling template to be used as the benchmark reference
    if (
        template_pdb_id
        and clean_ref_id != "CUST"
        and clean_ref_id.upper() == template_pdb_id.strip().upper()
        and not allow_template_as_reference
    ):
        raise ValueError(
            f"Blind benchmark safeguard violation: reference structure '{clean_ref_id}' is identical to the "
            f"modelling template '{template_pdb_id}'. A blind structural-accuracy benchmark requires an independent "
            "experimental reference structure."
        )

    rcsb = rcsb_adapter or RCSBAdapter()
    pm_engine = engine or ProMod3Engine()

    # Check if raw reference is mmCIF or PDB
    raw_ref_source = reference_structure_text.strip() if has_ref_text else ""
    if not has_ref_text:
        async def _download_raw_ref(c: httpx.AsyncClient) -> str:
            url = f"{rcsb.download_base}/{clean_ref_id}.pdb"
            resp = await c.get(url, timeout=rcsb.timeout)
            if resp.status_code == 404:
                raise TemplateNotFoundError(f"Reference PDB entry '{clean_ref_id}' was not found in RCSB PDB.")
            if resp.status_code != 200 or not resp.text.strip():
                raise TemplatePreparationError(f"RCSB download returned HTTP {resp.status_code} for '{clean_ref_id}'.")
            return resp.text

        if client:
            raw_ref_source = await _download_raw_ref(client)
        else:
            cached_ref = rcsb_pdb_cache.get(clean_ref_id)
            if cached_ref is not None:
                raw_ref_source = cached_ref
            else:
                c = await get_shared_http_client()
                raw_ref_source = await _download_raw_ref(c)
                rcsb_pdb_cache.set(clean_ref_id, raw_ref_source)

    # Detect bound ligands and PDB header metadata in the raw reference structure before solvent/HETATM stripping
    ligands_present, hetnam_map = extract_ligands_from_structure_text(raw_ref_source, req_ref_chain)
    hdr_title, hdr_method, hdr_res = _extract_pdb_header_metadata(raw_ref_source)

    # Prepare and validate the reference chain via prepare_template_structure
    ref_prep = await prepare_template_structure(
        template_pdb_id=clean_ref_id if not has_ref_text or reference_pdb_id else None,
        template_chain_id=req_ref_chain,
        template_pdb_text=raw_ref_source,
        rcsb_adapter=rcsb,
        client=client,
        engine=pm_engine,
    )
    if hdr_title and (not ref_prep.title or ref_prep.title.startswith("PDB Template")):
        ref_prep.title = hdr_title
    if hdr_method and (not ref_prep.experimental_method or ref_prep.experimental_method in ("EXPERIMENTAL", "USER SUPPLIED COORDINATES")):
        ref_prep.experimental_method = hdr_method
    if hdr_res is not None and ref_prep.resolution_angstrom is None:
        ref_prep.resolution_angstrom = hdr_res

    ligand_note: Optional[str] = None
    if ligands_present:
        lig_descriptions = [
            f"{code} ({hetnam_map[code]})" if code in hetnam_map else code
            for code in ligands_present
        ]
        ligand_note = (
            f"Experimental reference {ref_prep.pdb_id} chain {ref_prep.resolved_auth_chain_id} was determined in a "
            f"ligand-bound complex containing: {', '.join(lig_descriptions)}. Ligand binding (such as bisubstrate "
            "inhibitors in adenylate kinase) can induce large domain closures (open-to-closed conformational shifts) "
            "that elevate global C-alpha RMSD and lower GDT-TS/TM-score relative to unliganded or divergently "
            "liganded templates."
        )

    # Validate model residue count
    model_val = validate_structure_content(model_pdb_text, format_hint="pdb")
    model_res_count = model_val.residue_count
    model_chain_id = model_val.chains[0] if model_val.chains else "A"

    # Strip COMPND records from extracted single-chain reference PDB so OpenStructure LoadPDB does not fail
    # trying to map multi-chain COMPND MOL_ID headers onto omitted dimer chains (e.g. chain B in 2C95).
    clean_ref_pdb_lines = [
        line
        for line in ref_prep.extracted_chain_pdb_text.splitlines()
        if not line.startswith("COMPND")
    ]
    clean_ref_pdb = "\n".join(clean_ref_pdb_lines) + "\n"

    run_dir = tempfile.mkdtemp(prefix="rf_ost_bench_")
    try:
        model_path = os.path.join(run_dir, "model.pdb")
        ref_path = os.path.join(run_dir, "reference.pdb")
        out_json_path = os.path.join(run_dir, "compare_out.json")

        with open(model_path, "w", encoding="utf-8") as f:
            f.write(model_pdb_text)
        with open(ref_path, "w", encoding="utf-8") as f:
            f.write(clean_ref_pdb)

        exec_model = pm_engine.to_exec_path(model_path)
        exec_ref = pm_engine.to_exec_path(ref_path)
        exec_out = pm_engine.to_exec_path(out_json_path)
        ost_bin = f"{pm_engine._resolve_wsl_conda_env_path()}/bin/ost"

        ref_auth_chain = ref_prep.resolved_auth_chain_id
        cmd = pm_engine.build_exec_command([
            ost_bin,
            "compare-structures",
            "-m",
            exec_model,
            "-r",
            exec_ref,
            "-o",
            exec_out,
            "-ft",
            "-c",
            f"{ref_auth_chain}:{model_chain_id}",
            "--lddt",
            "--local-lddt",
            "--bb-lddt",
            "--bb-local-lddt",
            "--rigid-scores",
            "--tm-score",
            "--dump-pepnuc-alns",
            "--dump-aligned-residues",
        ])

        res = await asyncio.to_thread(
            subprocess.run,
            cmd,
            capture_output=True,
            text=True,
            timeout=120,
            shell=False,
        )

        if not os.path.isfile(out_json_path):
            return StructuralAccuracyBenchmarkReport(
                status="failed",
                status_message=f"OpenStructure compare-structures failed to produce output JSON: {res.stderr or res.stdout}",
                reference_pdb_id=ref_prep.pdb_id,
                reference_requested_chain_id=req_ref_chain,
                reference_resolved_auth_chain_id=ref_auth_chain,
            )

        with open(out_json_path, "r", encoding="utf-8") as f:
            ost_json = json.load(f)

        if ost_json.get("status") != "SUCCESS":
            tb = ost_json.get("traceback") or res.stderr or "Unknown OpenStructure error"
            return StructuralAccuracyBenchmarkReport(
                status="failed",
                status_message=f"OpenStructure compare-structures reported FAILURE: {tb}",
                openstructure_version=ost_json.get("ost_version"),
                reference_pdb_id=ref_prep.pdb_id,
                reference_requested_chain_id=req_ref_chain,
                reference_resolved_auth_chain_id=ref_auth_chain,
            )

        def _round_opt(val: Any, digits: int = 4) -> Optional[float]:
            if isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val)):
                return round(float(val), digits)
            return None

        tm_score = _round_opt(ost_json.get("tm_score"), 4)
        lddt_global = _round_opt(ost_json.get("lddt"), 4)
        bb_lddt_global = _round_opt(ost_json.get("bb_lddt"), 4)
        gdt_ts = _round_opt(ost_json.get("oligo_gdtts"), 4)
        gdt_ha = _round_opt(ost_json.get("oligo_gdtha"), 4)
        ca_rmsd = _round_opt(ost_json.get("rmsd"), 3)

        raw_local_lddt: Dict[str, Any] = ost_json.get("local_lddt") or {}
        raw_bb_local_lddt: Dict[str, Any] = ost_json.get("bb_local_lddt") or {}

        local_lddt_by_res: Dict[int, float] = {}
        for key_str, val in raw_local_lddt.items():
            # key_str is '<chain>.<resnum>.<inscode>' e.g. 'A.1.'
            parts = str(key_str).split(".", 1)
            if len(parts) == 2:
                rnum, _ = _parse_ost_rnum_key(parts[1])
                if rnum is not None and isinstance(val, (int, float)) and math.isfinite(float(val)):
                    local_lddt_by_res[rnum] = round(float(val), 4)

        bb_local_lddt_by_res: Dict[int, float] = {}
        for key_str, val in raw_bb_local_lddt.items():
            parts = str(key_str).split(".", 1)
            if len(parts) == 2:
                rnum, _ = _parse_ost_rnum_key(parts[1])
                if rnum is not None and isinstance(val, (int, float)) and math.isfinite(float(val)):
                    bb_local_lddt_by_res[rnum] = round(float(val), 4)

        # Parse sequence-aligned residue mapping from aligned_residues
        mapped_pairs_count = 0
        per_res_comparison: List[ResidueQualityAndAccuracyPoint] = []
        aligned_blocks = ost_json.get("aligned_residues") or []
        for block in aligned_blocks:
            mdl_info = block.get("model") or {}
            ref_info = block.get("reference") or {}
            mdl_chain = mdl_info.get("chain") or model_chain_id
            ref_chain = ref_info.get("chain") or ref_auth_chain
            mdl_res_list = mdl_info.get("residues") or []
            ref_res_list = ref_info.get("residues") or []

            for m_item, r_item in zip(mdl_res_list, ref_res_list):
                if m_item is not None and r_item is not None:
                    mapped_pairs_count += 1
                if m_item is not None:
                    m_num, m_ins = _parse_ost_rnum_key(str(m_item.get("num", "")))
                    m_olc = str(m_item.get("olc", "X"))
                    if m_num is not None:
                        r_id_str: Optional[str] = None
                        r_olc_str: Optional[str] = None
                        if r_item is not None:
                            r_id_str = f"{ref_chain}.{r_item.get('num', '')}"
                            r_olc_str = str(r_item.get("olc", "X"))
                        per_res_comparison.append(
                            ResidueQualityAndAccuracyPoint(
                                residue_number=m_num,
                                insertion_code=m_ins,
                                chain_id=mdl_chain,
                                amino_acid=m_olc,
                                actual_local_lddt=local_lddt_by_res.get(m_num),
                                actual_backbone_local_lddt=bb_local_lddt_by_res.get(m_num),
                                reference_residue_id=r_id_str,
                                reference_amino_acid=r_olc_str,
                            )
                        )

        aln_strings: List[str] = ost_json.get("aln") or []
        aln_ref_seq: Optional[str] = None
        aln_mdl_seq: Optional[str] = None
        if aln_strings:
            fasta_lines = [l.strip() for l in aln_strings[0].splitlines() if l.strip()]
            seqs: List[str] = []
            cur: List[str] = []
            for l in fasta_lines:
                if l.startswith(">"):
                    if cur:
                        seqs.append("".join(cur))
                        cur = []
                else:
                    cur.append(l)
            if cur:
                seqs.append("".join(cur))
            if len(seqs) >= 2:
                aln_ref_seq, aln_mdl_seq = seqs[0], seqs[1]

        ref_total = ref_prep.coordinate_residue_count
        cov_model = round((mapped_pairs_count / max(model_res_count, 1)) * 100.0, 2) if model_res_count > 0 else None
        cov_ref = round((mapped_pairs_count / max(ref_total, 1)) * 100.0, 2) if ref_total > 0 else None

        inconsistent = [str(x) for x in (ost_json.get("inconsistent_residues") or [])]
        warnings: List[str] = list(ref_prep.warnings)
        if inconsistent:
            warnings.append(
                f"Detected {len(inconsistent)} aligned residue identity difference(s) between experimental reference "
                f"and target model: {', '.join(inconsistent[:10])}."
            )
        if ligand_note:
            warnings.append(ligand_note)

        msg = (
            f"OpenStructure {ost_json.get('ost_version', '2.12.0')} benchmark against experimental reference "
            f"{ref_prep.pdb_id}_{ref_auth_chain} completed across {mapped_pairs_count} mapped residues "
            f"({cov_model}% model coverage, {cov_ref}% reference coverage): "
            f"TM-score = {tm_score}, lDDT = {lddt_global}, Backbone lDDT = {bb_lddt_global}, "
            f"GDT-TS = {gdt_ts}, Cα RMSD = {ca_rmsd} Å."
        )

        return StructuralAccuracyBenchmarkReport(
            status="completed",
            status_message=msg,
            openstructure_version=ost_json.get("ost_version", "2.12.0"),
            reference_pdb_id=ref_prep.pdb_id,
            reference_requested_chain_id=req_ref_chain,
            reference_resolved_auth_chain_id=ref_auth_chain,
            reference_resolved_label_chain_id=ref_prep.resolved_label_chain_id,
            reference_title=ref_prep.title,
            reference_experimental_method=ref_prep.experimental_method,
            reference_resolution_angstrom=ref_prep.resolution_angstrom,
            reference_format="pdb",
            reference_ligands_present=ligands_present,
            reference_ligand_context_note=ligand_note,
            reference_total_residues=ref_total,
            reference_first_residue_number=ref_prep.first_residue_number,
            reference_last_residue_number=ref_prep.last_residue_number,
            reference_unobserved_residue_count=ref_prep.unobserved_residue_count,
            reference_unobserved_gaps=ref_prep.unobserved_internal_gaps,
            model_total_residues=model_res_count,
            mapped_residue_pairs_count=mapped_pairs_count,
            comparison_coverage_of_model_percent=cov_model,
            comparison_coverage_of_reference_percent=cov_ref,
            chain_mapping={str(k): str(v) for k, v in (ost_json.get("chain_mapping") or {}).items()},
            inconsistent_residues=inconsistent,
            aligned_reference_sequence=aln_ref_seq,
            aligned_model_sequence=aln_mdl_seq,
            tm_score=tm_score,
            lddt_global=lddt_global,
            bb_lddt_global=bb_lddt_global,
            gdt_ts=gdt_ts,
            gdt_ha=gdt_ha,
            ca_rmsd_angstrom=ca_rmsd,
            model_clashes_count=len(ost_json.get("model_clashes") or []),
            model_bad_bonds_count=len(ost_json.get("model_bad_bonds") or []),
            model_bad_angles_count=len(ost_json.get("model_bad_angles") or []),
            reference_clashes_count=len(ost_json.get("reference_clashes") or []),
            reference_bad_bonds_count=len(ost_json.get("reference_bad_bonds") or []),
            reference_bad_angles_count=len(ost_json.get("reference_bad_angles") or []),
            local_lddt_by_model_residue=local_lddt_by_res,
            bb_local_lddt_by_model_residue=bb_local_lddt_by_res,
            per_residue_comparison=per_res_comparison,
            warnings=warnings,
        )
    finally:
        shutil.rmtree(run_dir, ignore_errors=True)


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  6. Unified Quality & Accuracy Orchestrator                                  ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

async def evaluate_model_quality_and_benchmark(
    model_pdb_text: str,
    template_pdb_id: Optional[str] = None,
    benchmark_req: Optional[HomologyV2BenchmarkRequest] = None,
    rcsb_adapter: Optional[RCSBAdapter] = None,
    client: Optional[httpx.AsyncClient] = None,
    engine: Optional[ProMod3Engine] = None,
) -> Tuple[IndependentModelQualityReport, StructuralAccuracyBenchmarkReport]:
    """
    Execute:
      1. Stereochemical, Ramachandran, C-beta, and MolProbity assessment (OpenStructure 2.12.0 + Biopython + Phenix if installed).
      2. Official SWISS-MODEL QMEAN Web Service API assessment (when `run_qmean=True` and `qmean_user_consent=True`,
         or when an `existing_result_url` is supplied with `qmean_user_consent=True`).
      3. Actual OpenStructure 2.12.0 structural-accuracy benchmark against an experimental reference structure
         (when `reference_pdb_id` or `reference_structure_text` is supplied).
      4. Merge all per-residue scores (`qmeandisco_local_score`, `actual_local_lddt`, `actual_backbone_local_lddt`,
         `phi_degrees`, `psi_degrees`, `ramachandran_region`, `reference_residue_id`) into a unified per-residue profile.
    """
    req = benchmark_req or HomologyV2BenchmarkRequest()

    stereo_report, per_res_map = await asyncio.to_thread(
        run_molprobity_and_stereochemistry_assessment,
        model_pdb_text,
        "A",
        engine,
    )

    qmean_report = await run_qmean_web_assessment(
        model_pdb_text=model_pdb_text,
        run_qmean=req.run_qmean,
        user_consent=req.qmean_user_consent,
        email=req.qmean_email,
        project_name=req.qmean_project_name or "ReadingFrameV2_QualityAssessment",
        method=req.qmean_method,
        existing_result_url=req.qmean_result_url,
        poll_timeout_seconds=req.qmean_poll_timeout_seconds,
        client=client,
    )

    benchmark_report = await run_openstructure_accuracy_benchmark(
        model_pdb_text=model_pdb_text,
        template_pdb_id=template_pdb_id,
        reference_pdb_id=req.reference_pdb_id,
        reference_chain_id=req.reference_chain_id,
        reference_structure_text=req.reference_structure_text,
        reference_format_hint=req.reference_format_hint,
        allow_template_as_reference=req.allow_template_as_reference,
        rcsb_adapter=rcsb_adapter,
        client=client,
        engine=engine,
    )

    # Merge per-residue QMEANDisCo and per-residue actual lDDT into unified profile
    ref_map_by_res: Dict[int, ResidueQualityAndAccuracyPoint] = {
        pt.residue_number: pt for pt in benchmark_report.per_residue_comparison
    }

    unified_profile: List[ResidueQualityAndAccuracyPoint] = []
    for rnum in sorted(per_res_map.keys()):
        base_d = per_res_map[rnum]
        ref_pt = ref_map_by_res.get(rnum)
        qd_val = qmean_report.per_residue_qmeandisco.get(rnum)
        act_lddt = benchmark_report.local_lddt_by_model_residue.get(rnum)
        act_bb_lddt = benchmark_report.bb_local_lddt_by_model_residue.get(rnum)

        unified_profile.append(
            ResidueQualityAndAccuracyPoint(
                residue_number=rnum,
                insertion_code=base_d["insertion_code"],
                chain_id=base_d["chain_id"],
                amino_acid=base_d["amino_acid"],
                qmeandisco_local_score=qd_val,
                actual_local_lddt=act_lddt,
                actual_backbone_local_lddt=act_bb_lddt,
                reference_residue_id=ref_pt.reference_residue_id if ref_pt else None,
                reference_amino_acid=ref_pt.reference_amino_acid if ref_pt else None,
                phi_degrees=base_d["phi_degrees"],
                psi_degrees=base_d["psi_degrees"],
                omega_degrees=base_d["omega_degrees"],
                ramachandran_region=base_d["ramachandran_region"],
                has_stereochemical_violation=base_d["has_stereochemical_violation"],
                violation_details=base_d["violation_details"],
            )
        )

    if benchmark_report.status == "completed":
        benchmark_report = benchmark_report.model_copy(
            update={"per_residue_comparison": unified_profile}
        )

    notes = [
        "QMEANDisCo is an estimated model quality score (0-1) and must never be interpreted as actual experimental lDDT.",
        "Actual TM-score, lDDT, Backbone lDDT, GDT-TS, and C-alpha RMSD are only populated when benchmarked against a verified experimental reference structure.",
        "ProMod3 models never fabricate AlphaFold pLDDT values (mean_plddt is strictly None).",
    ]
    if not stereo_report.phenix_molprobity_available:
        notes.append(
            "Phenix MolProbity is not installed locally; MolProbity composite score, Clashscore, rotamer outliers, and RMS(bonds/angles) are reported as unavailable (None, never 0), "
            "and Ramachandran favored/allowed/outlier percentages use approximate (phi, psi) bounding-box contours rather than MolProbity density grids."
        )
    if stereo_report.cis_non_proline_count > 0:
        notes.append(
            f"Detected {stereo_report.cis_non_proline_count} non-proline cis-peptide bond(s) "
            f"({', '.join(stereo_report.cis_non_proline_residues[:5])}); verify local loop geometry in the 3D viewer."
        )

    ind_quality = IndependentModelQualityReport(
        qmean=qmean_report,
        stereochemistry_and_molprobity=stereo_report,
        per_residue_profile=unified_profile,
        scientific_notes=notes,
    )
    return ind_quality, benchmark_report
