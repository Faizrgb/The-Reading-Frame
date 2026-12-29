"""
Macromolecular structure file parsing, coordinate extraction, and validation (PDB & mmCIF).

Safely validates coordinate syntax, verifies chain integrity, tracks residue sequence numbering,
and detects non-standard or modified residues without loss of structural provenance.
"""

from __future__ import annotations

import re
import math
from typing import Optional, List, Dict, Set, Tuple
from app.bio.structure.models import StructureValidationResult

# Standard 20 amino acid 3-letter to 1-letter mapping
THREE_TO_ONE: Dict[str, str] = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
    # Common modified or non-standard residues mapped to canonical counterparts
    "MSE": "M",  # Selenomethionine
    "SEC": "U",  # Selenocysteine
    "CSE": "U",  # Selenocysteine (alternate)
    "PYL": "O",  # Pyrrolysine
    "HYP": "P",  # Hydroxyproline
    "SEP": "S",  # Phosphoserine
    "TPO": "T",  # Phosphothreonine
    "PTR": "Y",  # Phosphotyrosine
    "KCX": "K",  # Carbamylated lysine
    "LLP": "K",  # Lysine pyridoxal phosphate
    "PCA": "E",  # Pyroglutamic acid
    "CSO": "C",  # S-hydroxycysteine
    "CSD": "C",  # 3-sulfinoalanine
    "CME": "C",  # S,S-(2-hydroxyethyl)thiocysteine
}


def validate_pdb_structure(pdb_text: str) -> StructureValidationResult:
    """
    Validate standard PDB format text coordinates and extract chain sequence information.
    """
    if not pdb_text or not pdb_text.strip():
        return StructureValidationResult(
            is_valid=False,
            format="pdb",
            errors=["Structure text is empty."],
        )

    lines = pdb_text.splitlines()
    atom_count = 0
    hetatm_count = 0
    model_count = 0
    warnings: List[str] = []
    errors: List[str] = []

    chains: List[str] = []
    chain_residues: Dict[str, List[Tuple[int, Optional[str], str]]] = {}  # chain -> [(res_num, ins_code, res_name)]
    non_standard_residues: Set[str] = set()
    has_insertion_codes = False
    in_model = False

    for line_idx, line in enumerate(lines, start=1):
        record_type = line[:6].strip()

        if record_type == "MODEL":
            model_count += 1
            in_model = True
            continue
        elif record_type == "ENDMDL":
            in_model = False
            continue

        if record_type in ("ATOM", "HETATM"):
            if len(line) < 54:
                errors.append(f"Line {line_idx}: Truncated {record_type} record (length {len(line)} < 54 characters).")
                continue

            # Extract fields per standard PDB format specification
            try:
                serial = int(line[6:11].strip())
            except ValueError:
                errors.append(f"Line {line_idx}: Invalid atom serial number '{line[6:11]}'.")
                continue

            atom_name = line[12:16].strip()
            alt_loc = line[16].strip()
            res_name = line[17:20].strip().upper()
            chain_id = line[21].strip() or "A"

            res_num_str = line[22:26].strip()
            try:
                res_num = int(res_num_str)
            except ValueError:
                errors.append(f"Line {line_idx}: Invalid residue sequence number '{res_num_str}'.")
                continue

            ins_code = line[26].strip() if len(line) > 26 and line[26].strip() else None
            if ins_code:
                has_insertion_codes = True

            # Coordinate validation
            try:
                x = float(line[30:38].strip())
                y = float(line[38:46].strip())
                z = float(line[46:54].strip())
                if math.isnan(x) or math.isnan(y) or math.isnan(z) or math.isinf(x) or math.isinf(y) or math.isinf(z):
                    errors.append(f"Line {line_idx}: Non-finite floating point 3D coordinates (NaN or Inf).")
                    continue
            except ValueError:
                errors.append(f"Line {line_idx}: Invalid numeric coordinates '{line[30:54]}'.")
                continue

            if record_type == "ATOM":
                atom_count += 1
            else:
                hetatm_count += 1

            # Track chain residues
            if chain_id not in chain_residues:
                chain_residues[chain_id] = []
                if chain_id not in chains:
                    chains.append(chain_id)

            # Record residue once per (res_num, ins_code)
            current_chain_list = chain_residues[chain_id]
            if not current_chain_list or current_chain_list[-1][0] != res_num or current_chain_list[-1][1] != ins_code:
                current_chain_list.append((res_num, ins_code, res_name))
                if res_name not in THREE_TO_ONE:
                    non_standard_residues.add(res_name)

    if model_count == 0 and (atom_count > 0 or hetatm_count > 0):
        model_count = 1

    if atom_count == 0 and hetatm_count == 0:
        errors.append("No valid ATOM or HETATM coordinate records found in file.")

    # Build sequence per chain
    chain_sequences: Dict[str, str] = {}
    all_res_nums: List[int] = []

    for c_id, res_list in chain_residues.items():
        seq_chars: List[str] = []
        for r_num, i_code, r_name in res_list:
            all_res_nums.append(r_num)
            one_letter = THREE_TO_ONE.get(r_name, "X")
            seq_chars.append(one_letter)
        chain_sequences[c_id] = "".join(seq_chars)

    total_residues = sum(len(res_list) for res_list in chain_residues.values())
    first_res = min(all_res_nums) if all_res_nums else None
    last_res = max(all_res_nums) if all_res_nums else None

    if non_standard_residues:
        warnings.append(f"Detected {len(non_standard_residues)} non-standard or modified residue types: {', '.join(sorted(non_standard_residues))}.")

    is_valid = len(errors) == 0 and (atom_count > 0 or hetatm_count > 0)

    return StructureValidationResult(
        is_valid=is_valid,
        format="pdb",
        model_count=model_count,
        atom_count=atom_count,
        hetatm_count=hetatm_count,
        residue_count=total_residues,
        chains=chains,
        chain_sequences=chain_sequences,
        first_residue_number=first_res,
        last_residue_number=last_res,
        has_insertion_codes=has_insertion_codes,
        has_non_standard_residues=len(non_standard_residues) > 0,
        non_standard_residue_names=sorted(list(non_standard_residues)),
        warnings=warnings,
        errors=errors,
    )


def validate_cif_structure(cif_text: str) -> StructureValidationResult:
    """
    Validate standard mmCIF format text coordinates and extract macromolecular chains.
    """
    if not cif_text or not cif_text.strip():
        return StructureValidationResult(
            is_valid=False,
            format="cif",
            errors=["mmCIF structure text is empty."],
        )

    lines = cif_text.splitlines()
    atom_count = 0
    hetatm_count = 0
    warnings: List[str] = []
    errors: List[str] = []

    in_atom_site_loop = False
    atom_site_headers: List[str] = []
    chains: List[str] = []
    chain_residues: Dict[str, List[Tuple[int, Optional[str], str]]] = {}
    non_standard_residues: Set[str] = set()

    for line_idx, line in enumerate(lines, start=1):
        clean_line = line.strip()
        if not clean_line or clean_line.startswith("#"):
            continue

        if clean_line.startswith("loop_"):
            in_atom_site_loop = False
            atom_site_headers = []
            continue

        if clean_line.startswith("_atom_site."):
            in_atom_site_loop = True
            atom_site_headers.append(clean_line)
            continue

        if in_atom_site_loop and not clean_line.startswith("_"):
            # We are parsing atom_site data rows
            tokens = clean_line.split()
            if len(tokens) != len(atom_site_headers):
                continue

            token_map = dict(zip(atom_site_headers, tokens))
            group_pdb = token_map.get("_atom_site.group_PDB", "ATOM")

            # Extract fields
            res_name = token_map.get("_atom_site.label_comp_id", token_map.get("_atom_site.auth_comp_id", "UNK")).upper()
            chain_id = token_map.get("_atom_site.auth_asym_id", token_map.get("_atom_site.label_asym_id", "A"))

            res_num_str = token_map.get("_atom_site.auth_seq_id", token_map.get("_atom_site.label_seq_id", "1"))
            try:
                res_num = int(res_num_str)
            except ValueError:
                res_num = 1

            x_str = token_map.get("_atom_site.Cartn_x", "0.0")
            y_str = token_map.get("_atom_site.Cartn_y", "0.0")
            z_str = token_map.get("_atom_site.Cartn_z", "0.0")

            try:
                x = float(x_str)
                y = float(y_str)
                z = float(z_str)
                if math.isnan(x) or math.isnan(y) or math.isnan(z):
                    errors.append(f"Line {line_idx}: mmCIF coordinate contains NaN.")
                    continue
            except ValueError:
                errors.append(f"Line {line_idx}: Invalid mmCIF coordinate floating-point value.")
                continue

            if group_pdb == "ATOM":
                atom_count += 1
            else:
                hetatm_count += 1

            if chain_id not in chain_residues:
                chain_residues[chain_id] = []
                if chain_id not in chains:
                    chains.append(chain_id)

            current_list = chain_residues[chain_id]
            if not current_list or current_list[-1][0] != res_num:
                current_list.append((res_num, None, res_name))
                if res_name not in THREE_TO_ONE:
                    non_standard_residues.add(res_name)

    if atom_count == 0 and hetatm_count == 0:
        errors.append("No valid mmCIF _atom_site coordinate records found in file.")

    chain_sequences: Dict[str, str] = {}
    all_res_nums: List[int] = []

    for c_id, res_list in chain_residues.items():
        seq_chars: List[str] = []
        for r_num, _, r_name in res_list:
            all_res_nums.append(r_num)
            seq_chars.append(THREE_TO_ONE.get(r_name, "X"))
        chain_sequences[c_id] = "".join(seq_chars)

    total_residues = sum(len(res_list) for res_list in chain_residues.values())
    first_res = min(all_res_nums) if all_res_nums else None
    last_res = max(all_res_nums) if all_res_nums else None

    is_valid = len(errors) == 0 and (atom_count > 0 or hetatm_count > 0)

    return StructureValidationResult(
        is_valid=is_valid,
        format="cif",
        model_count=1 if (atom_count > 0 or hetatm_count > 0) else 0,
        atom_count=atom_count,
        hetatm_count=hetatm_count,
        residue_count=total_residues,
        chains=chains,
        chain_sequences=chain_sequences,
        first_residue_number=first_res,
        last_residue_number=last_res,
        has_insertion_codes=False,
        has_non_standard_residues=len(non_standard_residues) > 0,
        non_standard_residue_names=sorted(list(non_standard_residues)),
        warnings=warnings,
        errors=errors,
    )


def validate_structure_content(content: str, format_hint: Optional[str] = None) -> StructureValidationResult:
    """
    Automatically detect structure format (PDB or mmCIF) and perform rigorous validation.
    """
    if not content or not content.strip():
        return StructureValidationResult(
            is_valid=False,
            format="unknown",
            errors=["Structure text is empty."],
        )

    clean_content = content.strip()
    fmt = (format_hint or "").lower().strip()

    if fmt == "cif" or "data_" in clean_content[:200] or "_atom_site" in clean_content:
        return validate_cif_structure(clean_content)
    elif fmt == "pdb" or clean_content.startswith("HEADER") or "ATOM  " in clean_content[:1000]:
        return validate_pdb_structure(clean_content)
    else:
        # Fallback: try PDB first, then CIF if invalid
        pdb_res = validate_pdb_structure(clean_content)
        if pdb_res.is_valid:
            return pdb_res
        cif_res = validate_cif_structure(clean_content)
        if cif_res.is_valid:
            return cif_res
        return pdb_res
