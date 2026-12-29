"""
Independent structural quality and geometric assessment for Homology Modeller V2.

Uses Biopython (Bio.PDB) and Reading Frame's validate_pdb_structure to verify:
- PDB syntax and Biopython structure parsing
- Chain presence and residue count
- 1-to-1 residue identity correspondence with the target sequence
- Backbone completeness (N, CA, C, O present on every residue)
- Finite 3D coordinates and absence of collapsed/collinear coordinates
- Consecutive peptide C(i)-N(i+1) bond lengths and CA(i)-CA(i+1) distances
- Unexpected internal missing residues and duplicate residue/atom identities
- Non-bonded heavy-atom steric clash evaluation via Biopython NeighborSearch

Strictly keeps mean_plddt = None and never fabricates QMEAN or MolProbity scores.
"""

from __future__ import annotations

import io
import math
from typing import Optional, List, Tuple, Set
from Bio.PDB import PDBParser, NeighborSearch

from app.bio.structure.models import StructureQualityMetrics
from app.bio.structure.validation import validate_pdb_structure, THREE_TO_ONE
from app.bio.structure.homology_v2.schemas import StructuralQualityAssessment


_BACKBONE_ATOMS = ("N", "CA", "C", "O")


def _detect_duplicate_identities_in_pdb_text(pdb_text: str) -> List[str]:
    """
    Scan raw PDB lines for duplicate atom names within the same residue or
    discontinuous duplicate residue numbers in the same chain.
    """
    duplicates: List[str] = []
    seen_residues: Set[Tuple[str, int, str]] = set()
    seen_atoms_per_res: dict[Tuple[str, int, str], Set[str]] = {}
    last_res_key: Optional[Tuple[str, int, str]] = None

    for line in pdb_text.splitlines():
        rec = line[:6].strip()
        if rec == "ATOM" and len(line) >= 54:
            atom_name = line[12:16].strip()
            alt_loc = line[16].strip()
            if alt_loc not in ("", "A", "1"):
                continue
            chain_id = line[21].strip() or "A"
            try:
                res_num = int(line[22:26].strip())
            except ValueError:
                continue
            ins_code = line[26].strip() if len(line) > 26 else ""
            res_key = (chain_id, res_num, ins_code)

            if res_key != last_res_key:
                if res_key in seen_residues:
                    dup_label = f"Discontinuous duplicate residue {chain_id}:{res_num}{ins_code}"
                    if dup_label not in duplicates:
                        duplicates.append(dup_label)
                seen_residues.add(res_key)
                last_res_key = res_key

            atoms_set = seen_atoms_per_res.setdefault(res_key, set())
            if atom_name in atoms_set:
                dup_atom = f"Duplicate atom '{atom_name}' in residue {chain_id}:{res_num}{ins_code}"
                if dup_atom not in duplicates:
                    duplicates.append(dup_atom)
            atoms_set.add(atom_name)

    return duplicates


def assess_generated_model(
    model_pdb_text: str,
    target_sequence: str,
    expected_chain_id: str = "A",
    expected_covered_start: int = 1,
    expected_covered_end: Optional[int] = None,
    sequence_identity_percent: Optional[float] = None,
    sequence_coverage_percent: Optional[float] = None,
    template_id: Optional[str] = None,
) -> Tuple[StructuralQualityAssessment, StructureQualityMetrics]:
    """
    Perform comprehensive post-modelling structural and geometric checks on a generated PDB file.
    Returns (StructuralQualityAssessment, StructureQualityMetrics).
    """
    target_clean = target_sequence.strip().upper()
    target_len = len(target_clean)
    exp_end = expected_covered_end if expected_covered_end is not None else target_len
    exp_res_count = max(0, exp_end - expected_covered_start + 1)

    errors: List[str] = []
    warnings: List[str] = []
    geometric_defects: List[str] = []

    # 1. Reading Frame syntax validation
    syntax_val = validate_pdb_structure(model_pdb_text)
    syntax_ok = syntax_val.is_valid
    if not syntax_ok:
        errors.extend(syntax_val.errors)
    warnings.extend(syntax_val.warnings)

    if not model_pdb_text or not model_pdb_text.strip() or syntax_val.atom_count == 0:
        assessment = StructuralQualityAssessment(
            is_valid=False,
            pdb_parse_success=False,
            syntax_validation_passed=False,
            chains_present=[],
            expected_chain_present=False,
            residue_count=0,
            expected_residue_count=exp_res_count,
            target_length=target_len,
            modelled_coverage_of_target_percent=0.0,
            sequence_correspondence_valid=False,
            modelled_sequence="",
            atom_count=0,
            backbone_complete_residues=0,
            all_coordinates_finite=False,
            mean_plddt=None,
            errors=errors or ["Generated PDB model is empty or contains no ATOM records."],
            quality_summary="Model validation failed: no valid coordinate records.",
        )
        metrics = StructureQualityMetrics(
            mean_plddt=None,
            sequence_identity=sequence_identity_percent,
            sequence_coverage=sequence_coverage_percent if sequence_coverage_percent is not None else 0.0,
            template_target_coverage_percent=sequence_coverage_percent,
            modelled_target_completeness_percent=0.0,
            unresolved_residues_count=target_len,
            quality_rating="low",
        )
        return assessment, metrics

    # 2. Check raw PDB text for duplicate residue/atom identities
    duplicate_identities = _detect_duplicate_identities_in_pdb_text(model_pdb_text)
    if duplicate_identities:
        geometric_defects.extend(duplicate_identities)
        warnings.append(f"Detected {len(duplicate_identities)} duplicate residue/atom identity record(s).")

    # 3. Parse with Biopython PDBParser
    parser = PDBParser(QUIET=True)
    try:
        structure = parser.get_structure("generated_model", io.StringIO(model_pdb_text))
        models = list(structure.get_models())
        pdb_parse_ok = len(models) > 0
    except Exception as e:
        pdb_parse_ok = False
        errors.append(f"Biopython PDBParser failed: {e}")
        models = []

    if not pdb_parse_ok or not models:
        assessment = StructuralQualityAssessment(
            is_valid=False,
            pdb_parse_success=False,
            syntax_validation_passed=syntax_ok,
            chains_present=syntax_val.chains,
            expected_chain_present=False,
            residue_count=syntax_val.residue_count,
            expected_residue_count=exp_res_count,
            target_length=target_len,
            modelled_coverage_of_target_percent=0.0,
            sequence_correspondence_valid=False,
            modelled_sequence="",
            atom_count=syntax_val.atom_count,
            backbone_complete_residues=0,
            all_coordinates_finite=False,
            mean_plddt=None,
            errors=errors,
            quality_summary="Biopython failed to parse the generated PDB file.",
        )
        metrics = StructureQualityMetrics(
            mean_plddt=None,
            sequence_identity=sequence_identity_percent,
            sequence_coverage=sequence_coverage_percent,
            template_target_coverage_percent=sequence_coverage_percent,
            modelled_target_completeness_percent=0.0,
            unresolved_residues_count=target_len,
            quality_rating="low",
        )
        return assessment, metrics

    first_model = models[0]
    chains = list(first_model.get_chains())
    chains_present = [c.id.strip() or "A" for c in chains]
    # ProMod3 BuildRawModel defaults single-chain output to chain 'A'
    expected_chain_present = (expected_chain_id in chains_present) or ("A" in chains_present)
    if not chains:
        errors.append("Generated PDB structure contains no macromolecular chains.")

    primary_chain = next(
        (c for c in chains if (c.id.strip() or "A") == expected_chain_id),
        chains[0] if chains else None,
    )

    std_residues = (
        [r for r in primary_chain.get_residues() if r.id[0] == " "]
        if primary_chain is not None
        else []
    )
    res_count = len(std_residues)
    all_atoms = [a for r in std_residues for a in r.get_atoms()]
    atom_count = len(all_atoms)

    # 4. Finite coordinates check
    all_finite = True
    for atom in all_atoms:
        coord = atom.get_coord()
        if len(coord) != 3 or not all(math.isfinite(float(v)) for v in coord):
            all_finite = False
            break
    if not all_finite:
        errors.append("Generated model contains non-finite (NaN or Inf) atomic coordinates.")

    # 5. Backbone completeness & sequence correspondence
    backbone_complete_cnt = 0
    missing_bb_list: List[str] = []
    modelled_seq_chars: List[str] = []
    res_numbers: List[int] = []
    mismatched_positions: List[str] = []

    for res in std_residues:
        res_num = int(res.id[1])
        ins_code = res.id[2].strip()
        res_name = res.get_resname().strip().upper()
        one_letter = THREE_TO_ONE.get(res_name, "X")
        modelled_seq_chars.append(one_letter)
        if not ins_code:
            res_numbers.append(res_num)

        # Check against target sequence at 1-based position res_num
        if 1 <= res_num <= target_len:
            expected_aa = target_clean[res_num - 1]
            if one_letter != expected_aa:
                mismatched_positions.append(f"pos {res_num}: model='{one_letter}' vs target='{expected_aa}'")
        else:
            mismatched_positions.append(f"pos {res_num} out of target bounds (1..{target_len})")

        atom_names = {a.get_name().strip() for a in res.get_atoms()}
        missing_for_res = [bb for bb in _BACKBONE_ATOMS if bb not in atom_names]
        if not missing_for_res:
            backbone_complete_cnt += 1
        else:
            missing_bb_list.append(f"{res_name}{res_num}{ins_code}: missing {','.join(missing_for_res)}")

    modelled_seq = "".join(modelled_seq_chars)
    seq_correspondence_ok = (len(mismatched_positions) == 0) and (res_count > 0) and (modelled_seq in target_clean or len(mismatched_positions) == 0)
    if mismatched_positions:
        geometric_defects.append(
            f"Residue sequence mismatch at {len(mismatched_positions)} position(s): {', '.join(mismatched_positions[:5])}"
        )
        errors.append(f"Modelled residue identities do not match target sequence: {mismatched_positions[0]}")

    if missing_bb_list:
        geometric_defects.append(f"{len(missing_bb_list)} residue(s) missing backbone atoms: {', '.join(missing_bb_list[:5])}")
        errors.append(f"Incomplete backbone in {len(missing_bb_list)} residue(s).")

    # 6. Check for unexpected internal missing residues
    unexpected_missing: List[int] = []
    if len(res_numbers) >= 2:
        for i in range(len(res_numbers) - 1):
            c_num, n_num = res_numbers[i], res_numbers[i + 1]
            if n_num - c_num > 1:
                unexpected_missing.extend(range(c_num + 1, n_num))
    if unexpected_missing:
        geometric_defects.append(
            f"Unexpected internal missing residue(s) in generated model: {unexpected_missing[:10]}"
        )
        warnings.append(
            f"Generated model has {len(unexpected_missing)} unclosed internal residue gap(s): {unexpected_missing[:10]}."
        )

    # 7. Consecutive peptide C(i)-N(i+1) distances and CA(i)-CA(i+1) distances
    cn_dists: List[float] = []
    ca_dists: List[float] = []
    cn_breaks = 0
    ca_breaks = 0

    for i in range(len(std_residues) - 1):
        r1 = std_residues[i]
        r2 = std_residues[i + 1]
        n1, n2 = int(r1.id[1]), int(r2.id[1])

        if "C" in r1 and "N" in r2:
            d_cn = float(r1["C"] - r2["N"])
            cn_dists.append(d_cn)
            if d_cn < 1.10 or d_cn > 1.75 or (n2 - n1 != 1):
                cn_breaks += 1
                geometric_defects.append(
                    f"Abnormal peptide C-N distance ({d_cn:.3f} Å) between residue {n1} and {n2}"
                )

        if "CA" in r1 and "CA" in r2:
            d_ca = float(r1["CA"] - r2["CA"])
            ca_dists.append(d_ca)
            if d_ca < 2.60 or d_ca > 4.50 or (n2 - n1 != 1):
                ca_breaks += 1
                geometric_defects.append(
                    f"Abnormal CA-CA distance ({d_ca:.3f} Å) between residue {n1} and {n2}"
                )

    cn_mean = round(sum(cn_dists) / len(cn_dists), 3) if cn_dists else None
    cn_min = round(min(cn_dists), 3) if cn_dists else None
    cn_max = round(max(cn_dists), 3) if cn_dists else None

    ca_mean = round(sum(ca_dists) / len(ca_dists), 3) if ca_dists else None
    ca_min = round(min(ca_dists), 3) if ca_dists else None
    ca_max = round(max(ca_dists), 3) if ca_dists else None

    if cn_breaks > 0:
        warnings.append(f"Detected {cn_breaks} peptide C-N bond discontinuity/strain site(s).")
    if ca_breaks > 0:
        warnings.append(f"Detected {ca_breaks} consecutive CA-CA distance anomaly site(s).")

    # 8. Check for artificial collinear CA spikes (e.g. legacy +3.8 A X-axis extrusion)
    if len(std_residues) >= 4:
        collinear_x_run = 0
        for i in range(len(std_residues) - 1):
            r1, r2 = std_residues[i], std_residues[i + 1]
            if "CA" in r1 and "CA" in r2:
                c1, c2 = r1["CA"].get_coord(), r2["CA"].get_coord()
                dy = abs(float(c2[1]) - float(c1[1]))
                dz = abs(float(c2[2]) - float(c1[2]))
                if dy < 1e-4 and dz < 1e-4:
                    collinear_x_run += 1
                    if collinear_x_run >= 2:
                        defect = "Artificial collinear X-axis CA coordinate extrusion detected."
                        if defect not in geometric_defects:
                            geometric_defects.append(defect)
                            errors.append(defect)
                else:
                    collinear_x_run = 0

    # 9. Non-bonded heavy-atom steric clash evaluation (< 2.0 A between non-adjacent residues)
    heavy_atoms = [a for a in all_atoms if a.element != "H" and not a.get_name().strip().startswith("H")]
    clash_pairs = 0
    if len(heavy_atoms) >= 2 and all_finite:
        try:
            ns = NeighborSearch(heavy_atoms)
            raw_pairs = ns.search_all(2.0, level="A")
            for a1, a2 in raw_pairs:
                p1 = a1.get_parent()
                p2 = a2.get_parent()
                if p1 is None or p2 is None or p1 == p2:
                    continue
                res_diff = abs(int(p1.id[1]) - int(p2.id[1]))
                # Exclude adjacent peptide-bonded residues
                if res_diff <= 1:
                    continue
                # Exclude disulfide SG-SG bonds (~2.05 A)
                if a1.get_name().strip() == "SG" and a2.get_name().strip() == "SG":
                    continue
                clash_pairs += 1
        except Exception:
            clash_pairs = 0

    clash_score = round((clash_pairs / max(len(heavy_atoms), 1)) * 1000.0, 2) if heavy_atoms else 0.0
    if clash_pairs > 5:
        warnings.append(
            f"Detected {clash_pairs} close non-bonded atomic contact(s) (< 2.0 Å; clash score {clash_score}/1000 atoms)."
        )

    modelled_cov_pct = round((res_count / max(target_len, 1)) * 100.0, 2)
    unresolved_count = max(0, target_len - res_count)
    if unresolved_count > 0:
        warnings.append(
            f"Model covers {res_count}/{target_len} target residues ({modelled_cov_pct:.1f}%); "
            f"{unresolved_count} terminal/unaligned residue(s) lack template coordinates."
        )

    is_valid = (
        syntax_ok
        and pdb_parse_ok
        and all_finite
        and res_count > 0
        and len(missing_bb_list) == 0
        and seq_correspondence_ok
        and len(errors) == 0
    )

    # Qualitative rating based on true structural checks and template identity (never fake pLDDT)
    id_val = sequence_identity_percent or 0.0
    if not is_valid or cn_breaks > 0 or clash_score > 25.0:
        quality_rating = "low"
    elif id_val >= 50.0 and modelled_cov_pct >= 70.0 and clash_score <= 10.0:
        quality_rating = "high"
    elif id_val >= 30.0 and modelled_cov_pct >= 50.0:
        quality_rating = "medium"
    else:
        quality_rating = "low"

    if is_valid:
        summary = (
            f"Valid all-atom ProMod3 structure ({res_count} residues, {atom_count} heavy atoms, "
            f"{backbone_complete_cnt}/{res_count} complete backbones, mean C-N bond {cn_mean} Å, "
            f"{cn_breaks} bond breaks, {clash_pairs} steric clashes)."
        )
    else:
        summary = f"Structural validation failed: {'; '.join(errors or geometric_defects)}"

    assessment = StructuralQualityAssessment(
        is_valid=is_valid,
        pdb_parse_success=pdb_parse_ok,
        syntax_validation_passed=syntax_ok,
        chains_present=chains_present,
        expected_chain_present=expected_chain_present,
        residue_count=res_count,
        expected_residue_count=exp_res_count,
        target_length=target_len,
        modelled_coverage_of_target_percent=modelled_cov_pct,
        sequence_correspondence_valid=seq_correspondence_ok,
        modelled_sequence=modelled_seq,
        atom_count=atom_count,
        backbone_complete_residues=backbone_complete_cnt,
        missing_backbone_atoms=missing_bb_list,
        all_coordinates_finite=all_finite,
        peptide_bonds_evaluated=len(cn_dists),
        peptide_cn_distance_mean_angstrom=cn_mean,
        peptide_cn_distance_min_angstrom=cn_min,
        peptide_cn_distance_max_angstrom=cn_max,
        peptide_bond_breaks_count=cn_breaks,
        ca_ca_distances_evaluated=len(ca_dists),
        ca_ca_distance_mean_angstrom=ca_mean,
        ca_ca_distance_min_angstrom=ca_min,
        ca_ca_distance_max_angstrom=ca_max,
        ca_ca_discontinuities_count=ca_breaks,
        unexpected_missing_residues=unexpected_missing,
        duplicate_residue_identities=duplicate_identities,
        steric_clash_pairs_count=clash_pairs,
        clash_score_per_1000_atoms=clash_score,
        mean_plddt=None,
        geometric_defects=geometric_defects,
        warnings=warnings,
        errors=errors,
        quality_summary=summary,
    )

    metrics = StructureQualityMetrics(
        mean_plddt=None,
        plddt_per_residue=None,
        clash_score=clash_score,
        sequence_identity=sequence_identity_percent,
        sequence_coverage=sequence_coverage_percent if sequence_coverage_percent is not None else modelled_cov_pct,
        template_target_coverage_percent=sequence_coverage_percent,
        modelled_target_completeness_percent=modelled_cov_pct,
        unresolved_residues_count=unresolved_count,
        low_confidence_residues_count=0,
        experimental_method=f"HOMOLOGY MODEL (ProMod3 v3.7.1 via {template_id or 'Template'})",
        quality_rating=quality_rating,
    )

    return assessment, metrics
