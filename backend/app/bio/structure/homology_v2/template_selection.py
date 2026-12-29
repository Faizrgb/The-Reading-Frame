"""
Template retrieval, chain extraction, coordinate-sequence resolution, and BLOSUM62 alignment
evaluation for Homology Modeller V2.

Reuses RCSBAdapter and evaluate_homology_template while fixing global-alignment coverage
calculation, preserving author vs label chain mappings, stripping non-peptide HETATM records,
and verifying 1-to-1 correspondence between the aligned template sequence and coordinate-bearing
backbone residues required by ProMod3.
"""

from __future__ import annotations

import re
import logging
from typing import Optional, List, Dict, Tuple, Any
import httpx
from Bio.Align import substitution_matrices

from app.bio.structure.adapters import RCSBAdapter
from app.http_client import get_shared_http_client, rcsb_pdb_cache
from app.bio.structure.homology import (
    evaluate_homology_template,
    validate_and_configure_aligner,
    SUPPORTED_SUBSTITUTION_MATRICES,
    SUPPORTED_ALIGNMENT_MODES,
    SUPPORTED_TERMINAL_GAP_POLICIES,
)
from app.bio.structure.validation import validate_structure_content, THREE_TO_ONE
from app.bio.structure.homology_v2.promod3_engine import ProMod3Engine
from app.bio.structure.homology_v2.schemas import (
    AlignmentGapSegment,
    TemplatePreparationResult,
    TemplateAlignmentEvaluation,
    EvaluatedTemplateCandidateSummary,
)

logger = logging.getLogger(__name__)

_BLOSUM62 = substitution_matrices.load("BLOSUM62")
_PDB_ID_REGEX = re.compile(r"^[0-9][A-Za-z0-9]{3}$")
_CUSTOM_ID_REGEX = re.compile(r"^[A-Za-z0-9]{4}$")
_CHAIN_ID_REGEX = re.compile(r"^[A-Za-z0-9]{1,4}$")
_REQUIRED_BACKBONE_ATOMS = {"N", "CA", "C", "O"}


class TemplatePreparationError(ValueError):
    """Base error for invalid template parameters or malformed template coordinates."""


class InvalidPDBIdentifierError(TemplatePreparationError):
    """Raised when a PDB identifier fails format validation or contains unsafe characters."""


class TemplateNotFoundError(LookupError):
    """Raised when an RCSB PDB entry cannot be found."""


class TemplateChainNotFoundError(LookupError):
    """Raised when the requested chain is absent from the template structure."""


class IncompatibleAlignmentError(ValueError):
    """Raised when the target-template alignment is unsuitable or mismatched to template coordinates."""


def validate_pdb_id(pdb_id: Optional[str], allow_custom: bool = False) -> str:
    """
    Validate a 4-character PDB identifier.
    Rejects URLs, path traversal characters, and non-4-character codes.
    """
    if not pdb_id or not isinstance(pdb_id, str) or not pdb_id.strip():
        if allow_custom:
            return "CUST"
        raise InvalidPDBIdentifierError("A 4-character template PDB identifier is required.")

    clean = pdb_id.strip().upper()
    if any(ch in clean for ch in ("/", "\\", ".", ":", " ")):
        raise InvalidPDBIdentifierError(
            f"Invalid PDB identifier '{pdb_id}': external URLs and filesystem paths are forbidden."
        )

    if _PDB_ID_REGEX.match(clean):
        return clean
    if allow_custom and _CUSTOM_ID_REGEX.match(clean):
        return clean

    raise InvalidPDBIdentifierError(
        f"Invalid PDB identifier '{pdb_id}'. Expected a standard 4-character RCSB PDB code (e.g. '1UBQ')."
    )


def validate_chain_id(chain_id: Optional[str]) -> str:
    """Validate and normalize a macromolecular chain identifier."""
    if not chain_id or not str(chain_id).strip():
        return "A"
    clean = str(chain_id).strip()
    if not _CHAIN_ID_REGEX.match(clean):
        raise TemplatePreparationError(
            f"Invalid chain identifier '{chain_id}'. Expected 1-4 alphanumeric characters."
        )
    return clean


def _list_protein_chains_in_pdb(pdb_text: str) -> List[str]:
    """Return ordered unique chain IDs that contain polymer amino-acid ATOM/HETATM records."""
    chains: List[str] = []
    seen: set[str] = set()
    for line in pdb_text.splitlines():
        rec = line[:6].strip()
        if rec in ("ATOM", "HETATM") and len(line) >= 54:
            res_name = line[17:20].strip().upper()
            if rec == "HETATM" and res_name not in THREE_TO_ONE:
                continue
            c_id = line[21].strip() or "A"
            if c_id not in seen:
                seen.add(c_id)
                chains.append(c_id)
    return chains


def _filter_complete_backbone_chain_pdb(
    single_chain_pdb: str,
    auth_chain_id: str,
) -> Tuple[str, str, List[int], List[str], List[str], List[str]]:
    """
    Ensure every residue in the extracted single-chain PDB has complete backbone atoms (N, CA, C, O)
    and belongs to THREE_TO_ONE so that OpenStructure/ProMod3 (`peptide=True`) matches 1-to-1 with
    the extracted 1-letter coordinate sequence.

    Returns:
      (clean_pdb_text, coordinate_sequence, residue_numbers, skipped_incomplete_residues,
       non_standard_residues, warnings)
    """
    lines = single_chain_pdb.splitlines()
    header_lines: List[str] = []
    # Group lines by (res_num, ins_code) in order of appearance
    residue_order: List[Tuple[int, str, str]] = []
    residue_lines: Dict[Tuple[int, str], List[str]] = {}
    residue_atoms: Dict[Tuple[int, str], set[str]] = {}
    non_standard: set[str] = set()

    for line in lines:
        rec = line[:6].strip()
        if rec in ("HEADER", "TITLE", "REMARK", "EXPDTA", "COMPND"):
            header_lines.append(line)
        elif rec in ("ATOM", "HETATM") and len(line) >= 54:
            res_name = line[17:20].strip().upper()
            if res_name not in THREE_TO_ONE:
                continue
            if res_name not in {
                "ALA", "CYS", "ASP", "GLU", "PHE", "GLY", "HIS", "ILE", "LYS", "LEU",
                "MET", "ASN", "PRO", "GLN", "ARG", "SER", "THR", "VAL", "TRP", "TYR",
            }:
                non_standard.add(res_name)
            try:
                res_num = int(line[22:26].strip())
            except ValueError:
                continue
            ins_code = line[26].strip() if len(line) > 26 else ""
            atom_name = line[12:16].strip()
            key = (res_num, ins_code)
            if key not in residue_lines:
                residue_order.append((res_num, ins_code, res_name))
                residue_lines[key] = []
                residue_atoms[key] = set()
            # Avoid duplicate atom names within the same residue (e.g. from altLoc)
            if atom_name not in residue_atoms[key]:
                residue_atoms[key].add(atom_name)
                # Convert modified amino-acid HETATM (such as MSE) to ATOM if needed or keep line
                residue_lines[key].append(line)

    kept_lines: List[str] = list(header_lines)
    seq_chars: List[str] = []
    kept_res_nums: List[int] = []
    skipped_incomplete: List[str] = []
    warnings: List[str] = []

    for res_num, ins_code, res_name in residue_order:
        key = (res_num, ins_code)
        atoms_present = residue_atoms[key]
        if not _REQUIRED_BACKBONE_ATOMS.issubset(atoms_present):
            missing = sorted(_REQUIRED_BACKBONE_ATOMS - atoms_present)
            label = f"{res_name}{res_num}{ins_code} (missing {','.join(missing)})"
            skipped_incomplete.append(label)
            continue
        kept_lines.extend(residue_lines[key])
        seq_chars.append(THREE_TO_ONE[res_name])
        if not ins_code:
            kept_res_nums.append(res_num)

    if skipped_incomplete:
        warnings.append(
            f"Omitted {len(skipped_incomplete)} template residue(s) with incomplete backbone coordinates: "
            f"{', '.join(skipped_incomplete[:5])}."
        )

    kept_lines.append(f"TER   {len(kept_lines)+1:5d}      {auth_chain_id}")
    kept_lines.append("END")
    clean_pdb = "\n".join(kept_lines) + "\n"
    coord_seq = "".join(seq_chars)
    return clean_pdb, coord_seq, kept_res_nums, skipped_incomplete, sorted(non_standard), warnings


async def prepare_template_structure(
    template_pdb_id: Optional[str] = None,
    template_chain_id: Optional[str] = "A",
    template_pdb_text: Optional[str] = None,
    rcsb_adapter: Optional[RCSBAdapter] = None,
    client: Optional[httpx.AsyncClient] = None,
    engine: Optional[ProMod3Engine] = None,
) -> TemplatePreparationResult:
    """
    Validate template parameters, retrieve or accept PDB coordinates, resolve author/label chain IDs,
    extract the single requested chain, and compute missing-residue diagnostics.
    """
    has_raw_pdb = bool(template_pdb_text and template_pdb_text.strip())
    clean_pdb_id = validate_pdb_id(template_pdb_id, allow_custom=has_raw_pdb)
    req_chain = validate_chain_id(template_chain_id)

    rcsb = rcsb_adapter or RCSBAdapter()
    pm_engine = engine or ProMod3Engine()

    title = f"PDB Template {clean_pdb_id}"
    organism: Optional[str] = None
    experimental_method = "USER SUPPLIED COORDINATES" if has_raw_pdb and not template_pdb_id else "EXPERIMENTAL"
    resolution_angstrom: Optional[float] = None
    resolved_label_chain_id: Optional[str] = None
    entity_id: Optional[str] = None
    entity_description: Optional[str] = None
    warnings: List[str] = []

    async def _fetch_from_rcsb(c: httpx.AsyncClient) -> str:
        nonlocal title, organism, experimental_method, resolution_angstrom
        # Official RCSB HTTPS coordinate download endpoint only
        pdb_url = f"{rcsb.download_base}/{clean_pdb_id}.pdb"
        try:
            resp = await c.get(pdb_url, timeout=rcsb.timeout)
        except Exception as e:
            raise TemplatePreparationError(f"Failed to download template '{clean_pdb_id}' from RCSB PDB: {e}") from e

        if resp.status_code == 404:
            raise TemplateNotFoundError(f"Template PDB entry '{clean_pdb_id}' was not found in RCSB PDB.")
        if resp.status_code != 200 or not resp.text.strip():
            raise TemplatePreparationError(
                f"RCSB PDB coordinate download returned HTTP {resp.status_code} for '{clean_pdb_id}'."
            )

        # Fetch entry metadata if available
        entry_hit = await rcsb.get_entry(clean_pdb_id, client=c)
        if entry_hit:
            title = entry_hit.title or title
            organism = entry_hit.organism
            if entry_hit.quality_metrics:
                experimental_method = entry_hit.quality_metrics.experimental_method or experimental_method
                resolution_angstrom = entry_hit.quality_metrics.resolution_angstrom

        return resp.text

    async def _resolve_label_to_author_chain(c: httpx.AsyncClient, candidate_label_id: str) -> Optional[str]:
        """Query RCSB polymer_entity_instance to resolve a label_asym_id to its auth_asym_id."""
        nonlocal resolved_label_chain_id, entity_id, entity_description, organism
        inst_url = f"{rcsb.polymer_instance_url}/{clean_pdb_id}/{candidate_label_id}"
        inst_data = await rcsb._get_json(c, inst_url)
        if not isinstance(inst_data, dict):
            return None
        ids = inst_data.get("rcsb_polymer_entity_instance_container_identifiers") or {}
        auth_id = ids.get("auth_asym_id")
        ent_id = ids.get("entity_id")
        if auth_id:
            resolved_label_chain_id = str(ids.get("asym_id") or candidate_label_id)
            if ent_id:
                entity_id = str(ent_id)
                ent_data = await rcsb._get_json(c, f"{rcsb.polymer_entity_url}/{clean_pdb_id}/{entity_id}")
                if isinstance(ent_data, dict):
                    entity_description = (ent_data.get("rcsb_polymer_entity") or {}).get("pdbx_description")
                    orgs = ent_data.get("rcsb_entity_source_organism") or []
                    if orgs and isinstance(orgs[0], dict) and not organism:
                        organism = orgs[0].get("scientific_name")
            return str(auth_id)
        return None

    if has_raw_pdb:
        raw_pdb = template_pdb_text.strip() + "\n"  # type: ignore[union-attr]
    else:
        if client:
            raw_pdb = await _fetch_from_rcsb(client)
        else:
            cached_pdb = rcsb_pdb_cache.get(clean_pdb_id)
            if cached_pdb is not None:
                raw_pdb = cached_pdb
            else:
                c = await get_shared_http_client()
                raw_pdb = await _fetch_from_rcsb(c)
                rcsb_pdb_cache.set(clean_pdb_id, raw_pdb)

    # Validate raw PDB syntax before chain extraction
    raw_val = validate_structure_content(raw_pdb, format_hint="pdb")
    if not raw_val.is_valid:
        raise TemplatePreparationError(
            f"Template PDB coordinate file is invalid: {'; '.join(raw_val.errors)}"
        )

    available_chains = _list_protein_chains_in_pdb(raw_pdb)
    if not available_chains:
        raise TemplatePreparationError("Template PDB contains no valid protein amino acid chains.")

    resolved_auth_chain = req_chain
    if resolved_auth_chain not in available_chains:
        # Check if raw PDB has unlabelled blank chain in single-chain file
        raw_has_blank = any(
            line[:6].strip() == "ATOM" and len(line) >= 54 and line[21].strip() == ""
            for line in raw_pdb.splitlines()
        )
        if raw_has_blank and len(available_chains) == 1:
            resolved_auth_chain = req_chain
        elif _PDB_ID_REGEX.match(clean_pdb_id):
            # Attempt RCSB label_asym_id -> auth_asym_id resolution
            if client:
                mapped_auth = await _resolve_label_to_author_chain(client, req_chain)
            else:
                c = await get_shared_http_client()
                mapped_auth = await _resolve_label_to_author_chain(c, req_chain)
            if mapped_auth and mapped_auth in available_chains:
                warnings.append(
                    f"Resolved mmCIF label chain '{req_chain}' to author chain '{mapped_auth}' in PDB '{clean_pdb_id}'."
                )
                resolved_auth_chain = mapped_auth
            else:
                raise TemplateChainNotFoundError(
                    f"Requested chain '{req_chain}' was not found in template '{clean_pdb_id}'. "
                    f"Available protein chains: {', '.join(available_chains)}."
                )
        else:
            raise TemplateChainNotFoundError(
                f"Requested chain '{req_chain}' was not found in template '{clean_pdb_id}'. "
                f"Available protein chains: {', '.join(available_chains)}."
            )

    # Extract single chain using hardened ProMod3Engine helper
    try:
        single_chain_raw = pm_engine._extract_chain_pdb(raw_pdb, resolved_auth_chain)
    except ValueError as e:
        raise TemplateChainNotFoundError(str(e)) from e

    # Filter to complete-backbone residues so coordinate sequence matches ProMod3 1-to-1
    (
        clean_chain_pdb,
        coord_seq,
        kept_res_nums,
        skipped_incomplete,
        non_standard,
        filter_warnings,
    ) = _filter_complete_backbone_chain_pdb(single_chain_raw, resolved_auth_chain)
    warnings.extend(filter_warnings)

    min_res = 1 if has_raw_pdb else 3
    if not coord_seq or len(coord_seq) < min_res:
        raise TemplatePreparationError(
            f"Extracted chain '{resolved_auth_chain}' contains fewer than {min_res} complete-backbone amino acid residue(s)."
        )

    # Detect internal missing residue numbers
    first_res = kept_res_nums[0] if kept_res_nums else None
    last_res = kept_res_nums[-1] if kept_res_nums else None
    missing_nums: List[int] = []
    internal_gaps: List[str] = []

    for i in range(len(kept_res_nums) - 1):
        curr_n = kept_res_nums[i]
        next_n = kept_res_nums[i + 1]
        if next_n - curr_n > 1:
            gap_range = list(range(curr_n + 1, next_n))
            missing_nums.extend(gap_range)
            if len(gap_range) == 1:
                internal_gaps.append(str(gap_range[0]))
            else:
                internal_gaps.append(f"{gap_range[0]}-{gap_range[-1]}")

    if internal_gaps:
        warnings.append(
            f"Template chain '{resolved_auth_chain}' has {len(missing_nums)} unobserved internal residue(s) "
            f"at PDB numbering position(s): {', '.join(internal_gaps)}."
        )

    if non_standard:
        warnings.append(
            f"Template chain '{resolved_auth_chain}' contains modified residue(s): {', '.join(non_standard)}."
        )

    return TemplatePreparationResult(
        pdb_id=clean_pdb_id,
        requested_chain_id=req_chain,
        resolved_auth_chain_id=resolved_auth_chain,
        resolved_label_chain_id=resolved_label_chain_id,
        entity_id=entity_id,
        entity_description=entity_description,
        title=title,
        organism=organism,
        experimental_method=experimental_method,
        resolution_angstrom=resolution_angstrom,
        available_chains=available_chains,
        coordinate_sequence=coord_seq,
        coordinate_residue_count=len(coord_seq),
        first_residue_number=first_res,
        last_residue_number=last_res,
        missing_residue_numbers=missing_nums,
        unobserved_internal_gaps=internal_gaps,
        unobserved_residue_count=len(missing_nums),
        incomplete_backbone_residues_skipped=skipped_incomplete,
        non_standard_residues=non_standard,
        extracted_chain_pdb_text=clean_chain_pdb,
        warnings=warnings,
    )


def evaluate_template_alignment(
    target_sequence: str,
    template_prep: TemplatePreparationResult,
    substitution_matrix: str = "BLOSUM62",
    alignment_mode: str = "global",
    free_terminal_gaps: Optional[str] = None,
    gap_open_penalty: float = -10.0,
    gap_extend_penalty: float = -0.5,
) -> TemplateAlignmentEvaluation:
    """
    Align target sequence against the coordinate-bearing template chain sequence using the
    configured substitution matrix ('BLOSUM45', 'BLOSUM62', 'BLOSUM80', or 'PAM250') and
    alignment mode ('global' or 'semi_global' with directional terminal gap handling),
    compute true aligned target/template coverage, gap distribution, and verify 1-to-1
    coordinate correspondence.
    """
    template_id = f"{template_prep.pdb_id}_{template_prep.resolved_auth_chain_id}"
    coord_seq = template_prep.coordinate_sequence

    (
        _,
        matrix_obj,
        clean_matrix,
        clean_mode,
        resolved_terminal_policy,
        open_score,
        extend_score,
    ) = validate_and_configure_aligner(
        target_sequence=target_sequence,
        template_sequence=coord_seq,
        substitution_matrix=substitution_matrix,
        alignment_mode=alignment_mode,
        free_terminal_gaps=free_terminal_gaps,
        gap_open_penalty=gap_open_penalty,
        gap_extend_penalty=gap_extend_penalty,
    )

    base_cand = evaluate_homology_template(
        target_sequence=target_sequence,
        template_sequence=coord_seq,
        template_id=template_id,
        pdb_id=template_prep.pdb_id,
        chain_id=template_prep.resolved_auth_chain_id,
        title=template_prep.title,
        organism=template_prep.organism,
        experimental_method=template_prep.experimental_method,
        resolution_angstrom=template_prep.resolution_angstrom,
        substitution_matrix=clean_matrix,
        alignment_mode=clean_mode,
        free_terminal_gaps=resolved_terminal_policy if clean_mode == "semi_global" else "none",
        gap_open_penalty=open_score,
        gap_extend_penalty=extend_score,
    )

    aln_target = base_cand.aligned_target_sequence
    aln_template = base_cand.aligned_template_sequence
    match_line = base_cand.alignment_match_line
    aln_len = len(aln_target)

    # Calculate true aligned pairs, identity, similarity, and gap distribution
    aligned_pairs = 0
    identical_cnt = 0
    similar_cnt = 0
    gap_cnt = 0
    ins_cnt = 0
    del_cnt = 0

    t_pos = 0
    m_pos = 0
    first_t_aligned: Optional[int] = None
    last_t_aligned: Optional[int] = None
    first_m_aligned: Optional[int] = None
    last_m_aligned: Optional[int] = None

    gap_segments: List[AlignmentGapSegment] = []
    cur_gap_type: Optional[str] = None
    cur_gap_start = 0
    cur_gap_t_pos = 0
    cur_gap_m_pos = 0

    for col_idx, (t_char, m_char) in enumerate(zip(aln_target, aln_template), start=1):
        if t_char != "-":
            t_pos += 1
        if m_char != "-":
            m_pos += 1

        if t_char != "-" and m_char != "-":
            if cur_gap_type is not None:
                is_term = (cur_gap_start == 1) or ((col_idx - 1) == aln_len)
                gap_segments.append(
                    AlignmentGapSegment(
                        gap_type=cur_gap_type,
                        alignment_start_1based=cur_gap_start,
                        alignment_end_1based=col_idx - 1,
                        length=col_idx - cur_gap_start,
                        target_position_1based=cur_gap_t_pos,
                        template_position_1based=cur_gap_m_pos,
                        is_terminal=is_term,
                    )
                )
                cur_gap_type = None

            aligned_pairs += 1
            if first_t_aligned is None:
                first_t_aligned = t_pos
            last_t_aligned = t_pos
            if first_m_aligned is None:
                first_m_aligned = m_pos
            last_m_aligned = m_pos

            if t_char == m_char:
                identical_cnt += 1
                similar_cnt += 1
            else:
                try:
                    if matrix_obj[t_char, m_char] > 0:
                        similar_cnt += 1
                except (KeyError, IndexError):
                    pass
        else:
            gap_cnt += 1
            this_gap_type = "insertion_in_target" if m_char == "-" else "deletion_in_target"
            if this_gap_type == "insertion_in_target":
                ins_cnt += 1
            else:
                del_cnt += 1

            if cur_gap_type == this_gap_type:
                pass
            else:
                if cur_gap_type is not None:
                    is_term = (cur_gap_start == 1) or ((col_idx - 1) == aln_len)
                    gap_segments.append(
                        AlignmentGapSegment(
                            gap_type=cur_gap_type,
                            alignment_start_1based=cur_gap_start,
                            alignment_end_1based=col_idx - 1,
                            length=col_idx - cur_gap_start,
                            target_position_1based=cur_gap_t_pos,
                            template_position_1based=cur_gap_m_pos,
                            is_terminal=is_term,
                        )
                    )
                cur_gap_type = this_gap_type
                cur_gap_start = col_idx
                cur_gap_t_pos = max(1, t_pos)
                cur_gap_m_pos = max(1, m_pos)

    if cur_gap_type is not None:
        is_term = (cur_gap_start == 1) or (aln_len >= cur_gap_start)
        gap_segments.append(
            AlignmentGapSegment(
                gap_type=cur_gap_type,
                alignment_start_1based=cur_gap_start,
                alignment_end_1based=aln_len,
                length=aln_len - cur_gap_start + 1,
                target_position_1based=cur_gap_t_pos,
                template_position_1based=cur_gap_m_pos,
                is_terminal=is_term,
            )
        )

    target_len = len(target_sequence)
    template_len = len(coord_seq)

    # True coverage of target and template sequences from actual residue-to-residue aligned columns
    target_cov_pct = round((aligned_pairs / max(target_len, 1)) * 100.0, 2)
    template_cov_pct = round((aligned_pairs / max(template_len, 1)) * 100.0, 2)
    global_id_pct = round((identical_cnt / max(aln_len, 1)) * 100.0, 2)
    aligned_id_pct = round((identical_cnt / max(aligned_pairs, 1)) * 100.0, 2)
    global_sim_pct = round((similar_cnt / max(aln_len, 1)) * 100.0, 2)
    aligned_sim_pct = round((similar_cnt / max(aligned_pairs, 1)) * 100.0, 2)

    # Composite template suitability score (0-100): matrix-independent normalized percentages
    # In semi_global mode, terminal overhangs are already reflected in target_cov_pct, so use aligned identity/similarity
    id_for_score = aligned_id_pct if clean_mode == "semi_global" else global_id_pct
    sim_for_score = aligned_sim_pct if clean_mode == "semi_global" else global_sim_pct
    base_score = (0.50 * id_for_score) + (0.25 * sim_for_score) + (0.25 * target_cov_pct)
    if template_prep.resolution_angstrom is not None and template_prep.resolution_angstrom > 0:
        if template_prep.resolution_angstrom <= 2.0:
            base_score = min(100.0, base_score + 2.0)
        elif template_prep.resolution_angstrom >= 3.5:
            base_score = max(0.0, base_score - 3.0)
    composite_score = round(max(0.0, min(100.0, base_score)), 2)

    t_start = first_t_aligned if first_t_aligned is not None else 1
    t_end = last_t_aligned if last_t_aligned is not None else target_len
    m_start = first_m_aligned if first_m_aligned is not None else 1
    m_end = last_m_aligned if last_m_aligned is not None else template_len

    # Update candidate with corrected coverage and aligned boundaries
    updated_candidate = base_cand.model_copy(
        update={
            "sequence_identity_percent": global_id_pct,
            "sequence_similarity_percent": global_sim_pct,
            "sequence_coverage_percent": target_cov_pct,
            "target_start": t_start,
            "target_end": t_end,
            "template_start": m_start,
            "template_end": m_end,
            "composite_template_score": composite_score,
        }
    )

    # Verify 1-to-1 coordinate sequence correspondence
    ungapped_aln_tpl = aln_template.replace("-", "")
    ungapped_aln_trg = aln_target.replace("-", "")
    correspondence_ok = (
        len(aln_target) == len(aln_template)
        and ungapped_aln_tpl == coord_seq
        and ungapped_aln_trg == target_sequence
    )

    warnings: List[str] = []
    is_suitable = True
    suitability_reason = "Alignment meets structural correspondence and coverage criteria for ProMod3."

    min_aligned_required = min(3, target_len, template_len)
    if not correspondence_ok:
        is_suitable = False
        suitability_reason = (
            "Aligned template sequence does not match the coordinate-bearing sequence of the template chain."
        )
    elif aligned_pairs < min_aligned_required or aligned_pairs == 0:
        is_suitable = False
        suitability_reason = (
            f"Alignment contains only {aligned_pairs} aligned residue pair(s); at least {min_aligned_required} aligned residues are required."
        )
    elif identical_cnt == 0:
        is_suitable = False
        suitability_reason = "Alignment has 0 identical residues between target and template."
    elif target_cov_pct < 10.0:
        is_suitable = False
        suitability_reason = (
            f"Template covers only {target_cov_pct:.1f}% of the target sequence (< 10% minimum threshold)."
        )
    else:
        effective_id_for_warning = aligned_id_pct if clean_mode == "semi_global" else global_id_pct
        if effective_id_for_warning < 25.0:
            warnings.append(
                f"Low sequence identity ({effective_id_for_warning:.1f}%, twilight zone): "
                "loop conformations and side-chain orientations carry elevated uncertainty."
            )
        if target_cov_pct < 70.0:
            warnings.append(
                f"Partial template coverage ({target_cov_pct:.1f}% of target residues aligned); "
                "unaligned terminal regions may be omitted by ProMod3 default pipeline."
            )
        internal_indels = [g for g in gap_segments if not g.is_terminal and g.length >= 12]
        if internal_indels:
            warnings.append(
                f"Alignment contains {len(internal_indels)} long internal indel loop(s) (>= 12 residues) "
                "requiring Monte Carlo loop reconstruction."
            )

    return TemplateAlignmentEvaluation(
        template_id=template_id,
        pdb_id=template_prep.pdb_id,
        chain_id=template_prep.resolved_auth_chain_id,
        label_chain_id=template_prep.resolved_label_chain_id,
        title=template_prep.title,
        organism=template_prep.organism,
        experimental_method=template_prep.experimental_method,
        resolution_angstrom=template_prep.resolution_angstrom,
        substitution_matrix=clean_matrix,
        alignment_mode=clean_mode,
        free_terminal_gaps=resolved_terminal_policy,
        gap_open_penalty=open_score,
        gap_extend_penalty=extend_score,
        target_length=target_len,
        template_coordinate_length=template_len,
        alignment_length=aln_len,
        aligned_residue_pairs=aligned_pairs,
        identical_residues=identical_cnt,
        similar_residues=similar_cnt,
        sequence_identity_percent=global_id_pct,
        global_identity_percent=global_id_pct,
        aligned_identity_percent=aligned_id_pct,
        sequence_similarity_percent=global_sim_pct,
        aligned_similarity_percent=aligned_sim_pct,
        target_coverage_percent=target_cov_pct,
        template_coverage_percent=template_cov_pct,
        alignment_score=base_cand.alignment_score,
        gap_count=gap_cnt,
        gap_segments_count=len(gap_segments),
        target_insertion_residues=ins_cnt,
        target_deletion_residues=del_cnt,
        gap_distribution=gap_segments,
        aligned_target_sequence=aln_target,
        aligned_template_sequence=aln_template,
        alignment_match_line=match_line,
        target_start=t_start,
        target_end=t_end,
        template_start=m_start,
        template_end=m_end,
        composite_template_score=composite_score,
        coordinate_correspondence_verified=correspondence_ok,
        is_suitable=is_suitable,
        suitability_reason=suitability_reason,
        candidate=updated_candidate,
        warnings=warnings,
    )


def build_evaluated_candidate_summary(
    template_prep: TemplatePreparationResult,
    alignment_eval: TemplateAlignmentEvaluation,
    rank: int = 1,
    selected: bool = True,
) -> EvaluatedTemplateCandidateSummary:
    """Create a structured summary of an evaluated template candidate for reporting."""
    return EvaluatedTemplateCandidateSummary(
        template_id=alignment_eval.template_id,
        pdb_id=template_prep.pdb_id,
        chain_id=template_prep.resolved_auth_chain_id,
        label_chain_id=template_prep.resolved_label_chain_id,
        title=template_prep.title,
        organism=template_prep.organism,
        experimental_method=template_prep.experimental_method,
        resolution_angstrom=template_prep.resolution_angstrom,
        unobserved_residue_count=template_prep.unobserved_residue_count,
        substitution_matrix=alignment_eval.substitution_matrix,
        alignment_mode=alignment_eval.alignment_mode,
        free_terminal_gaps=alignment_eval.free_terminal_gaps,
        global_identity_percent=alignment_eval.global_identity_percent,
        aligned_identity_percent=alignment_eval.aligned_identity_percent,
        sequence_similarity_percent=alignment_eval.sequence_similarity_percent,
        target_coverage_percent=alignment_eval.target_coverage_percent,
        template_coverage_percent=alignment_eval.template_coverage_percent,
        composite_template_score=alignment_eval.composite_template_score,
        is_suitable=alignment_eval.is_suitable,
        suitability_reason=alignment_eval.suitability_reason,
        rank=rank,
        selected=selected,
    )


async def select_best_template_from_rcsb(
    target_sequence: str,
    rcsb_adapter: Optional[RCSBAdapter] = None,
    client: Optional[httpx.AsyncClient] = None,
    engine: Optional[ProMod3Engine] = None,
    max_candidates: int = 5,
    substitution_matrix: str = "BLOSUM62",
    alignment_mode: str = "global",
    free_terminal_gaps: Optional[str] = None,
    gap_open_penalty: float = -10.0,
    gap_extend_penalty: float = -0.5,
) -> Tuple[
    TemplatePreparationResult,
    TemplateAlignmentEvaluation,
    List[EvaluatedTemplateCandidateSummary],
    str,
]:
    """
    Search RCSB PDB by target sequence, retrieve and prepare up to `max_candidates` template
    chains, evaluate each candidate using the configured alignment settings, rank candidates
    transparently without comparing raw scores across different substitution matrices, and
    select the best suitable template.
    """
    if isinstance(max_candidates, bool) or not isinstance(max_candidates, int) or max_candidates < 1 or max_candidates > 25:
        raise ValueError("max_template_candidates must be an integer between 1 and 25.")

    # Pre-validate alignment parameters upfront
    validate_and_configure_aligner(
        target_sequence=target_sequence,
        template_sequence=target_sequence,
        substitution_matrix=substitution_matrix,
        alignment_mode=alignment_mode,
        free_terminal_gaps=free_terminal_gaps,
        gap_open_penalty=gap_open_penalty,
        gap_extend_penalty=gap_extend_penalty,
    )

    rcsb = rcsb_adapter or RCSBAdapter()
    pm_engine = engine or ProMod3Engine()

    async def _run_selection(c: httpx.AsyncClient):
        hits = await rcsb.search_by_sequence(
            target_sequence,
            max_results=max_candidates,
            client=c,
        )
        if not hits:
            raise TemplateNotFoundError(
                "Automatic template search found no homologous experimental structures in RCSB PDB for the target sequence."
            )

        evaluated_entries: List[
            Tuple[Optional[TemplatePreparationResult], Optional[TemplateAlignmentEvaluation], EvaluatedTemplateCandidateSummary]
        ] = []
        seen_keys: set[Tuple[str, str]] = set()

        for hit in hits[:max_candidates]:
            raw_pdb = (hit.structure_id or "").strip().upper()
            if not raw_pdb:
                continue
            pref_chain = (
                hit.auth_chain_id
                or hit.chain_id
                or hit.label_chain_id
                or "A"
            )
            dedup_key = (raw_pdb, pref_chain)
            if dedup_key in seen_keys:
                continue
            seen_keys.add(dedup_key)

            try:
                prep = await prepare_template_structure(
                    template_pdb_id=raw_pdb,
                    template_chain_id=pref_chain,
                    rcsb_adapter=rcsb,
                    client=c,
                    engine=pm_engine,
                )
                aln_eval = evaluate_template_alignment(
                    target_sequence=target_sequence,
                    template_prep=prep,
                    substitution_matrix=substitution_matrix,
                    alignment_mode=alignment_mode,
                    free_terminal_gaps=free_terminal_gaps,
                    gap_open_penalty=gap_open_penalty,
                    gap_extend_penalty=gap_extend_penalty,
                )
                summary = build_evaluated_candidate_summary(
                    template_prep=prep,
                    alignment_eval=aln_eval,
                    rank=1,
                    selected=False,
                )
                evaluated_entries.append((prep, aln_eval, summary))
            except (TemplatePreparationError, TemplateNotFoundError, TemplateChainNotFoundError) as prep_err:
                res_val = hit.quality_metrics.resolution_angstrom if hit.quality_metrics else None
                exp_method = (
                    (hit.quality_metrics.experimental_method if hit.quality_metrics else None)
                    or "EXPERIMENTAL"
                )
                failed_summary = EvaluatedTemplateCandidateSummary(
                    template_id=f"{raw_pdb}_{pref_chain}",
                    pdb_id=raw_pdb,
                    chain_id=pref_chain,
                    label_chain_id=hit.label_chain_id,
                    title=hit.title or f"PDB Entry {raw_pdb}",
                    organism=hit.organism,
                    experimental_method=exp_method,
                    resolution_angstrom=res_val,
                    unobserved_residue_count=0,
                    substitution_matrix=substitution_matrix.strip().upper(),
                    alignment_mode=alignment_mode.strip().lower(),
                    free_terminal_gaps=str(free_terminal_gaps or ("none" if alignment_mode.strip().lower() == "global" else "target")),
                    global_identity_percent=0.0,
                    aligned_identity_percent=0.0,
                    sequence_similarity_percent=0.0,
                    target_coverage_percent=0.0,
                    template_coverage_percent=0.0,
                    composite_template_score=0.0,
                    is_suitable=False,
                    suitability_reason=f"Template coordinate preparation failed: {prep_err}",
                    rank=1,
                    selected=False,
                )
                evaluated_entries.append((None, None, failed_summary))

        if not evaluated_entries:
            raise TemplateNotFoundError(
                "Automatic template search did not yield any valid PDB entries to evaluate."
            )

        # Rank transparently: suitable candidates first, then by composite score, target coverage,
        # aligned identity, fewer unobserved internal residues, and better (lower) resolution.
        def _sort_key(item: Tuple[Optional[TemplatePreparationResult], Optional[TemplateAlignmentEvaluation], EvaluatedTemplateCandidateSummary]):
            s = item[2]
            res_penalty = s.resolution_angstrom if (s.resolution_angstrom is not None and s.resolution_angstrom > 0) else 99.0
            return (
                1 if s.is_suitable else 0,
                s.composite_template_score,
                s.target_coverage_percent,
                s.aligned_identity_percent,
                s.global_identity_percent,
                -s.unobserved_residue_count,
                -res_penalty,
            )

        evaluated_entries.sort(key=_sort_key, reverse=True)

        ranked_summaries: List[EvaluatedTemplateCandidateSummary] = []
        for idx, (_, _, summary) in enumerate(evaluated_entries, start=1):
            ranked_summaries.append(
                summary.model_copy(
                    update={
                        "rank": idx,
                        "selected": (idx == 1 and summary.is_suitable),
                    }
                )
            )

        best_prep, best_eval, _ = evaluated_entries[0]
        best_summary = ranked_summaries[0]

        if not best_summary.is_suitable or best_prep is None or best_eval is None:
            rejection_details = "; ".join(
                f"{s.template_id}: {s.suitability_reason}" for s in ranked_summaries
            )
            raise IncompatibleAlignmentError(
                f"Automatic template selection evaluated {len(ranked_summaries)} RCSB candidate(s), "
                f"but none met minimum suitability criteria ({rejection_details})."
            )

        suitable_count = sum(1 for s in ranked_summaries if s.is_suitable)
        res_text = f"{best_summary.resolution_angstrom:.2f} Å" if best_summary.resolution_angstrom else "N/A"
        selection_reason = (
            f"Automatically selected {best_summary.template_id} (rank 1 of {len(ranked_summaries)} evaluated, "
            f"{suitable_count} suitable): composite score {best_summary.composite_template_score:.2f}, "
            f"{best_summary.global_identity_percent:.1f}% global identity "
            f"({best_summary.aligned_identity_percent:.1f}% aligned identity), "
            f"{best_summary.target_coverage_percent:.1f}% target coverage, "
            f"resolution {res_text}, {best_summary.unobserved_residue_count} unobserved internal residue(s)."
        )

        return best_prep, best_eval, ranked_summaries, selection_reason

    if client:
        return await _run_selection(client)
    c = await get_shared_http_client()
    return await _run_selection(c)
