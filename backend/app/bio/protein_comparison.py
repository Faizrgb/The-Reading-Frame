"""
Pairwise Protein Physicochemical and Sequence Comparison.

Provides quantitative, side-by-side comparative analysis of two protein sequences:
- Scalar physicochemical properties (MW, pI, instability, GRAVY, aliphatic index, charge, extinction coefficient, complexity)
- Delta metrics: absolute difference, symmetric percentage difference, relative change
- Compositional delta vectors (20 amino acids & 12 biochemical groups)
- Euclidean compositional divergence
- Multi-scale hydropathy comparison across 4 standard scales
- Amphipathic hydrophobic moment comparison
- Global pairwise alignment metrics (sequence identity vs sequence similarity)
- Strict scientific disclaimers regarding homology and functional inference
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache
from typing import Optional

from Bio.Align import PairwiseAligner, substitution_matrices

from app.bio.protein import (
    STANDARD_AMINO_ACIDS,
    validate_protein_sequence,
    compute_protein_properties,
    compute_advanced_protein_properties,
)


@lru_cache(maxsize=4)
def _load_substitution_matrix(name: str):
    return substitution_matrices.load(name)


@dataclass
class ScalarComparison:
    """Comparison of a single scalar property between Protein A and Protein B."""
    name: str
    property_key: str
    unit: Optional[str]
    value_a: float | int
    value_b: float | int
    delta: float                       # value_b - value_a
    abs_delta: float                   # |value_a - value_b|
    percent_difference: Optional[float] # Symmetric percent difference (|a-b| / mean(|a|, |b|) * 100)
    relative_change_percent: Optional[float] # ((b - a) / |a|) * 100 if a != 0
    interpretation_note: str


@dataclass
class AminoAcidDelta:
    """Per-amino-acid count and percentage comparison."""
    amino_acid: str
    count_a: int
    count_b: int
    count_delta: int           # count_b - count_a
    percent_a: float
    percent_b: float
    percent_delta: float       # percent_b - percent_a


@dataclass
class GroupedCompositionDelta:
    """Comparison of a 12-group biochemical residue category."""
    group_key: str
    name: str
    description: str
    residues: list[str]
    count_a: int
    count_b: int
    count_delta: int
    percent_a: float
    percent_b: float
    percent_delta: float


@dataclass
class HydropathyScaleComparison:
    """Comparative summary of a specific hydropathy scale between A and B."""
    scale_name: str
    scale_property: str
    direction: str
    unit: str
    citation: str
    mean_a: float
    mean_b: float
    mean_delta: float
    mean_percent_diff: Optional[float]
    min_a: float
    min_b: float
    max_a: float
    max_b: float
    std_dev_a: float
    std_dev_b: float
    hydrophobic_fraction_a: float
    hydrophobic_fraction_b: float
    hydrophobic_fraction_delta: float


@dataclass
class HydrophobicMomentComparison:
    """Comparative amphipathicity moment for a specific structural periodicity."""
    structural_context: str
    window_size: int
    angular_periodicity_deg: float
    mean_moment_a: float
    mean_moment_b: float
    mean_moment_delta: float
    max_moment_a: float
    max_moment_b: float
    max_moment_delta: float
    max_moment_pos_a: int
    max_moment_pos_b: int


@dataclass
class SequenceAlignmentResult:
    """Pairwise sequence alignment and identity vs similarity metrics."""
    alignment_type: str
    alignment_length: int
    identical_count: int
    identity_percent: float
    similar_count: int
    similarity_percent: float
    gap_count: int
    gap_percent: float
    alignment_score: float
    aligned_sequence_a: str
    aligned_sequence_b: str
    alignment_match_line: str
    disclaimer: str


@dataclass
class ProteinComparisonResult:
    """Comprehensive comparison result between Protein A and Protein B."""
    is_valid: bool
    warnings: list[str]
    errors: list[str]
    protein_a_label: Optional[str]
    protein_b_label: Optional[str]
    protein_a_length: int
    protein_b_length: int
    scalar_comparisons: dict[str, ScalarComparison]
    amino_acid_deltas: dict[str, AminoAcidDelta]
    composition_euclidean_distance: float
    grouped_composition_deltas: dict[str, GroupedCompositionDelta]
    hydropathy_scale_comparisons: list[HydropathyScaleComparison]
    hydrophobic_moment_comparisons: list[HydrophobicMomentComparison]
    alignment: Optional[SequenceAlignmentResult]
    summary_interpretation: str


ALIGNMENT_SCIENTIFIC_DISCLAIMER = (
    "Sequence identity and similarity are purely sequence-level mathematical alignment metrics "
    "based on residue matching and the BLOSUM62 substitution matrix. They do not constitute proof "
    "of homology, common evolutionary descent, identical tertiary structure, or equivalent biological "
    "function in the absence of rigorous phylogenetic, experimental, or structural verification."
)


def _calc_symmetric_percent_diff(v_a: float, v_b: float) -> Optional[float]:
    """Calculate symmetric percentage difference: |a - b| / ((|a| + |b|) / 2) * 100."""
    denom = (abs(v_a) + abs(v_b)) / 2.0
    if denom == 0.0:
        return 0.0
    return round((abs(v_a - v_b) / denom) * 100.0, 2)


def _calc_relative_delta_percent(v_a: float, v_b: float) -> Optional[float]:
    """Calculate relative change relative to A: ((b - a) / |a|) * 100."""
    if v_a == 0.0:
        return None
    return round(((v_b - v_a) / abs(v_a)) * 100.0, 2)


def _build_scalar_comparison(
    name: str,
    property_key: str,
    unit: Optional[str],
    v_a: float | int,
    v_b: float | int,
    precision: int = 2,
    custom_note: Optional[str] = None,
) -> ScalarComparison:
    """Helper to assemble a typed ScalarComparison record."""
    delta = round(float(v_b) - float(v_a), precision)
    abs_delta = round(abs(float(v_a) - float(v_b)), precision)
    sym_pct = _calc_symmetric_percent_diff(float(v_a), float(v_b))
    rel_pct = _calc_relative_delta_percent(float(v_a), float(v_b))

    if custom_note:
        note = custom_note
    elif delta == 0:
        note = f"Identical {name.lower()} between Protein A and Protein B."
    else:
        direction = "higher" if delta > 0 else "lower"
        unit_str = f" {unit}" if unit else ""
        note = f"Protein B is {abs_delta}{unit_str} {direction} than Protein A."

    return ScalarComparison(
        name=name,
        property_key=property_key,
        unit=unit,
        value_a=round(v_a, precision) if isinstance(v_a, float) else v_a,
        value_b=round(v_b, precision) if isinstance(v_b, float) else v_b,
        delta=delta,
        abs_delta=abs_delta,
        percent_difference=sym_pct,
        relative_change_percent=rel_pct,
        interpretation_note=note,
    )


def align_pairwise_proteins(seq_a: str, seq_b: str) -> SequenceAlignmentResult:
    """
    Perform Needleman-Wunsch global pairwise alignment between Protein A and Protein B
    using the standard BLOSUM62 substitution matrix.

    Computes distinct sequence identity (exact match) and sequence similarity
    (positive score in BLOSUM62), with an explicit scientific disclaimer.
    """
    if not seq_a or not seq_b:
        return SequenceAlignmentResult(
            alignment_type="global_needleman_wunsch",
            alignment_length=0,
            identical_count=0,
            identity_percent=0.0,
            similar_count=0,
            similarity_percent=0.0,
            gap_count=0,
            gap_percent=0.0,
            alignment_score=0.0,
            aligned_sequence_a="",
            aligned_sequence_b="",
            alignment_match_line="",
            disclaimer=ALIGNMENT_SCIENTIFIC_DISCLAIMER,
        )

    matrix = _load_substitution_matrix("BLOSUM62")
    aligner = PairwiseAligner()
    aligner.substitution_matrix = matrix
    aligner.mode = "global"
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    alignments = aligner.align(seq_a, seq_b)
    best_aln = alignments[0]

    aln_a = str(best_aln[0])
    aln_b = str(best_aln[1])
    aln_len = len(aln_a)

    identical_cnt = 0
    similar_cnt = 0
    gap_cnt = 0
    match_chars: list[str] = []

    for a_char, b_char in zip(aln_a, aln_b):
        if a_char == "-" or b_char == "-":
            gap_cnt += 1
            match_chars.append(" ")
        elif a_char == b_char:
            identical_cnt += 1
            similar_cnt += 1
            match_chars.append("|")
        else:
            # Check BLOSUM62 score for conservative substitution
            try:
                score = matrix[a_char, b_char]
                if score > 0:
                    similar_cnt += 1
                    match_chars.append("+")
                else:
                    match_chars.append(" ")
            except (KeyError, IndexError):
                match_chars.append(" ")

    identity_pct = round((identical_cnt / aln_len) * 100.0, 2) if aln_len > 0 else 0.0
    similarity_pct = round((similar_cnt / aln_len) * 100.0, 2) if aln_len > 0 else 0.0
    gap_pct = round((gap_cnt / aln_len) * 100.0, 2) if aln_len > 0 else 0.0

    return SequenceAlignmentResult(
        alignment_type="global_needleman_wunsch",
        alignment_length=aln_len,
        identical_count=identical_cnt,
        identity_percent=identity_pct,
        similar_count=similar_cnt,
        similarity_percent=similarity_pct,
        gap_count=gap_cnt,
        gap_percent=gap_pct,
        alignment_score=round(float(best_aln.score), 1),
        aligned_sequence_a=aln_a,
        aligned_sequence_b=aln_b,
        alignment_match_line="".join(match_chars),
        disclaimer=ALIGNMENT_SCIENTIFIC_DISCLAIMER,
    )


def compare_proteins(
    sequence_a: str,
    sequence_b: str,
    label_a: Optional[str] = "Protein A",
    label_b: Optional[str] = "Protein B",
    hydrophobicity_window: int = 9,
    ph_min: float = 0.0,
    ph_max: float = 14.0,
    ph_step: float = 0.5,
    segment_threshold: float = 0.0,
    min_segment_length: int = 5,
    moment_window: int = 11,
) -> ProteinComparisonResult:
    """
    Perform comprehensive pairwise comparison between Protein A and Protein B.

    Returns structured scalar property comparisons, compositional delta vectors,
    Euclidean distance, hydropathy comparisons, amphipathicity moments,
    and sequence alignment with identity vs similarity distinction.
    """
    val_a = validate_protein_sequence(sequence_a)
    val_b = validate_protein_sequence(sequence_b)

    errors: list[str] = []
    warnings: list[str] = []

    if not val_a.is_valid:
        errors.extend([f"Protein A error: {e}" for e in val_a.errors])
    if not val_b.is_valid:
        errors.extend([f"Protein B error: {e}" for e in val_b.errors])

    warnings.extend([f"Protein A warning: {w}" for w in val_a.warnings])
    warnings.extend([f"Protein B warning: {w}" for w in val_b.warnings])

    if errors:
        return ProteinComparisonResult(
            is_valid=False,
            warnings=warnings,
            errors=errors,
            protein_a_label=label_a,
            protein_b_label=label_b,
            protein_a_length=val_a.clean_length,
            protein_b_length=val_b.clean_length,
            scalar_comparisons={},
            amino_acid_deltas={},
            composition_euclidean_distance=0.0,
            grouped_composition_deltas={},
            hydropathy_scale_comparisons=[],
            hydrophobic_moment_comparisons=[],
            alignment=None,
            summary_interpretation="Comparison could not be completed due to sequence validation errors.",
        )

    # Compute baseline properties
    props_a = compute_protein_properties(val_a.clean_sequence, hydrophobicity_window=hydrophobicity_window)
    props_b = compute_protein_properties(val_b.clean_sequence, hydrophobicity_window=hydrophobicity_window)

    # Compute advanced properties
    adv_a = compute_advanced_protein_properties(
        val_a.clean_sequence,
        hydrophobicity_window=hydrophobicity_window,
        ph_min=ph_min,
        ph_max=ph_max,
        ph_step=ph_step,
        segment_threshold=segment_threshold,
        min_segment_length=min_segment_length,
        moment_window=moment_window,
    )
    adv_b = compute_advanced_protein_properties(
        val_b.clean_sequence,
        hydrophobicity_window=hydrophobicity_window,
        ph_min=ph_min,
        ph_max=ph_max,
        ph_step=ph_step,
        segment_threshold=segment_threshold,
        min_segment_length=min_segment_length,
        moment_window=moment_window,
    )

    # 1. Scalar Property Comparisons
    scalars: dict[str, ScalarComparison] = {}

    # Sequence Length
    scalars["length"] = _build_scalar_comparison(
        "Sequence Length", "length", "residues", props_a.length, props_b.length, precision=0
    )

    # Molecular Weight
    scalars["molecular_weight"] = _build_scalar_comparison(
        "Molecular Weight", "molecular_weight", "Da", props_a.molecular_weight, props_b.molecular_weight, precision=2
    )

    # Theoretical pI
    pi_delta = round(props_b.theoretical_pi - props_a.theoretical_pi, 2)
    if abs(pi_delta) < 0.05:
        pi_note = f"Virtually identical theoretical pI ({props_a.theoretical_pi:.2f} vs {props_b.theoretical_pi:.2f})."
    elif pi_delta > 0:
        pi_note = f"Protein B has a higher theoretical pI by {abs(pi_delta):.2f} pH units (more basic/cationic at neutral pH)."
    else:
        pi_note = f"Protein B has a lower theoretical pI by {abs(pi_delta):.2f} pH units (more acidic/anionic at neutral pH)."
    scalars["theoretical_pi"] = _build_scalar_comparison(
        "Theoretical pI", "theoretical_pi", "pH", props_a.theoretical_pi, props_b.theoretical_pi, precision=2, custom_note=pi_note
    )

    # Instability Index
    instab_note = f"Protein A: {props_a.instability_class}; Protein B: {props_b.instability_class}."
    scalars["instability_index"] = _build_scalar_comparison(
        "Instability Index", "instability_index", None, props_a.instability_index, props_b.instability_index, precision=2, custom_note=instab_note
    )

    # GRAVY
    gravy_delta = round(props_b.gravy - props_a.gravy, 4)
    if abs(gravy_delta) < 0.01:
        gravy_note = f"Similar overall hydropathicity (GRAVY {props_a.gravy:.3f} vs {props_b.gravy:.3f})."
    elif gravy_delta > 0:
        gravy_note = f"Protein B is more hydrophobic by {abs(gravy_delta):.3f} GRAVY units."
    else:
        gravy_note = f"Protein B is more hydrophilic by {abs(gravy_delta):.3f} GRAVY units."
    scalars["gravy"] = _build_scalar_comparison(
        "GRAVY", "gravy", None, props_a.gravy, props_b.gravy, precision=4, custom_note=gravy_note
    )

    # Aliphatic Index
    scalars["aliphatic_index"] = _build_scalar_comparison(
        "Aliphatic Index", "aliphatic_index", None, props_a.aliphatic_index, props_b.aliphatic_index, precision=2
    )

    # Aromaticity
    scalars["aromaticity"] = _build_scalar_comparison(
        "Aromaticity", "aromaticity", None, props_a.aromaticity, props_b.aromaticity, precision=4
    )

    # Extinction Coefficients
    ext_note = (
        f"Extinction coefficient differences reflect Trp (A:{props_a.count_amino_acids.get('W', 0)}, B:{props_b.count_amino_acids.get('W', 0)}), "
        f"Tyr (A:{props_a.count_amino_acids.get('Y', 0)}, B:{props_b.count_amino_acids.get('Y', 0)}), and "
        f"Cys (A:{props_a.count_amino_acids.get('C', 0)}, B:{props_b.count_amino_acids.get('C', 0)}) content."
    )
    scalars["extinction_coefficient_reduced"] = _build_scalar_comparison(
        "Extinction Coefficient (Reduced)", "extinction_coefficient_reduced", "M⁻¹ cm⁻¹",
        props_a.extinction_coefficient_reduced, props_b.extinction_coefficient_reduced, precision=1, custom_note=ext_note
    )
    scalars["extinction_coefficient_oxidized"] = _build_scalar_comparison(
        "Extinction Coefficient (Oxidized)", "extinction_coefficient_oxidized", "M⁻¹ cm⁻¹",
        props_a.extinction_coefficient_oxidized, props_b.extinction_coefficient_oxidized, precision=1, custom_note=ext_note
    )

    # Charge at pH 7
    scalars["charge_at_ph7"] = _build_scalar_comparison(
        "Net Charge at pH 7.0", "charge_at_ph7", "e", props_a.charge_at_ph7, props_b.charge_at_ph7, precision=3
    )

    # Secondary Structure Fractions
    scalars["helix_fraction"] = _build_scalar_comparison(
        "Helix Fraction (Chou-Fasman)", "helix_fraction", None, props_a.helix_fraction, props_b.helix_fraction, precision=4
    )
    scalars["sheet_fraction"] = _build_scalar_comparison(
        "Sheet Fraction (Chou-Fasman)", "sheet_fraction", None, props_a.sheet_fraction, props_b.sheet_fraction, precision=4
    )
    scalars["coil_fraction"] = _build_scalar_comparison(
        "Coil Fraction (Chou-Fasman)", "coil_fraction", None, props_a.coil_fraction, props_b.coil_fraction, precision=4
    )

    # Complexity / Information Content
    scalars["shannon_entropy"] = _build_scalar_comparison(
        "Shannon Entropy", "shannon_entropy", "bits",
        adv_a.sequence_complexity.shannon_entropy, adv_b.sequence_complexity.shannon_entropy, precision=4
    )
    scalars["normalized_entropy"] = _build_scalar_comparison(
        "Normalized Entropy", "normalized_entropy", None,
        adv_a.sequence_complexity.normalized_entropy, adv_b.sequence_complexity.normalized_entropy, precision=4
    )
    scalars["residue_diversity"] = _build_scalar_comparison(
        "Residue Diversity", "residue_diversity", "unique AAs",
        adv_a.sequence_complexity.residue_diversity, adv_b.sequence_complexity.residue_diversity, precision=0
    )

    # 2. Compositional Delta Vector & Euclidean Distance
    aa_deltas: dict[str, AminoAcidDelta] = {}
    sum_sq_pct_diff = 0.0

    for aa in sorted(STANDARD_AMINO_ACIDS):
        cnt_a = props_a.amino_acid_composition.counts.get(aa, 0)
        cnt_b = props_b.amino_acid_composition.counts.get(aa, 0)
        pct_a = props_a.amino_acid_composition.percentages.get(aa, 0.0)
        pct_b = props_b.amino_acid_composition.percentages.get(aa, 0.0)
        cnt_delta = cnt_b - cnt_a
        pct_delta = round(pct_b - pct_a, 2)
        sum_sq_pct_diff += (pct_b - pct_a) ** 2

        aa_deltas[aa] = AminoAcidDelta(
            amino_acid=aa,
            count_a=cnt_a,
            count_b=cnt_b,
            count_delta=cnt_delta,
            percent_a=pct_a,
            percent_b=pct_b,
            percent_delta=pct_delta,
        )

    composition_euclidean_distance = round(math.sqrt(sum_sq_pct_diff), 2)

    # 3. Grouped Composition Deltas (12 groups)
    grouped_deltas: dict[str, GroupedCompositionDelta] = {}
    groups_a = adv_a.grouped_composition.groups
    groups_b = adv_b.grouped_composition.groups

    for group_key, grp_a_info in groups_a.items():
        grp_b_info = groups_b.get(group_key, {})
        c_a = grp_a_info.get("count", 0)
        c_b = grp_b_info.get("count", 0)
        p_a = grp_a_info.get("percentage", 0.0)
        p_b = grp_b_info.get("percentage", 0.0)

        grouped_deltas[group_key] = GroupedCompositionDelta(
            group_key=group_key,
            name=grp_a_info.get("name", group_key),
            description=grp_a_info.get("description", ""),
            residues=grp_a_info.get("residues", []),
            count_a=c_a,
            count_b=c_b,
            count_delta=c_b - c_a,
            percent_a=p_a,
            percent_b=p_b,
            percent_delta=round(p_b - p_a, 2),
        )

    # 4. Multi-Scale Hydropathy Comparisons
    hydropathy_comps: list[HydropathyScaleComparison] = []
    stats_a_map = {s.scale_name: s for s in adv_a.hydrophobicity_stats}
    stats_b_map = {s.scale_name: s for s in adv_b.hydrophobicity_stats}

    for scale_key in sorted(stats_a_map.keys()):
        st_a = stats_a_map[scale_key]
        st_b = stats_b_map.get(scale_key)
        if not st_b:
            continue
        m_delta = round(st_b.mean - st_a.mean, 4)
        m_sym_pct = _calc_symmetric_percent_diff(st_a.mean, st_b.mean)
        hf_delta = round(st_b.hydrophobic_fraction - st_a.hydrophobic_fraction, 4)

        hydropathy_comps.append(
            HydropathyScaleComparison(
                scale_name=st_a.scale_name,
                scale_property=st_a.scale_property or "",
                direction=st_a.direction or "",
                unit=st_a.unit or "",
                citation=st_a.citation or "",
                mean_a=st_a.mean,
                mean_b=st_b.mean,
                mean_delta=m_delta,
                mean_percent_diff=m_sym_pct,
                min_a=st_a.minimum,
                min_b=st_b.minimum,
                max_a=st_a.maximum,
                max_b=st_b.maximum,
                std_dev_a=st_a.std_dev,
                std_dev_b=st_b.std_dev,
                hydrophobic_fraction_a=st_a.hydrophobic_fraction,
                hydrophobic_fraction_b=st_b.hydrophobic_fraction,
                hydrophobic_fraction_delta=hf_delta,
            )
        )

    # 5. Hydrophobic Moment Comparisons
    moment_comps: list[HydrophobicMomentComparison] = []
    mom_a_map = {m.structural_context: m for m in adv_a.hydrophobic_moments}
    mom_b_map = {m.structural_context: m for m in adv_b.hydrophobic_moments}

    for ctx in sorted(mom_a_map.keys()):
        m_a = mom_a_map[ctx]
        m_b = mom_b_map.get(ctx)
        if not m_b:
            continue
        moment_comps.append(
            HydrophobicMomentComparison(
                structural_context=m_a.structural_context,
                window_size=m_a.window_size,
                angular_periodicity_deg=m_a.angular_periodicity_deg,
                mean_moment_a=m_a.mean_moment,
                mean_moment_b=m_b.mean_moment,
                mean_moment_delta=round(m_b.mean_moment - m_a.mean_moment, 4),
                max_moment_a=m_a.max_moment,
                max_moment_b=m_b.max_moment,
                max_moment_delta=round(m_b.max_moment - m_a.max_moment, 4),
                max_moment_pos_a=m_a.max_moment_position,
                max_moment_pos_b=m_b.max_moment_position,
            )
        )

    # 6. Pairwise Global Alignment
    alignment_res = align_pairwise_proteins(val_a.clean_sequence, val_b.clean_sequence)

    # 7. Summary Interpretation
    summary_parts: list[str] = []
    summary_parts.append(
        f"Alignment yielded {alignment_res.identity_percent}% sequence identity and "
        f"{alignment_res.similarity_percent}% sequence similarity across {alignment_res.alignment_length} alignment columns."
    )
    if composition_euclidean_distance < 5.0:
        summary_parts.append(f"Compositional profile divergence is low (Euclidean distance = {composition_euclidean_distance}).")
    elif composition_euclidean_distance < 20.0:
        summary_parts.append(f"Moderate compositional divergence observed (Euclidean distance = {composition_euclidean_distance}).")
    else:
        summary_parts.append(f"Substantial compositional divergence observed (Euclidean distance = {composition_euclidean_distance}).")

    if abs(pi_delta) >= 0.5:
        summary_parts.append(f"Significant difference in theoretical isoelectric point (ΔpI = {pi_delta:+.2f}).")
    if abs(gravy_delta) >= 0.2:
        summary_parts.append(f"Noticeable shift in average hydropathicity (ΔGRAVY = {gravy_delta:+.3f}).")

    summary_interpretation = " ".join(summary_parts)

    return ProteinComparisonResult(
        is_valid=True,
        warnings=warnings,
        errors=[],
        protein_a_label=label_a,
        protein_b_label=label_b,
        protein_a_length=val_a.clean_length,
        protein_b_length=val_b.clean_length,
        scalar_comparisons=scalars,
        amino_acid_deltas=aa_deltas,
        composition_euclidean_distance=composition_euclidean_distance,
        grouped_composition_deltas=grouped_deltas,
        hydropathy_scale_comparisons=hydropathy_comps,
        hydrophobic_moment_comparisons=moment_comps,
        alignment=alignment_res,
        summary_interpretation=summary_interpretation,
    )
