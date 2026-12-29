"""
Protein Physicochemical Property Analysis.

All calculations use Biopython's ProtParam module, which implements
the same algorithms as ExPASy ProtParam. Results are sequence-derived
estimates, not experimental measurements.

Scientific notes:
- Molecular weight: Calculated from amino acid residue weights
- pI: Estimated from residue pKa values (Bjellqvist scale)  
- Instability index: Dipeptide-based empirical score (Guruprasad 1990)
- GRAVY: Average Kyte-Doolittle hydropathy (Kyte & Doolittle 1982)
- Aliphatic index: Empirical index (Ikai 1980)
- Extinction coefficient: Based on Trp, Tyr, Cys content (Pace 1995)
"""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass

from Bio.SeqUtils.ProtParam import ProteinAnalysis


# Standard amino acid single-letter codes (IUPAC)
STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOUS_AA = frozenset("BJOUXZ")  # Non-standard / ambiguous


@dataclass
class ProteinValidationResult:
    """Result of protein sequence validation."""
    is_valid: bool
    clean_sequence: str
    original_length: int
    clean_length: int
    invalid_characters: dict[str, int]
    ambiguous_aa: dict[str, int]
    warnings: list[str]
    errors: list[str]


@dataclass
class AminoAcidComposition:
    """Per-amino-acid counts and percentages."""
    counts: dict[str, int]       # AA -> count
    percentages: dict[str, float] # AA -> percentage of total


@dataclass
class HydrophobicityPoint:
    """Single point in a sliding-window hydrophobicity profile."""
    position: int       # Center residue (1-indexed)
    value: float        # Average Kyte-Doolittle score for window


@dataclass
class ProteinProperties:
    """
    Computed physicochemical properties of a protein sequence.
    
    All values are sequence-derived estimates. Clearly labeled where
    experimental uncertainty or methodological limitations apply.
    """
    # Basic
    sequence: str
    length: int

    # Weight and isoelectric point
    molecular_weight: float          # Daltons
    molecular_weight_note: str       # Contextual note

    theoretical_pi: float            # Estimated pI
    pi_note: str                     # Contextual note

    # Composition
    amino_acid_composition: AminoAcidComposition

    # Hydrophobicity and solubility indicators
    gravy: float                     # Grand Average of Hydropathicity
    gravy_note: str

    # Stability indicators
    instability_index: float         # Guruprasad et al. empirical score
    instability_index_note: str
    instability_class: str           # "Predicted stable" / "Predicted unstable"

    # Aliphatic index
    aliphatic_index: float           # Ikai (1980)
    aliphatic_index_note: str

    # Extinction coefficients (at 280nm)
    extinction_coefficient_reduced: float    # with reduced Cys
    extinction_coefficient_oxidized: float   # with disulfide bonds (Cys as Cys-Cys)
    extinction_coefficient_note: str

    # Charge
    charge_at_ph7: float             # Net charge estimate at pH 7
    charge_note: str

    # Secondary structure fractions (Chou-Fasman empirical estimates)
    helix_fraction: float
    sheet_fraction: float
    coil_fraction: float
    secondary_structure_note: str

    # Hydrophobicity profile
    hydrophobicity_profile: list[HydrophobicityPoint]

    # Aromaticity
    aromaticity: float               # Lobry & Gautier (1994): fraction Phe+Trp+Tyr

    # Raw Biopython-available data
    count_amino_acids: dict[str, int]


def validate_protein_sequence(raw_input: str) -> ProteinValidationResult:
    """
    Validate and normalize a protein (amino acid) sequence.
    
    Handles:
    - FASTA format (strips header)
    - Whitespace normalization
    - Stop codon symbols (*)
    - Ambiguous codes
    - Invalid characters
    """
    errors: list[str] = []
    warnings: list[str] = []

    if not raw_input or not raw_input.strip():
        return ProteinValidationResult(
            is_valid=False,
            clean_sequence="",
            original_length=0,
            clean_length=0,
            invalid_characters={},
            ambiguous_aa={},
            warnings=[],
            errors=["No protein sequence provided."],
        )

    text = raw_input.strip()

    # Handle FASTA
    if text.startswith(">"):
        lines = text.splitlines()
        seq_lines = [l for l in lines[1:] if l.strip() and not l.startswith(">")]
        if not seq_lines:
            return ProteinValidationResult(
                is_valid=False, clean_sequence="", original_length=len(raw_input),
                clean_length=0, invalid_characters={}, ambiguous_aa={},
                warnings=[], errors=["FASTA header found but no sequence data follows it."],
            )
        text = "".join(seq_lines)

    # Normalize
    cleaned = text.upper().replace("\n", "").replace("\r", "").replace(" ", "").replace("\t", "")
    original_length = len(cleaned)

    # Remove trailing stop codons (*)
    if cleaned.endswith("*"):
        cleaned = cleaned.rstrip("*")
        warnings.append("Trailing stop codon symbol (*) removed before analysis.")

    if "*" in cleaned:
        warnings.append(
            "Internal stop codon symbol (*) detected. This may indicate a frameshifted or "
            "incomplete sequence. Internal stop codons are retained but will affect calculations."
        )

    invalid_chars: dict[str, int] = {}
    ambiguous: dict[str, int] = {}
    valid_chars: list[str] = []

    for ch in cleaned:
        if ch in STANDARD_AMINO_ACIDS:
            valid_chars.append(ch)
        elif ch in AMBIGUOUS_AA:
            ambiguous[ch] = ambiguous.get(ch, 0) + 1
            # Biopython ProtParam doesn't handle ambiguous AAs well; exclude them
            warnings.append(
                f"Ambiguous amino acid code '{ch}' detected. "
                "Ambiguous residues are excluded from physicochemical calculations."
            )
        elif ch == "*":
            valid_chars.append(ch)  # internal stop — already warned above
        else:
            invalid_chars[ch] = invalid_chars.get(ch, 0) + 1

    if invalid_chars:
        char_list = ", ".join(f"'{c}' (×{n})" for c, n in sorted(invalid_chars.items()))
        errors.append(f"Invalid amino acid characters found: {char_list}.")

    clean_seq = "".join(valid_chars).replace("*", "")  # Remove stops for ProtParam

    if not clean_seq:
        errors.append("No valid amino acid characters remain after normalization.")

    return ProteinValidationResult(
        is_valid=len(errors) == 0 and bool(clean_seq),
        clean_sequence=clean_seq,
        original_length=original_length,
        clean_length=len(clean_seq),
        invalid_characters=invalid_chars,
        ambiguous_aa=ambiguous,
        warnings=list(set(warnings)),  # deduplicate
        errors=errors,
    )


def compute_protein_properties(clean_sequence: str, hydrophobicity_window: int = 9) -> ProteinProperties:
    """
    Compute physicochemical properties using Biopython ProtParam.
    
    Args:
        clean_sequence: Validated protein sequence (standard AAs only, no stops).
        hydrophobicity_window: Sliding window size for hydrophobicity profile (default 9).
    
    All results are sequence-derived estimates. See module docstring for references.
    """
    analysis = ProteinAnalysis(clean_sequence)
    length = len(clean_sequence)

    # --- Molecular Weight ---
    mol_weight = analysis.molecular_weight()
    mw_note = (
        "Calculated from the sum of residue molecular weights plus one water molecule. "
        "Actual mass may differ due to post-translational modifications, disulfide bonds, "
        "or signal peptide cleavage."
    )

    # --- Isoelectric Point ---
    pi = analysis.isoelectric_point()
    pi_note = (
        "Theoretical pI estimated using the Bjellqvist pKa scale. "
        "This is a sequence-only estimate; actual pI depends on folding, "
        "modifications, and experimental conditions."
    )

    # --- Instability Index ---
    instability = analysis.instability_index()
    # Threshold from Guruprasad et al. (1990): > 40 = predicted unstable
    instability_class = "Predicted unstable (index > 40)" if instability > 40 else "Predicted stable (index ≤ 40)"
    instability_note = (
        "Dipeptide-based empirical index (Guruprasad et al., 1990). "
        "Index > 40 correlates with protein instability in E. coli cell-free systems. "
        "This is a sequence-derived estimate, not an experimental stability measurement. "
        "Accuracy varies significantly across different protein families."
    )

    # --- GRAVY ---
    gravy = analysis.gravy()
    gravy_note = (
        "Grand Average of Hydropathicity (Kyte & Doolittle, 1982). "
        "Positive values indicate higher hydrophobicity (membrane-associated tendency); "
        "negative values indicate higher hydrophilicity (soluble protein tendency). "
        "This is a sequence-derived estimate."
    )

    # --- Aliphatic Index --- (Ikai, 1980: AI = Ala + 2.9×Val + 3.9×(Ile+Leu))
    # Biopython 1.88 removed aliphatic_index(); implementing directly.
    _aa_content = analysis.amino_acids_percent
    aliphatic = round(
        _aa_content.get("A", 0) * 100
        + 2.9 * _aa_content.get("V", 0) * 100
        + 3.9 * (_aa_content.get("I", 0) + _aa_content.get("L", 0)) * 100,
        2,
    )
    aliphatic_note = (
        "Empirical aliphatic index (Ikai, 1980): relative volume occupied by "
        "Ala, Val, Ile, and Leu side chains. Higher values generally correlate "
        "with greater thermostability in globular proteins."
    )

    # --- Extinction Coefficient ---
    # Biopython returns (reduced, oxidized) tuple
    ext_reduced, ext_oxidized = analysis.molar_extinction_coefficient()
    ext_note = (
        "Estimated molar extinction coefficient at 280 nm (Pace et al., 1995), "
        "based on Trp, Tyr, and Cys content. "
        "'Reduced' assumes all Cys residues are free; "
        "'Oxidized' assumes all Cys pairs form disulfide bonds. "
        "Accuracy depends on the actual folded state of the protein."
    )

    # --- Charge at pH 7 ---
    charge_ph7 = analysis.charge_at_pH(7.0)
    charge_note = (
        "Estimated net charge at pH 7.0 using standard pKa values for ionizable residues. "
        "Actual charge depends on folding context and local electrostatic environment."
    )

    # --- Secondary Structure Fractions ---
    # Chou-Fasman propensities. Biopython 1.88 may have renamed this.
    try:
        helix_frac, turn_frac, sheet_frac = analysis.secondary_structure_fraction()
    except AttributeError:
        # Fallback: compute from known Chou-Fasman propensities manually
        helix_frac, turn_frac, sheet_frac = _chou_fasman_fractions(clean_sequence)
    coil_frac = max(0.0, 1.0 - helix_frac - turn_frac - sheet_frac)
    ss_note = (
        "Secondary structure fractions estimated using empirical Chou-Fasman amino acid propensities. "
        "These represent sequence-level statistical propensities derived from known protein structures, "
        "not 3D structural predictions or folding calculations. "
        "For reliable structure prediction, use dedicated tools (e.g., AlphaFold, ESMFold)."
    )

    # --- Amino Acid Composition ---
    aa_counts = analysis.count_amino_acids()
    aa_percentages = {
        aa: round((count / length) * 100, 2) if length > 0 else 0.0
        for aa, count in aa_counts.items()
    }
    composition = AminoAcidComposition(
        counts=dict(aa_counts),
        percentages=aa_percentages,
    )

    # --- Aromaticity ---
    aromaticity = analysis.aromaticity()

    # --- Hydrophobicity Profile ---
    profile = _compute_hydrophobicity_profile(clean_sequence, hydrophobicity_window)

    return ProteinProperties(
        sequence=clean_sequence,
        length=length,
        molecular_weight=round(mol_weight, 2),
        molecular_weight_note=mw_note,
        theoretical_pi=round(pi, 2),
        pi_note=pi_note,
        amino_acid_composition=composition,
        gravy=round(gravy, 4),
        gravy_note=gravy_note,
        instability_index=round(instability, 2),
        instability_index_note=instability_note,
        instability_class=instability_class,
        aliphatic_index=round(aliphatic, 2),
        aliphatic_index_note=aliphatic_note,
        extinction_coefficient_reduced=ext_reduced,
        extinction_coefficient_oxidized=ext_oxidized,
        extinction_coefficient_note=ext_note,
        charge_at_ph7=round(charge_ph7, 3),
        charge_note=charge_note,
        helix_fraction=round(helix_frac, 4),
        sheet_fraction=round(sheet_frac, 4),
        coil_fraction=round(coil_frac, 4),
        secondary_structure_note=ss_note,
        hydrophobicity_profile=profile,
        aromaticity=round(aromaticity, 4),
        count_amino_acids=dict(aa_counts),
    )


# Chou-Fasman propensity fallback (used if Biopython API changes)
# Source: Chou & Fasman (1978) propensity values normalized to fractions
_CF_HELIX = {"A":1.42,"L":1.21,"M":1.45,"E":1.51,"Q":1.11,"K":1.16,"R":0.98,"H":1.00,
              "V":1.06,"I":1.08,"F":1.13,"W":1.08,"C":0.70,"G":0.57,"T":0.83,"S":0.77,
              "D":1.01,"N":0.67,"P":0.57,"Y":0.69}
_CF_SHEET = {"A":0.83,"L":1.30,"M":1.05,"E":0.37,"Q":1.10,"K":0.74,"R":0.93,"H":0.87,
              "V":1.70,"I":1.60,"F":1.38,"W":1.37,"C":1.19,"G":0.75,"T":1.19,"S":0.75,
              "D":0.54,"N":0.89,"P":0.55,"Y":1.47}


def _chou_fasman_fractions(sequence: str) -> tuple[float, float, float]:
    """Compute Chou-Fasman secondary structure propensity fractions."""
    if not sequence:
        return 0.0, 0.0, 0.0
    helix = sum(_CF_HELIX.get(aa, 1.0) for aa in sequence) / len(sequence)
    sheet = sum(_CF_SHEET.get(aa, 1.0) for aa in sequence) / len(sequence)
    # Normalize to [0,1] fractions; typical range is 0.4–1.8
    total = helix + sheet + 1.0  # 1.0 represents coil baseline
    return round(helix / total, 4), 0.0, round(sheet / total, 4)


# Kyte-Doolittle hydrophobicity scale
_KD_SCALE: dict[str, float] = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}


def _validate_aa_alphabet(
    sequence: str,
    valid_set: frozenset[str] | set[str] | dict[str, float],
    scale_label: str | None = None,
) -> None:
    """Fast C-level set validation with exact 1-based error reporting on failure."""
    if not sequence:
        return
    allowed = valid_set.keys() if isinstance(valid_set, dict) else valid_set
    if set(sequence) <= allowed:
        return
    for idx, aa in enumerate(sequence):
        if aa not in valid_set:
            if scale_label:
                raise ValueError(
                    f"Unrecognized or non-standard residue '{aa}' at position {idx+1} "
                    f"for hydropathy scale '{scale_label}'."
                )
            raise ValueError(
                f"Unrecognized or non-standard amino acid '{aa}' at position {idx+1}. "
                "Standard 20 amino acids required."
            )


def _compute_hydrophobicity_profile(
    sequence: str, window: int = 9
) -> list[HydrophobicityPoint]:
    """
    Compute a sliding-window hydrophobicity profile using the Kyte-Doolittle scale.

    Returns one point per position (center of window), using 1-based indexing.
    Positions without a full window (near termini) are omitted.
    """
    half = window // 2
    n = len(sequence)
    if n < window:
        return []
    vals = [_KD_SCALE.get(aa, 0.0) for aa in sequence]
    win_len = 2 * half + 1
    inv_win = 1.0 / win_len
    return [
        HydrophobicityPoint(
            position=i + 1,
            value=round(sum(vals[i - half: i + half + 1]) * inv_win, 4),
        )
        for i in range(half, n - half)
    ]


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  PHASE 1 — Advanced Protein Analytical Expansion                           ║
# ║  Charge-vs-pH · Grouped Composition · Sequence Complexity ·                ║
# ║  Multi-Scale Hydropathy · Hydrophobic Moment / Amphipathicity              ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

# ─── Hydropathy Scales ─────────────────────────────────────────────────────────
# Each scale maps standard amino acid 1-letter codes to a numeric value.
# Non-standard residues default to 0.0 in all computations.

HOPP_WOODS_SCALE: dict[str, float] = {
    "A": -0.5, "R": 3.0, "N": 0.2, "D": 3.0, "C": -1.0,
    "Q": 0.2, "E": 3.0, "G": 0.0, "H": -0.5, "I": -1.8,
    "L": -1.8, "K": 3.0, "M": -1.3, "F": -2.5, "P": 0.0,
    "S": 0.3, "T": -0.4, "W": -3.4, "Y": -2.3, "V": -1.5,
}

EISENBERG_SCALE: dict[str, float] = {
    "A": 0.62, "R": -2.53, "N": -0.78, "D": -0.90, "C": 0.29,
    "Q": -0.85, "E": -0.74, "G": 0.48, "H": -0.40, "I": 1.38,
    "L": 1.06, "K": -1.50, "M": 0.64, "F": 1.19, "P": 0.12,
    "S": -0.18, "T": -0.05, "W": 0.81, "Y": 0.26, "V": 1.08,
}

WIMLEY_WHITE_SCALE: dict[str, float] = {
    "A": -0.17, "R": 0.81, "N": 0.42, "D": 1.23, "C": -0.24,
    "Q": 0.58, "E": 2.02, "G": 0.01, "H": 0.96, "I": -0.31,
    "L": -0.56, "K": 0.99, "M": -0.23, "F": -1.13, "P": 0.45,
    "S": 0.13, "T": 0.14, "W": -1.85, "Y": -0.94, "V": 0.07,
}

HYDROPATHY_SCALES: dict[str, dict[str, float]] = {
    "kyte_doolittle": _KD_SCALE,
    "hopp_woods": HOPP_WOODS_SCALE,
    "eisenberg": EISENBERG_SCALE,
    "wimley_white": WIMLEY_WHITE_SCALE,
}

HYDROPATHY_SCALE_METADATA: dict[str, dict[str, str | float]] = {
    "kyte_doolittle": {
        "scale_name": "kyte_doolittle",
        "display_name": "Kyte-Doolittle",
        "citation": "Kyte & Doolittle (1982) J. Mol. Biol. 157:105-132",
        "scale_property": "Hydropathy index",
        "unit": "arbitrary score",
        "range_min": -4.5,
        "range_max": 4.5,
        "direction": "higher_is_more_hydrophobic",
        "default_threshold": 0.0,
        "description": "General hydropathy scale; positive values indicate hydrophobic/interior residues, negative values indicate hydrophilic/surface residues.",
    },
    "hopp_woods": {
        "scale_name": "hopp_woods",
        "display_name": "Hopp-Woods",
        "citation": "Hopp & Woods (1981) Proc. Natl. Acad. Sci. USA 78:3824-3828",
        "scale_property": "Hydrophilicity index",
        "unit": "arbitrary score",
        "range_min": -3.4,
        "range_max": 3.0,
        "direction": "higher_is_more_hydrophilic",
        "default_threshold": 0.0,
        "description": "Hydrophilicity scale designed for identifying potential antigenic determinants; positive values indicate hydrophilic/surface residues, negative values indicate hydrophobic residues.",
    },
    "eisenberg": {
        "scale_name": "eisenberg",
        "display_name": "Eisenberg Consensus",
        "citation": "Eisenberg et al. (1984) J. Mol. Biol. 179:125-142",
        "scale_property": "Normalized consensus hydrophobicity",
        "unit": "normalized score",
        "range_min": -2.53,
        "range_max": 1.38,
        "direction": "higher_is_more_hydrophobic",
        "default_threshold": 0.0,
        "description": "Consensus hydrophobicity scale derived from multiple experimental and theoretical scales; optimized for hydrophobic moment calculations.",
    },
    "wimley_white": {
        "scale_name": "wimley_white",
        "display_name": "Wimley-White",
        "citation": "Wimley & White (1996) Nat. Struct. Biol. 3:842-848",
        "scale_property": "Octanol-to-water transfer free energy (ΔG)",
        "unit": "kcal/mol",
        "range_min": -1.85,
        "range_max": 2.02,
        "direction": "lower_is_more_hydrophobic",
        "default_threshold": 0.0,
        "description": "Experimentally determined whole-residue free energy of transfer from water to n-octanol; negative ΔG indicates favorable partitioning into hydrophobic environment (more hydrophobic).",
    },
}


# ─── Biochemical Residue Groups ───────────────────────────────────────────────
# IUPAC-standard groupings for biochemical composition analysis.

RESIDUE_GROUPS: dict[str, frozenset[str]] = {
    "acidic": frozenset("DE"),
    "basic": frozenset("RKH"),
    "charged": frozenset("DEKRH"),
    "polar_uncharged": frozenset("STNQ"),
    "nonpolar": frozenset("GAVILMPFW"),
    "aromatic": frozenset("FWY"),
    "aliphatic": frozenset("AVILM"),
    "sulfur_containing": frozenset("CM"),
    "glycine": frozenset("G"),
    "proline": frozenset("P"),
    "cysteine": frozenset("C"),
    "hydrophobic": frozenset("AILMFPWV"),
}


# ─── Bjellqvist pKa Values (for charge-vs-pH) ─────────────────────────────────
# Source: Bjellqvist et al. (1993), same pKa set used by Biopython/ExPASy ProtParam.
# Grouped: N-terminal, C-terminal, and side-chain ionizable groups.

_PKA_NTERM: float = 7.7
_PKA_CTERM: float = 3.55

_PKA_SIDECHAIN: dict[str, float] = {
    "D": 3.67,   # Asp
    "E": 4.25,   # Glu
    "C": 8.18,   # Cys
    "Y": 10.46,  # Tyr
    "H": 6.04,   # His
    "K": 10.54,  # Lys
    "R": 12.48,  # Arg
}

# Which residues contribute positive charge (protonated form bears +1)
_POSITIVE_PKA_RESIDUES = frozenset("HKR")  # + N-terminus


# ─── Dataclasses for Advanced Results ──────────────────────────────────────────

@dataclass
class ChargeAtPH:
    """Net charge estimate at a single pH value."""
    ph: float
    charge: float


@dataclass
class ChargeVsPHProfile:
    """Full charge-vs-pH titration curve."""
    points: list[ChargeAtPH]
    isoelectric_point: float
    note: str


@dataclass
class GroupedComposition:
    """Biochemical residue groups — counts and percentages."""
    groups: dict[str, dict[str, int | float]]
    # Each group maps to {"count": int, "percent": float}
    note: str


@dataclass
class SequenceComplexity:
    """Information-theoretic complexity metrics."""
    shannon_entropy: float          # Bits (log2)
    normalized_entropy: float       # [0, 1] — entropy / log2(alphabet_size)
    residue_diversity: int          # Number of distinct residue types present
    max_possible_diversity: int     # 20 for standard amino acids
    dominant_residue: str           # Most frequent residue
    dominant_fraction: float        # Fraction of sequence that is the dominant residue
    note: str


@dataclass
class MultiScaleHydropathyProfile:
    """Hydropathy profiles across multiple scales."""
    scale_name: str
    scale_property: str
    direction: str
    unit: str
    citation: str
    points: list[HydrophobicityPoint]


@dataclass
class HydrophobicityStats:
    """Summary statistics for a hydropathy scale over the sequence."""
    scale_name: str
    scale_property: str
    direction: str
    unit: str
    citation: str
    mean: float
    minimum: float
    maximum: float
    std_dev: float
    hydrophobic_fraction: float  # Fraction of residues in the hydrophobic group
    high_hydrophobicity_segments: list[dict[str, int | float]]
    # Each segment: {"start": 1-indexed, "end": 1-indexed, "length": int, "mean_score": float}
    note: str


@dataclass
class HydrophobicMomentResult:
    """Hydrophobic moment (Eisenberg et al., 1982) for a given angular periodicity."""
    window_size: int
    angular_periodicity_deg: float  # degrees per residue
    structural_context: str         # "alpha_helix" or "beta_strand"
    mean_moment: float              # Average µH over all windows
    max_moment: float               # Maximum µH across windows
    max_moment_position: int        # 1-indexed center position of max moment window
    profile: list[HydrophobicityPoint]  # µH at each window center position
    note: str


@dataclass
class AdvancedProteinProperties:
    """
    Phase 1 advanced analytical properties.

    Computed independently from ProteinProperties; consumers merge results.
    """
    charge_vs_ph: ChargeVsPHProfile
    grouped_composition: GroupedComposition
    sequence_complexity: SequenceComplexity
    multi_scale_profiles: list[MultiScaleHydropathyProfile]
    hydrophobicity_stats: list[HydrophobicityStats]
    hydrophobic_moments: list[HydrophobicMomentResult]


# ─── Charge-vs-pH ──────────────────────────────────────────────────────────────

def _henderson_hasselbalch_charge(ph: float, pka: float, is_positive: bool) -> float:
    """
    Compute fractional charge contribution of a single ionizable group.

    For acidic groups (negative when deprotonated):
        charge = -1 / (1 + 10^(pKa - pH))
    For basic groups (positive when protonated):
        charge = +1 / (1 + 10^(pH - pKa))

    Args:
        ph: Solution pH
        pka: pKa of the ionizable group
        is_positive: True for groups that carry +1 when protonated (basic),
                     False for groups that carry -1 when deprotonated (acidic).
    """
    if is_positive:
        return 1.0 / (1.0 + 10.0 ** (ph - pka))
    else:
        return -1.0 / (1.0 + 10.0 ** (pka - ph))


def compute_charge_vs_ph(
    sequence: str,
    ph_min: float = 0.0,
    ph_max: float = 14.0,
    ph_step: float = 0.5,
) -> ChargeVsPHProfile:
    """
    Compute net charge at each pH using Bjellqvist pKa values and Henderson-Hasselbalch.

    Args:
        sequence: Clean protein sequence (standard AAs only).
        ph_min: Minimum pH (default 0.0).
        ph_max: Maximum pH (default 14.0).
        ph_step: pH increment (default 0.5).

    Returns:
        ChargeVsPHProfile with titration curve and estimated pI.
    """
    if ph_min >= ph_max:
        raise ValueError(f"ph_min ({ph_min}) must be strictly less than ph_max ({ph_max}).")
    if ph_step <= 0:
        raise ValueError(f"ph_step ({ph_step}) must be positive (> 0).")

    if not sequence:
        return ChargeVsPHProfile(
            points=[], isoelectric_point=0.0,
            note="Empty sequence — no charge calculation possible.",
        )

    # Validate standard amino acids
    _validate_aa_alphabet(sequence, STANDARD_AMINO_ACIDS)

    # Count ionizable residues using C-level Counter
    aa_counts = Counter(sequence)
    ionizable_counts: dict[str, int] = {
        aa: cnt for aa, cnt in aa_counts.items() if aa in _PKA_SIDECHAIN
    }

    def _net_charge(ph: float) -> float:
        charge = 0.0
        # N-terminus (positive when protonated)
        charge += _henderson_hasselbalch_charge(ph, _PKA_NTERM, is_positive=True)
        # C-terminus (negative when deprotonated)
        charge += _henderson_hasselbalch_charge(ph, _PKA_CTERM, is_positive=False)
        # Side chains
        for aa, count in ionizable_counts.items():
            is_pos = aa in _POSITIVE_PKA_RESIDUES
            charge += count * _henderson_hasselbalch_charge(ph, _PKA_SIDECHAIN[aa], is_pos)
        return charge

    # Build titration curve
    points: list[ChargeAtPH] = []
    ph = ph_min
    while ph <= ph_max + 1e-9:
        charge = _net_charge(ph)
        points.append(ChargeAtPH(ph=round(ph, 4), charge=round(charge, 4)))
        ph += ph_step

    # Estimate pI by bisection (pH where net charge ≈ 0)
    lo, hi = 0.0, 14.0
    for _ in range(100):  # converges well within 100 iterations
        mid = (lo + hi) / 2.0
        if _net_charge(mid) > 0:
            lo = mid
        else:
            hi = mid
    estimated_pi = round((lo + hi) / 2.0, 4)

    note = (
        "Charge-vs-pH titration computed using Bjellqvist pKa values and the "
        "Henderson-Hasselbalch equation. The isoelectric point (pI) is estimated "
        "by bisection. This is a sequence-derived estimate; actual charge depends "
        "on protein folding, post-translational modifications, and ionic environment."
    )

    return ChargeVsPHProfile(
        points=points,
        isoelectric_point=estimated_pi,
        note=note,
    )


# ─── Grouped Biochemical Composition ──────────────────────────────────────────

def compute_grouped_composition(sequence: str) -> GroupedComposition:
    """
    Compute biochemical group composition: acidic, basic, charged, polar uncharged,
    nonpolar, aromatic, aliphatic, sulfur-containing, glycine, proline, cysteine,
    and hydrophobic residues.

    Args:
        sequence: Clean protein sequence (standard AAs only).

    Returns:
        GroupedComposition with counts and percentages per group.
    """
    if sequence:
        _validate_aa_alphabet(sequence, STANDARD_AMINO_ACIDS)

    length = len(sequence)
    aa_counts = Counter(sequence)
    groups: dict[str, dict[str, int | float]] = {}

    for group_name, members in RESIDUE_GROUPS.items():
        count = sum(aa_counts.get(aa, 0) for aa in members)
        pct = round((count / length) * 100, 2) if length > 0 else 0.0
        groups[group_name] = {
            "count": count,
            "percent": pct,
            "percentage": pct,
        }

    note = (
        "Biochemical group composition based on standard IUPAC amino acid "
        "classifications. Percentages are relative to total sequence length. "
        "Some residues appear in multiple groups (e.g., Phe is both aromatic "
        "and hydrophobic)."
    )
    return GroupedComposition(groups=groups, note=note)


# ─── Sequence Complexity ──────────────────────────────────────────────────────

def compute_sequence_complexity(sequence: str) -> SequenceComplexity:
    """
    Compute information-theoretic complexity metrics for a protein sequence.

    Metrics:
    - Shannon entropy (H): bits per residue position (log2).
    - Normalized entropy: H / log2(K), where K = number of distinct residue types.
      Range [0, 1]; 1.0 = uniform distribution across observed residues.
    - Residue diversity: number of distinct amino acid types in the sequence.
    - Dominant residue: most frequent residue and its fraction of the total.

    Args:
        sequence: Clean protein sequence (standard AAs only).

    Returns:
        SequenceComplexity with entropy and diversity metrics.
    """
    length = len(sequence)

    if length == 0:
        return SequenceComplexity(
            shannon_entropy=0.0, normalized_entropy=0.0,
            residue_diversity=0, max_possible_diversity=20,
            dominant_residue="", dominant_fraction=0.0,
            note="Empty sequence — no complexity analysis possible.",
        )

    # Validate standard amino acids & count frequencies in C
    _validate_aa_alphabet(sequence, STANDARD_AMINO_ACIDS)
    freq = Counter(sequence)

    # Shannon entropy H = -Σ p_i * log2(p_i)
    entropy = 0.0
    for count in freq.values():
        p = count / length
        if p > 0:
            entropy -= p * math.log2(p)
    entropy = round(entropy, 4)

    diversity = len(freq)
    max_entropy = math.log2(diversity) if diversity > 1 else 0.0
    normalized = round(entropy / max_entropy, 4) if max_entropy > 0 else 0.0

    dominant_aa = max(freq, key=freq.get)  # type: ignore[arg-type]
    dominant_frac = round(freq[dominant_aa] / length, 4)

    note = (
        "Shannon entropy (H) quantifies residue diversity in bits (log2). "
        "Normalized entropy divides H by log2(K) where K is the number of "
        "distinct residue types observed in the sequence (diversity), yielding "
        "a 0-to-1 score relative to the observed residue alphabet (1.0 = uniform "
        "distribution among observed residues). Low entropy or high dominant fraction "
        "indicates low-complexity / repetitive sequences. This metric measures sequence "
        "diversity and does not predict structural disorder or molecular function."
    )

    return SequenceComplexity(
        shannon_entropy=entropy,
        normalized_entropy=normalized,
        residue_diversity=diversity,
        max_possible_diversity=20,
        dominant_residue=dominant_aa,
        dominant_fraction=dominant_frac,
        note=note,
    )


# ─── Multi-Scale Hydropathy Profiles ──────────────────────────────────────────

def compute_multiscale_hydropathy_profile(
    sequence: str,
    scale_name: str,
    window: int = 9,
) -> MultiScaleHydropathyProfile:
    """
    Compute a sliding-window hydropathy profile for a given named scale.

    Args:
        sequence: Clean protein sequence.
        scale_name: One of "kyte_doolittle", "hopp_woods", "eisenberg", "wimley_white".
        window: Sliding window size (odd recommended, minimum 3).

    Returns:
        MultiScaleHydropathyProfile with per-position values and scale metadata.
    """
    scale = HYDROPATHY_SCALES.get(scale_name)
    if scale is None:
        raise ValueError(f"Unknown hydropathy scale: {scale_name}. "
                         f"Available: {list(HYDROPATHY_SCALES.keys())}")

    meta = HYDROPATHY_SCALE_METADATA[scale_name]

    if window < 3:
        raise ValueError(f"Window size ({window}) must be at least 3.")

    # Validate residues against scale
    _validate_aa_alphabet(sequence, scale, scale_label=scale_name)

    if len(sequence) < window:
        return MultiScaleHydropathyProfile(
            scale_name=scale_name,
            scale_property=str(meta["scale_property"]),
            direction=str(meta["direction"]),
            unit=str(meta["unit"]),
            citation=str(meta["citation"]),
            points=[],
        )

    half = window // 2
    vals = [scale[aa] for aa in sequence]
    win_len = 2 * half + 1
    inv_win = 1.0 / win_len
    points = [
        HydrophobicityPoint(
            position=i + 1,
            value=round(sum(vals[i - half: i + half + 1]) * inv_win, 4),
        )
        for i in range(half, len(vals) - half)
    ]

    return MultiScaleHydropathyProfile(
        scale_name=scale_name,
        scale_property=str(meta["scale_property"]),
        direction=str(meta["direction"]),
        unit=str(meta["unit"]),
        citation=str(meta["citation"]),
        points=points,
    )


# ─── Hydrophobicity Statistics ────────────────────────────────────────────────

def compute_hydrophobicity_stats(
    sequence: str,
    scale_name: str = "kyte_doolittle",
    segment_threshold: float | None = None,
    min_segment_length: int = 5,
) -> HydrophobicityStats:
    """
    Compute summary statistics for per-residue hydropathy values.

    Args:
        sequence: Clean protein sequence.
        scale_name: Hydropathy scale name.
        segment_threshold: Per-residue threshold defining a high-hydrophobicity segment.
            If None, uses the scale-specific default (0.0). Respects scale polarity:
            for 'higher_is_more_hydrophobic' scales (KD, Eisenberg), scores >= threshold.
            for 'higher_is_more_hydrophilic' / 'lower_is_more_hydrophobic' scales (Hopp-Woods,
            Wimley-White), scores <= threshold identify hydrophobic segments.
        min_segment_length: Minimum consecutive residues to form a segment (default 5).

    Returns:
        HydrophobicityStats with mean, min, max, std_dev, hydrophobic fraction,
        contiguous high-hydrophobicity segments, and scale metadata.
    """
    scale = HYDROPATHY_SCALES.get(scale_name)
    if scale is None:
        raise ValueError(f"Unknown hydropathy scale: {scale_name}. Available: {list(HYDROPATHY_SCALES.keys())}")

    meta = HYDROPATHY_SCALE_METADATA[scale_name]

    if min_segment_length < 1:
        raise ValueError(f"min_segment_length ({min_segment_length}) must be at least 1.")

    if not sequence:
        return HydrophobicityStats(
            scale_name=scale_name,
            scale_property=str(meta["scale_property"]),
            direction=str(meta["direction"]),
            unit=str(meta["unit"]),
            citation=str(meta["citation"]),
            mean=0.0, minimum=0.0, maximum=0.0,
            std_dev=0.0, hydrophobic_fraction=0.0,
            high_hydrophobicity_segments=[],
            note="Empty sequence.",
        )

    # Validate residues against scale
    _validate_aa_alphabet(sequence, scale, scale_label=scale_name)

    values = [scale[aa] for aa in sequence]
    n = len(values)

    mean_val = sum(values) / n
    min_val = min(values)
    max_val = max(values)
    variance = sum((v - mean_val) ** 2 for v in values) / n
    std_dev = math.sqrt(variance)

    # Hydrophobic fraction based on IUPAC hydrophobic group
    aa_counts = Counter(sequence)
    hydrophobic_count = sum(aa_counts.get(aa, 0) for aa in RESIDUE_GROUPS["hydrophobic"])
    hydrophobic_fraction = hydrophobic_count / n

    # Scale-aware segment detection
    thresh = float(meta["default_threshold"]) if segment_threshold is None else float(segment_threshold)
    direction = str(meta["direction"])

    if direction == "higher_is_more_hydrophobic":
        is_hydrophobic = lambda v: v >= thresh
    elif direction in ("higher_is_more_hydrophilic", "lower_is_more_hydrophobic"):
        is_hydrophobic = lambda v: v <= thresh
    else:
        is_hydrophobic = lambda v: v >= thresh

    segments: list[dict[str, int | float]] = []
    in_segment = False
    seg_start = 0
    seg_sum = 0.0
    seg_len = 0

    for i, v in enumerate(values):
        if is_hydrophobic(v):
            if not in_segment:
                in_segment = True
                seg_start = i
                seg_sum = 0.0
                seg_len = 0
            seg_sum += v
            seg_len += 1
        else:
            if in_segment:
                if seg_len >= min_segment_length:
                    segments.append({
                        "start": seg_start + 1,  # 1-indexed
                        "end": seg_start + seg_len,
                        "length": seg_len,
                        "mean_score": round(seg_sum / seg_len, 4),
                    })
                in_segment = False
    # Close trailing segment
    if in_segment and seg_len >= min_segment_length:
        segments.append({
            "start": seg_start + 1,
            "end": seg_start + seg_len,
            "length": seg_len,
            "mean_score": round(seg_sum / seg_len, 4),
        })

    polarity_desc = (
        f"scores >= {thresh}" if direction == "higher_is_more_hydrophobic"
        else f"scores <= {thresh} (lower values represent higher hydrophobicity on this scale)"
    )

    note = (
        f"Per-residue hydropathy statistics using {meta['display_name']} scale "
        f"({meta['scale_property']}, {meta['unit']}, {meta['citation']}). "
        f"High-hydrophobicity segments are contiguous runs of ≥{min_segment_length} "
        f"residues with {polarity_desc}. "
        "These sequence-derived stretches may indicate potential transmembrane regions "
        "or core-buried residues, but do not constitute 3D structural predictions."
    )

    return HydrophobicityStats(
        scale_name=scale_name,
        scale_property=str(meta["scale_property"]),
        direction=str(meta["direction"]),
        unit=str(meta["unit"]),
        citation=str(meta["citation"]),
        mean=round(mean_val, 4),
        minimum=round(min_val, 4),
        maximum=round(max_val, 4),
        std_dev=round(std_dev, 4),
        hydrophobic_fraction=round(hydrophobic_fraction, 4),
        high_hydrophobicity_segments=segments,
        note=note,
    )


# ─── Hydrophobic Moment (Eisenberg et al., 1982) ─────────────────────────────

def compute_hydrophobic_moment(
    sequence: str,
    window: int = 11,
    angle_deg: float = 100.0,
    scale_name: str = "eisenberg",
) -> HydrophobicMomentResult:
    """
    Compute the hydrophobic moment (µH) using the Eisenberg formulation.

    µH for a window of N residues:
        µH = sqrt( (Σ H_i sin(iδ))² + (Σ H_i cos(iδ))² ) / N

    where H_i is the hydropathy value for residue i and δ is the angular
    periodicity (100° for α-helix, 160° for β-strand).

    Args:
        sequence: Clean protein sequence.
        window: Window size (default 11).
        angle_deg: Angular periodicity in degrees (default 100° for α-helix).
        scale_name: Hydropathy scale (default "eisenberg").

    Returns:
        HydrophobicMomentResult with per-window profile and summary statistics.
    """
    scale = HYDROPATHY_SCALES.get(scale_name)
    if scale is None:
        raise ValueError(f"Unknown hydropathy scale: {scale_name}. Available: {list(HYDROPATHY_SCALES.keys())}")

    # Determine structural context label
    if abs(angle_deg - 100.0) < 5.0:
        context = "alpha_helix"
    elif abs(angle_deg - 160.0) < 5.0:
        context = "beta_strand"
    else:
        context = f"custom_{angle_deg}deg"

    angle_rad = math.radians(angle_deg)

    if window < 3:
        return HydrophobicMomentResult(
            window_size=window,
            angular_periodicity_deg=angle_deg,
            structural_context=context,
            mean_moment=0.0, max_moment=0.0, max_moment_position=0,
            profile=[],
            note=f"Window size ({window}) must be at least 3.",
        )

    if len(sequence) < window:
        return HydrophobicMomentResult(
            window_size=window,
            angular_periodicity_deg=angle_deg,
            structural_context=context,
            mean_moment=0.0, max_moment=0.0, max_moment_position=0,
            profile=[],
            note="Sequence too short for hydrophobic moment calculation at this window size.",
        )

    # Validate residues against scale
    _validate_aa_alphabet(sequence, scale, scale_label=scale_name)

    half = window // 2
    h_vals = [scale[aa] for aa in sequence]
    sin_tbl = [math.sin(j * angle_rad) for j in range(window)]
    cos_tbl = [math.cos(j * angle_rad) for j in range(window)]
    sqrt = math.sqrt
    inv_window = 1.0 / window

    moments: list[HydrophobicityPoint] = []
    max_mu = 0.0
    max_pos = 0

    for center in range(half, len(h_vals) - half):
        start = center - half
        sin_sum = 0.0
        cos_sum = 0.0
        for j in range(window):
            h = h_vals[start + j]
            sin_sum += h * sin_tbl[j]
            cos_sum += h * cos_tbl[j]
        mu = sqrt(sin_sum * sin_sum + cos_sum * cos_sum) * inv_window
        mu_rounded = round(mu, 4)
        moments.append(HydrophobicityPoint(position=center + 1, value=mu_rounded))
        if mu > max_mu:
            max_mu = mu
            max_pos = center + 1

    mean_moment = round(sum(p.value for p in moments) / len(moments), 4) if moments else 0.0

    note = (
        f"Hydrophobic moment (µH) computed using the Eisenberg formulation "
        f"(Eisenberg et al., 1982) with {scale_name} scale, "
        f"window size {window}, angular periodicity {angle_deg}°. "
        f"Structural context: {context}. "
        "High µH values indicate amphipathic character — one face hydrophobic, "
        "the other hydrophilic — common in membrane-interacting peptides. "
        "This is a sequence-derived estimate, not a structural prediction."
    )

    return HydrophobicMomentResult(
        window_size=window,
        angular_periodicity_deg=angle_deg,
        structural_context=context,
        mean_moment=mean_moment,
        max_moment=round(max_mu, 4),
        max_moment_position=max_pos,
        profile=moments,
        note=note,
    )


# ─── Top-Level Advanced Properties Computation ────────────────────────────────

def compute_advanced_protein_properties(
    clean_sequence: str,
    hydrophobicity_window: int = 9,
    ph_min: float = 0.0,
    ph_max: float = 14.0,
    ph_step: float = 0.5,
    segment_threshold: float | None = None,
    min_segment_length: int = 5,
    moment_window: int = 11,
) -> AdvancedProteinProperties:
    """
    Compute all Phase 1 advanced protein analytical properties.

    This function orchestrates:
    - charge_vs_ph: Full titration curve with pI estimation.
    - grouped_composition: Biochemical residue group analysis.
    - sequence_complexity: Shannon entropy and diversity metrics.
    - multi_scale_profiles: Sliding-window profiles for all four hydropathy scales.
    - hydrophobicity_stats: Per-scale summary statistics and segment detection.
    - hydrophobic_moments: Amphipathicity analysis for α-helix and β-strand.

    Args:
        clean_sequence: Validated protein sequence (standard AAs only, no stops).
        hydrophobicity_window: Window size for hydropathy profiles (default 9).
        ph_min: Minimum pH for titration (default 0.0).
        ph_max: Maximum pH for titration (default 14.0).
        ph_step: pH step for titration (default 0.5).
        segment_threshold: Hydrophobicity score threshold for segment detection.
        min_segment_length: Minimum residues for a high-hydrophobicity segment.
        moment_window: Window size for hydrophobic moment (default 11).

    Returns:
        AdvancedProteinProperties with all computed results.
    """
    # Charge-vs-pH
    charge_profile = compute_charge_vs_ph(
        clean_sequence, ph_min=ph_min, ph_max=ph_max, ph_step=ph_step,
    )

    # Grouped composition
    grouped = compute_grouped_composition(clean_sequence)

    # Sequence complexity
    complexity = compute_sequence_complexity(clean_sequence)

    # Multi-scale hydropathy profiles
    profiles: list[MultiScaleHydropathyProfile] = []
    for scale_name in HYDROPATHY_SCALES:
        profiles.append(
            compute_multiscale_hydropathy_profile(
                clean_sequence, scale_name, window=hydrophobicity_window,
            )
        )

    # Per-scale summary statistics
    stats: list[HydrophobicityStats] = []
    for scale_name in HYDROPATHY_SCALES:
        stats.append(
            compute_hydrophobicity_stats(
                clean_sequence, scale_name,
                segment_threshold=segment_threshold,
                min_segment_length=min_segment_length,
            )
        )

    # Hydrophobic moments — α-helix (100°) and β-strand (160°)
    moments: list[HydrophobicMomentResult] = []
    for angle, ctx in [(100.0, "alpha_helix"), (160.0, "beta_strand")]:
        moments.append(
            compute_hydrophobic_moment(
                clean_sequence,
                window=moment_window,
                angle_deg=angle,
                scale_name="eisenberg",
            )
        )

    return AdvancedProteinProperties(
        charge_vs_ph=charge_profile,
        grouped_composition=grouped,
        sequence_complexity=complexity,
        multi_scale_profiles=profiles,
        hydrophobicity_stats=stats,
        hydrophobic_moments=moments,
    )
