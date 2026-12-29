"""
Sequence Validation, Normalization, and Statistics.

All biological calculations are performed on clean, validated input.
No silent transformation of invalid data into valid-looking output.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from typing import Optional

# IUPAC nucleotide codes
STANDARD_BASES = frozenset("ACGT")
IUPAC_AMBIGUOUS = frozenset("RYSWKMBDHVN")
ALL_VALID_DNA = STANDARD_BASES | IUPAC_AMBIGUOUS

# IUPAC definitions for user-facing tooltips/explanations
IUPAC_CODES: dict[str, str] = {
    "R": "A or G (puRine)",
    "Y": "C or T (pYrimidine)",
    "S": "G or C (Strong)",
    "W": "A or T (Weak)",
    "K": "G or T (Keto)",
    "M": "A or C (aMino)",
    "B": "C, G, or T (not A)",
    "D": "A, G, or T (not C)",
    "H": "A, C, or T (not G)",
    "V": "A, C, or G (not T)",
    "N": "Any nucleotide",
}


@dataclass
class FASTARecord:
    """Represents a single parsed FASTA record."""
    header: str
    sequence_id: str
    description: str
    raw_sequence: str
    clean_sequence: str  # uppercase, whitespace removed


@dataclass
class ValidationResult:
    """Result of sequence validation."""
    is_valid: bool
    clean_sequence: str
    original_length: int
    clean_length: int
    invalid_characters: dict[str, int]  # char -> count
    ambiguous_bases: dict[str, int]     # IUPAC ambiguous char -> count
    warnings: list[str]
    errors: list[str]
    normalization_notes: list[str]


@dataclass
class SequenceStatistics:
    """Computed statistics for a validated nucleotide sequence."""
    length: int
    a_count: int
    t_count: int
    g_count: int
    c_count: int
    ambiguous_count: int
    gc_percent: float
    at_percent: float
    gc_count: int
    at_count: int
    a_percent: float
    t_percent: float
    g_percent: float
    c_percent: float
    ambiguous_breakdown: dict[str, int]
    sequence_hash: str  # SHA-256 of clean uppercase sequence
    has_ambiguous: bool
    composition_warning: Optional[str]  # e.g. very high GC, very low complexity


def parse_fasta(text: str) -> list[FASTARecord]:
    """
    Parse FASTA-formatted text into records.
    
    Handles:
    - Single or multi-record FASTA
    - Headers with or without description
    - Sequences with line breaks / spaces
    
    Does NOT validate nucleotide content here — that is the job of validate_sequence.
    """
    records: list[FASTARecord] = []
    current_header: Optional[str] = None
    current_seq_lines: list[str] = []

    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_header is not None:
                records.append(_build_fasta_record(current_header, current_seq_lines))
            current_header = line[1:].strip()  # strip leading >
            current_seq_lines = []
        else:
            current_seq_lines.append(line)

    if current_header is not None:
        records.append(_build_fasta_record(current_header, current_seq_lines))

    return records


def _build_fasta_record(header: str, seq_lines: list[str]) -> FASTARecord:
    raw_sequence = "\n".join(seq_lines)
    # sequence_id is the first word of the header
    parts = header.split(None, 1)
    sequence_id = parts[0] if parts else header
    description = parts[1] if len(parts) > 1 else ""
    clean_sequence = "".join(seq_lines).upper().replace(" ", "").replace("\t", "")
    return FASTARecord(
        header=header,
        sequence_id=sequence_id,
        description=description,
        raw_sequence=raw_sequence,
        clean_sequence=clean_sequence,
    )


def detect_input_type(text: str) -> str:
    """
    Returns 'fasta' if text starts with '>', otherwise 'raw'.
    """
    stripped = text.strip()
    if stripped.startswith(">"):
        return "fasta"
    return "raw"


def validate_sequence(raw_input: str, input_type: Optional[str] = None) -> ValidationResult:
    """
    Validate and normalize a nucleotide sequence.
    
    Steps:
    1. Detect FASTA vs raw
    2. Extract sequence content
    3. Normalize (uppercase, strip whitespace)
    4. Character-by-character validation
    5. Produce meaningful warnings/errors
    
    Never silently converts invalid data.
    """
    errors: list[str] = []
    warnings: list[str] = []
    normalization_notes: list[str] = []

    if not raw_input or not raw_input.strip():
        return ValidationResult(
            is_valid=False,
            clean_sequence="",
            original_length=0,
            clean_length=0,
            invalid_characters={},
            ambiguous_bases={},
            warnings=[],
            errors=["No sequence provided. Please enter or upload a nucleotide sequence."],
            normalization_notes=[],
        )

    detected_type = input_type or detect_input_type(raw_input)

    if detected_type == "fasta":
        records = parse_fasta(raw_input)
        if not records:
            return ValidationResult(
                is_valid=False,
                clean_sequence="",
                original_length=len(raw_input),
                clean_length=0,
                invalid_characters={},
                ambiguous_bases={},
                warnings=[],
                errors=["FASTA input detected but no valid records could be parsed. Check that the header line starts with '>'."],
                normalization_notes=[],
            )
        if len(records) > 1:
            warnings.append(
                f"{len(records)} FASTA records detected. Only the first record will be analyzed. "
                "For multi-sequence analysis, process records individually."
            )
        record = records[0]
        sequence_to_validate = record.clean_sequence
        normalization_notes.append(f"FASTA header recognized: '{record.header}'")
        if record.description:
            normalization_notes.append(f"Sequence ID: {record.sequence_id}")
    else:
        # Raw sequence: strip all whitespace, convert to uppercase
        original_length = len(raw_input.replace("\n", "").replace("\r", "").replace(" ", ""))
        cleaned = raw_input.upper().replace("\n", "").replace("\r", "").replace(" ", "").replace("\t", "")
        if cleaned != raw_input.replace("\n", "").replace("\r", "").replace(" ", "").replace("\t", ""):
            normalization_notes.append("Sequence converted to uppercase.")
        sequence_to_validate = cleaned

    original_length = len(raw_input.replace("\n", "").replace("\r", "").replace(" ", "").replace("\t", ""))

    # Character validation — fast C-level path for standard ACGT-only sequences
    invalid_chars: dict[str, int] = {}
    ambiguous: dict[str, int] = {}

    if set(sequence_to_validate) <= STANDARD_BASES:
        clean_sequence = sequence_to_validate
    else:
        valid_seq_chars: list[str] = []
        u_warned = False
        for ch in sequence_to_validate:
            if ch in STANDARD_BASES:
                valid_seq_chars.append(ch)
            elif ch in IUPAC_AMBIGUOUS:
                ambiguous[ch] = ambiguous.get(ch, 0) + 1
                valid_seq_chars.append(ch)
            elif ch in "Uu":
                # RNA uracil — treat as T with warning
                valid_seq_chars.append("T")
                if not u_warned:
                    u_warned = True
                    normalization_notes.append(
                        "Uracil (U) detected and converted to Thymine (T). Input may be RNA; treated as DNA for analysis."
                    )
            else:
                invalid_chars[ch] = invalid_chars.get(ch, 0) + 1

        clean_sequence = "".join(valid_seq_chars)

    if invalid_chars:
        char_list = ", ".join(f"'{c}' (×{n})" for c, n in sorted(invalid_chars.items()))
        errors.append(
            f"Invalid characters found and excluded: {char_list}. "
            "These characters are not valid IUPAC nucleotide codes and cannot be analyzed."
        )

    if ambiguous:
        ambig_list = ", ".join(f"{c} ({IUPAC_CODES.get(c, 'unknown')}, ×{n})" for c, n in sorted(ambiguous.items()))
        warnings.append(
            f"Ambiguous IUPAC nucleotide codes detected: {ambig_list}. "
            "These bases are retained for statistics but cannot be translated to unambiguous codons."
        )

    if not clean_sequence:
        errors.append("After normalization, no valid nucleotide characters remain.")
        return ValidationResult(
            is_valid=False,
            clean_sequence="",
            original_length=original_length,
            clean_length=0,
            invalid_characters=invalid_chars,
            ambiguous_bases=ambiguous,
            warnings=warnings,
            errors=errors,
            normalization_notes=normalization_notes,
        )

    if len(clean_sequence) < 3:
        warnings.append("Sequence is shorter than one codon (< 3 nucleotides). Translation is not meaningful.")

    return ValidationResult(
        is_valid=len(errors) == 0,
        clean_sequence=clean_sequence,
        original_length=original_length,
        clean_length=len(clean_sequence),
        invalid_characters=invalid_chars,
        ambiguous_bases=ambiguous,
        warnings=warnings,
        errors=errors,
        normalization_notes=normalization_notes,
    )


def compute_statistics(clean_sequence: str) -> SequenceStatistics:
    """
    Compute nucleotide composition statistics for a validated, clean sequence.
    
    Input must be uppercase with only valid IUPAC characters.
    """
    seq = clean_sequence.upper()
    length = len(seq)

    a = seq.count("A")
    t = seq.count("T")
    g = seq.count("G")
    c = seq.count("C")
    standard_count = a + t + g + c

    # Count each ambiguous base (skip 11 scans when all bases are standard ACGT)
    ambiguous_breakdown: dict[str, int] = {}
    if standard_count < length:
        for code in IUPAC_AMBIGUOUS:
            cnt = seq.count(code)
            if cnt > 0:
                ambiguous_breakdown[code] = cnt
    ambiguous_count = sum(ambiguous_breakdown.values())

    gc_count = g + c
    at_count = a + t

    # Percentages based on standard bases only (excludes ambiguous)
    # This is the scientifically correct approach
    if standard_count > 0:
        gc_percent = round((gc_count / standard_count) * 100, 2)
        at_percent = round((at_count / standard_count) * 100, 2)
        a_percent = round((a / standard_count) * 100, 2)
        t_percent = round((t / standard_count) * 100, 2)
        g_percent = round((g / standard_count) * 100, 2)
        c_percent = round((c / standard_count) * 100, 2)
    else:
        gc_percent = at_percent = a_percent = t_percent = g_percent = c_percent = 0.0

    # Composition warning heuristics (informational, not definitive)
    composition_warning: Optional[str] = None
    if standard_count > 0:
        if gc_percent > 75:
            composition_warning = (
                f"Unusually high GC content ({gc_percent:.1f}%). "
                "This may indicate a GC-rich organism, a repetitive region, or non-standard input."
            )
        elif gc_percent < 25:
            composition_warning = (
                f"Unusually low GC content ({gc_percent:.1f}%). "
                "This may indicate an AT-rich region or non-standard input."
            )
        # Low complexity check: if one base dominates (> 60%)
        for base, pct in [("A", a_percent), ("T", t_percent), ("G", g_percent), ("C", c_percent)]:
            if pct > 70:
                composition_warning = (
                    f"Low-complexity sequence: {base} comprises {pct:.1f}% of standard bases. "
                    "Biological interpretation may be limited."
                )
                break

    # SHA-256 hash of the clean uppercase sequence for provenance
    sequence_hash = hashlib.sha256(seq.encode()).hexdigest()

    return SequenceStatistics(
        length=length,
        a_count=a,
        t_count=t,
        g_count=g,
        c_count=c,
        ambiguous_count=ambiguous_count,
        gc_percent=gc_percent,
        at_percent=at_percent,
        gc_count=gc_count,
        at_count=at_count,
        a_percent=a_percent,
        t_percent=t_percent,
        g_percent=g_percent,
        c_percent=c_percent,
        ambiguous_breakdown=ambiguous_breakdown,
        sequence_hash=sequence_hash,
        has_ambiguous=ambiguous_count > 0,
        composition_warning=composition_warning,
    )
