"""
Six-Frame DNA Translation and ORF Detection.

Uses Biopython for all translation logic to ensure scientific correctness.
Genetic codes come directly from the NCBI/Biopython CodonTable — no hard-coding.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import Optional

from Bio.Seq import Seq
from Bio.Data import CodonTable


# ---------------------------------------------------------------------------
# Genetic code catalogue
# ---------------------------------------------------------------------------

def get_available_genetic_codes() -> list[dict]:
    """
    Return all available NCBI genetic codes from Biopython's CodonTable.

    This list is derived at runtime from Biopython, not hard-coded.
    When Biopython updates its tables, this function reflects those updates.
    """
    codes = []
    for table_id, table in CodonTable.unambiguous_dna_by_id.items():
        codes.append({
            "id": table_id,
            "name": table.names[0] if table.names else f"Table {table_id}",
            "names": table.names,
            "start_codons": list(table.start_codons),
            "stop_codons": list(table.stop_codons),
        })
    return sorted(codes, key=lambda x: x["id"])


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

@dataclass
class TranslatedFrame:
    """Result of translating one reading frame."""
    frame: int          # +1, +2, +3, -1, -2, -3
    strand: str         # "+" or "-"
    frame_offset: int   # 0, 1, or 2 (offset into the strand sequence)
    nucleotide_sequence: str   # The strand sequence used for translation
    protein_sequence: str      # Full translation including stop codons as '*'
    length_nt: int             # Length of the nucleotide sequence translated
    length_aa: int             # Length of protein sequence (including stops)
    stop_codon_count: int


@dataclass
class ORFCandidate:
    """A candidate open reading frame detected in a translated frame."""
    frame: int
    strand: str
    frame_offset: int
    # Coordinates on the ORIGINAL input sequence (0-based, inclusive start, exclusive end)
    nt_start: int
    nt_end: int
    nt_length: int
    aa_length: int
    start_codon: str
    stop_codon: Optional[str]  # None if ORF runs to end of sequence without stop
    protein_sequence: str      # Translated sequence WITHOUT stop codon
    has_stop: bool
    # Position within the protein sequence of the translated frame
    aa_start_in_frame: int
    aa_end_in_frame: int


@dataclass
class TranslationResult:
    """Complete result of a six-frame translation."""
    input_sequence: str          # Original clean DNA sequence
    genetic_code_id: int
    genetic_code_name: str
    sequence_length: int
    reverse_complement: str
    frames: list[TranslatedFrame]
    orfs: list[ORFCandidate]
    min_orf_length_aa: int       # The filter used during ORF detection


# ---------------------------------------------------------------------------
# Translation core
# ---------------------------------------------------------------------------

def _get_reverse_complement(sequence: str) -> str:
    """Return the reverse complement of a DNA sequence using Biopython."""
    return str(Seq(sequence).reverse_complement())


def _translate_frame(
    sequence: str,
    offset: int,
    genetic_code_id: int,
    strand: str,
    frame_number: int,
) -> TranslatedFrame:
    """
    Translate a single reading frame.
    
    Args:
        sequence: The strand sequence (forward or reverse complement), uppercase DNA.
        offset: 0, 1, or 2 — where to start reading.
        genetic_code_id: NCBI genetic code table ID.
        strand: "+" or "-"
        frame_number: The canonical frame label (+1/+2/+3 or -1/-2/-3).
    
    Returns a TranslatedFrame.
    """
    # Trim to codon boundary
    coding_seq = sequence[offset:]
    # Trim to multiple of 3
    trim_length = len(coding_seq) - (len(coding_seq) % 3)
    coding_seq = coding_seq[:trim_length]

    if not coding_seq:
        return TranslatedFrame(
            frame=frame_number,
            strand=strand,
            frame_offset=offset,
            nucleotide_sequence=sequence,
            protein_sequence="",
            length_nt=0,
            length_aa=0,
            stop_codon_count=0,
        )

    # Translate using Biopython — to_stop=False so we see all stop positions
    protein = str(Seq(coding_seq).translate(table=genetic_code_id, to_stop=False))

    return TranslatedFrame(
        frame=frame_number,
        strand=strand,
        frame_offset=offset,
        nucleotide_sequence=sequence,
        protein_sequence=protein,
        length_nt=len(coding_seq),
        length_aa=len(protein),
        stop_codon_count=protein.count("*"),
    )


def translate_six_frames(
    sequence: str,
    genetic_code_id: int = 1,
    min_orf_length_aa: int = 30,
) -> TranslationResult:
    """
    Perform six-frame translation on a clean DNA sequence.
    
    Args:
        sequence: Validated, clean, uppercase DNA sequence.
        genetic_code_id: NCBI genetic code ID (default: 1 = Standard).
        min_orf_length_aa: Minimum ORF length in amino acids to report.
    
    Returns a TranslationResult with all six frames and detected ORFs.
    """
    if genetic_code_id not in CodonTable.unambiguous_dna_by_id:
        raise ValueError(
            f"Genetic code {genetic_code_id} is not a recognized NCBI code. "
            f"Available codes: {list(CodonTable.unambiguous_dna_by_id.keys())}"
        )

    table = CodonTable.unambiguous_dna_by_id[genetic_code_id]
    code_name = table.names[0] if table.names else f"Table {genetic_code_id}"

    rev_comp = _get_reverse_complement(sequence)
    seq_len = len(sequence)

    frames: list[TranslatedFrame] = []

    # Forward frames: +1 (offset 0), +2 (offset 1), +3 (offset 2)
    for offset, frame_num in [(0, 1), (1, 2), (2, 3)]:
        frames.append(_translate_frame(sequence, offset, genetic_code_id, "+", frame_num))

    # Reverse frames: -1 (offset 0), -2 (offset 1), -3 (offset 2)
    for offset, frame_num in [(0, -1), (1, -2), (2, -3)]:
        frames.append(_translate_frame(rev_comp, offset, genetic_code_id, "-", frame_num))

    # ORF detection across all frames
    orfs = _detect_orfs(
        sequence=sequence,
        rev_comp=rev_comp,
        frames=frames,
        genetic_code_id=genetic_code_id,
        min_orf_length_aa=min_orf_length_aa,
    )

    return TranslationResult(
        input_sequence=sequence,
        genetic_code_id=genetic_code_id,
        genetic_code_name=code_name,
        sequence_length=seq_len,
        reverse_complement=rev_comp,
        frames=frames,
        orfs=orfs,
        min_orf_length_aa=min_orf_length_aa,
    )


# ---------------------------------------------------------------------------
# ORF Detection
# ---------------------------------------------------------------------------

def _detect_orfs(
    sequence: str,
    rev_comp: str,
    frames: list[TranslatedFrame],
    genetic_code_id: int,
    min_orf_length_aa: int,
) -> list[ORFCandidate]:
    """
    Detect candidate ORFs across all six translated frames.
    
    An ORF is defined as: M (start codon) ... * (stop codon) or end of sequence.
    We detect the longest ORF starting from each methionine.
    
    Returns ORFs sorted by length (longest first).
    """
    table = CodonTable.unambiguous_dna_by_id[genetic_code_id]
    start_codons = set(table.start_codons)
    seq_len = len(sequence)
    orfs: list[ORFCandidate] = []

    for frame in frames:
        prot = frame.protein_sequence
        if not prot:
            continue

        strand_seq = sequence if frame.strand == "+" else rev_comp
        offset = frame.frame_offset

        # Scan protein for start codons
        prot_len = len(prot)
        strand_len = len(strand_seq)
        i = 0
        while i < prot_len:
            # Determine the codon at position i
            nt_pos = offset + i * 3
            codon = strand_seq[nt_pos: nt_pos + 3] if nt_pos + 3 <= strand_len else ""

            if codon in start_codons or prot[i] == "M":
                # Find the next stop codon or end of sequence at C speed
                stop_idx = prot.find("*", i + 1)
                has_stop = stop_idx != -1
                j = stop_idx if has_stop else prot_len
                aa_length = j - i

                if aa_length >= min_orf_length_aa:
                    # Protein is prot[i:j] (no stop codon character)
                    protein_seq = prot[i:j]

                    # Nucleotide coordinates in the strand sequence
                    strand_nt_start = offset + i * 3
                    strand_nt_end = offset + j * 3 + (3 if has_stop else 0)
                    stop_codon_seq = strand_seq[strand_nt_end - 3:strand_nt_end] if has_stop else None

                    # Map back to original sequence coordinates
                    if frame.strand == "+":
                        orig_nt_start = strand_nt_start
                        orig_nt_end = strand_nt_end
                    else:
                        # Reverse complement: coordinates are mirrored
                        orig_nt_start = seq_len - strand_nt_end
                        orig_nt_end = seq_len - strand_nt_start

                    orfs.append(ORFCandidate(
                        frame=frame.frame,
                        strand=frame.strand,
                        frame_offset=frame.frame_offset,
                        nt_start=orig_nt_start,
                        nt_end=orig_nt_end,
                        nt_length=orig_nt_end - orig_nt_start,
                        aa_length=aa_length,
                        start_codon=codon,
                        stop_codon=stop_codon_seq,
                        protein_sequence=protein_seq,
                        has_stop=has_stop,
                        aa_start_in_frame=i,
                        aa_end_in_frame=j,
                    ))

                # Advance past this start codon to find nested ORFs
                i += 1
            else:
                i += 1

    # Sort by amino acid length descending
    orfs.sort(key=lambda o: o.aa_length, reverse=True)
    return orfs


def get_codon_usage(sequence: str, genetic_code_id: int = 1) -> list[dict]:
    """
    Compute codon usage statistics for a coding nucleotide sequence.
    
    Args:
        sequence: In-frame coding sequence (length must be multiple of 3).
        genetic_code_id: NCBI genetic code ID.
    
    Returns list of dicts with codon, amino_acid, count, frequency.
    """
    if len(sequence) % 3 != 0:
        # Trim to codon boundary silently — document in result
        sequence = sequence[: len(sequence) - (len(sequence) % 3)]

    seq_up = sequence.upper()
    codon_counts = Counter(seq_up[i:i + 3] for i in range(0, len(seq_up), 3))
    total_codons = sum(codon_counts.values())

    # Translate each codon using Biopython CodonTable lookup
    table = CodonTable.unambiguous_dna_by_id.get(genetic_code_id)
    fwd_table = table.forward_table if table else {}
    stop_set = set(table.stop_codons) if table else set()

    results = []
    for codon, count in sorted(codon_counts.items()):
        if table:
            if codon in fwd_table:
                aa = fwd_table[codon]
            elif codon in stop_set:
                aa = "*"
            else:
                try:
                    aa = str(Seq(codon).translate(table=genetic_code_id))
                except Exception:
                    aa = "?"
        else:
            aa = "?"

        results.append({
            "codon": codon,
            "amino_acid": aa,
            "count": count,
            "frequency": round(count / total_codons, 4) if total_codons > 0 else 0.0,
            "per_thousand": round((count / total_codons) * 1000, 2) if total_codons > 0 else 0.0,
        })

    return results
