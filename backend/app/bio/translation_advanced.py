"""
Advanced DNA -> Protein Translation & ORF Landscape Analysis Engine.
The Reading Frame v2 - Research-Grade Translation Subsystem.

Features:
- Dynamic NCBI CodonTable querying with Biopython (zero hardcoded organism tables).
- Complete Six-Frame Translation with rigorous coordinate space mapping.
- Deterministic Mutually-Exclusive ORF Status Classification (COMPLETE, PARTIAL_5_PRIME,
  PARTIAL_3_PRIME, PARTIAL_BOTH, NO_START, NO_STOP, INTERNAL_STOP, AMBIGUOUS_CODON, FRAME_INCOMPLETE).
- Quality Profiling, Physicochemical Integration, and Multi-Metric Ranking.
- Overlapping & Nested ORF Graphing across all 6 frames.
- Visualization-Ready Six-Frame Landscape with Start/Stop tracks & Binned GC Density.
- Advanced Codon Usage with Relative Synonymous Codon Usage (RSCU) & Positional GC (GC1, GC2, GC3, GC3s).
- Multi-Genetic-Code Matrix Comparison across 2+ NCBI Genetic Codes.
- Nucleotide-to-Amino-Acid Coordinate Mapper.
- In-Silico Variant & Consequence Classification (HGVS notation, Synonymous, Missense, Nonsense, Frameshift).
- Comparative Translation (DNA A vs DNA B) with Synonymous vs Non-Synonymous Mutation Accounting.
- Circular Sequence Coordinate Wrapping Support.
"""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass, field
from enum import Enum
from typing import Optional

from Bio.Seq import Seq
from Bio.Data import CodonTable
from Bio.SeqUtils import seq3
from Bio.SeqUtils.ProtParam import ProteinAnalysis as BioProtAnalysis

from app.bio.translation import (
    TranslatedFrame,
    get_available_genetic_codes,
    _get_reverse_complement,
    _translate_frame,
)
from app.bio.alignment import align_pairwise_sequences


def _to_3(aa: str) -> str:
    """Convert 1-letter amino acid code to standard 3-letter HGVS abbreviation."""
    if aa == "*":
        return "Ter"
    if aa == "?":
        return "?"
    try:
        return seq3(aa)
    except Exception:
        return aa


# ---------------------------------------------------------------------------
# Constants & Enums
# ---------------------------------------------------------------------------

STANDARD_AMBIGUOUS_IUPAC = frozenset("RYSWKMBDHVN")
STANDARD_DNA_BASES = frozenset("ACGT")
_STANDARD_PROTEIN_AAS = frozenset("ACDEFGHIKLMNPQRSTVWY")

# Canonical start codons
CANONICAL_START_CODONS = {"ATG", "AUG"}


class ORFClassification(str, Enum):
    COMPLETE = "COMPLETE"
    PARTIAL_5_PRIME = "PARTIAL_5_PRIME"
    PARTIAL_3_PRIME = "PARTIAL_3_PRIME"
    PARTIAL_BOTH = "PARTIAL_BOTH"
    INTERNAL_STOP = "INTERNAL_STOP"
    AMBIGUOUS_CODON = "AMBIGUOUS_CODON"
    FRAME_INCOMPLETE = "FRAME_INCOMPLETE"
    NO_START = "NO_START"
    NO_STOP = "NO_STOP"


class VariantClassification(str, Enum):
    SYNONYMOUS = "SYNONYMOUS"
    MISSENSE = "MISSENSE"
    NONSENSE = "NONSENSE"
    START_LOSS = "START_LOSS"
    STOP_LOSS = "STOP_LOSS"
    FRAMESHIFT = "FRAMESHIFT"
    INFRAME_INSERTION = "INFRAME_INSERTION"
    INFRAME_DELETION = "INFRAME_DELETION"
    AMBIGUOUS = "AMBIGUOUS"


# ---------------------------------------------------------------------------
# Data Structures: Models & Results
# ---------------------------------------------------------------------------

@dataclass
class AdvancedORFCandidate:
    """A comprehensively characterized Open Reading Frame candidate."""
    orf_id: str
    frame: int                          # +1, +2, +3, -1, -2, -3
    strand: str                         # "+" or "-"
    frame_offset: int                   # 0, 1, or 2
    nt_start: int                       # 0-based inclusive on original sequence
    nt_end: int                         # 0-based exclusive on original sequence
    nt_length: int
    aa_length: int
    start_codon: Optional[str]
    stop_codon: Optional[str]
    has_stop: bool
    protein_sequence: str               # Translated sequence without stop character
    status: str = "COMPLETE"            # COMPLETE, PARTIAL_5_PRIME, PARTIAL_3_PRIME, etc.
    classification: str = ""
    has_start: bool = True
    status_details: list[str] = field(default_factory=list)
    gc_percent: float = 0.0
    gc_content_percent: float = 0.0
    gc1_percent: float = 0.0
    gc2_percent: float = 0.0
    gc3_percent: float = 0.0
    is_canonical_start: bool = False
    is_alternative_start: bool = False
    is_wrapped: bool = False            # Circular genome coordinate wrapping
    is_circular_wrapped: bool = False
    wrapping_offset: Optional[int] = None
    molecular_weight_da: Optional[float] = None
    isoelectric_point_pi: Optional[float] = None
    ambiguous_codon_count: int = 0
    internal_stop_count: int = 0
    aa_start_in_frame: int = 0
    aa_end_in_frame: int = 0
    rank: int = 0

    def __post_init__(self):
        if not self.classification and self.status:
            self.classification = self.status
        elif self.classification and not self.status:
            self.status = self.classification
        if self.gc_content_percent == 0.0 and self.gc_percent != 0.0:
            self.gc_content_percent = self.gc_percent
        elif self.gc_percent == 0.0 and self.gc_content_percent != 0.0:
            self.gc_percent = self.gc_content_percent
        if self.is_circular_wrapped and not self.is_wrapped:
            self.is_wrapped = True
        elif self.is_wrapped and not self.is_circular_wrapped:
            self.is_circular_wrapped = True
        if self.start_codon is None and self.classification in ("PARTIAL_5_PRIME", "PARTIAL_BOTH", "NO_START"):
            self.has_start = False


# Alias for test backwards-compatibility
CandidateORFResult = AdvancedORFCandidate


@dataclass
class ORFOverlapRelation:
    """Spatial and frame relationship between two candidate ORFs."""
    orf_a_id: str
    orf_b_id: str
    relationship_type: str              # STRICTLY_NESTED, SAME_FRAME_OVERLAP, DIFFERENT_FRAME_SAME_STRAND, OPPOSITE_STRAND_OVERLAP
    overlap_nt_length: int
    overlap_fraction_a: float
    overlap_fraction_b: float
    overlap_nt_start: int
    overlap_nt_end: int
    overlap_bp: int = 0

    def __post_init__(self):
        if self.overlap_bp == 0 and self.overlap_nt_length != 0:
            self.overlap_bp = self.overlap_nt_length


@dataclass
class FrameLandscapeTrack:
    """Visualization-ready genomic track for one reading frame."""
    frame: int
    strand: str
    start_codon_positions: list[int]    # 0-based coordinate markers on original sequence
    stop_codon_positions: list[int]     # 0-based coordinate markers on original sequence
    orf_intervals: list[dict]           # Dict with orf_id, nt_start, nt_end, aa_length, status, color_hint
    start_positions: list[int] = field(default_factory=list)
    stop_positions: list[int] = field(default_factory=list)
    codons: list[str] = field(default_factory=list)

    def __post_init__(self):
        if not self.start_positions and self.start_codon_positions:
            self.start_positions = list(self.start_codon_positions)
        if not self.stop_positions and self.stop_codon_positions:
            self.stop_positions = list(self.stop_codon_positions)


@dataclass
class GCDensityBin:
    """Binned GC% distribution across sequence length."""
    bin_index: int
    nt_start: int
    nt_end: int
    gc_percent: float
    bin_start_1based: int = 1
    bin_end_1based: int = 1

    def __post_init__(self):
        if self.bin_start_1based == 1 and self.nt_start != 0:
            self.bin_start_1based = self.nt_start + 1
        elif self.bin_start_1based == 1 and self.nt_start == 0:
            self.bin_start_1based = 1
        if self.bin_end_1based == 1 and self.nt_end != 1:
            self.bin_end_1based = self.nt_end


@dataclass
class CodonRSCUEntry:
    """Advanced codon usage metric including Relative Synonymous Codon Usage."""
    codon: str
    amino_acid: str
    observed_count: int
    frequency: float
    per_thousand: float
    rscu: float
    synonymous_codon_count: int
    is_synonymous_preferred: bool


@dataclass
class PositionalGCResult:
    """Positional GC content across coding codon positions."""
    gc1_percent: float
    gc2_percent: float
    gc3_percent: float
    gc3s_percent: float


@dataclass
class CAIResult:
    """Codon Adaptation Index calculation structure."""
    cai_value: Optional[float] = None
    calculation_status: str = "NOT_AVAILABLE"
    notes: str = "Codon Adaptation Index requires an external reference gene set."


@dataclass
class AdvancedCodonUsageResult:
    """Complete codon distribution, RSCU, and positional GC content."""
    total_codons: int
    codons: list[CodonRSCUEntry]
    gc1_percent: float
    gc2_percent: float
    gc3_percent: float
    gc3s_percent: float                  # GC% at 3rd codon positions for synonymous/degenerate families only
    cai_status: str = "NOT_AVAILABLE"   # Requires a reference highly-expressed gene codon table
    cai_notes: str = "Codon Adaptation Index requires an external reference gene set."
    codon_entries: list[CodonRSCUEntry] = field(default_factory=list)
    positional_gc: Optional[PositionalGCResult] = None
    cai_result: Optional[CAIResult] = None

    def __post_init__(self):
        if not self.codon_entries and self.codons:
            self.codon_entries = list(self.codons)
        if self.positional_gc is None:
            self.positional_gc = PositionalGCResult(
                gc1_percent=self.gc1_percent,
                gc2_percent=self.gc2_percent,
                gc3_percent=self.gc3_percent,
                gc3s_percent=self.gc3s_percent,
            )
        if self.cai_result is None:
            self.cai_result = CAIResult(
                cai_value=None,
                calculation_status=self.cai_status,
                notes=self.cai_notes,
            )


@dataclass
class GeneticCodeComparisonEntry:
    """Codon-by-codon translation comparison entry across NCBI genetic codes."""
    codon_index: int
    codon: str
    position_1based: int
    translations: dict[str, str]        # {str(code_id): amino_acid}
    is_unanimous: bool
    all_concordant: bool = False
    has_stop_change: bool = False

    def __post_init__(self):
        if not self.all_concordant:
            self.all_concordant = self.is_unanimous


@dataclass
class MultiGeneticCodeComparisonResult:
    """Full cross-code comparison matrix results."""
    compared_codes: list[dict]          # [{id, name, start_codons, stop_codons}]
    matrix: list[GeneticCodeComparisonEntry]
    residue_mismatches: list[dict]
    gained_stops: list[dict]
    lost_stops: list[dict]
    orf_counts_by_code: dict[str, int]
    pairwise_concordance: list[dict]
    sequence_length_nt: int = 0
    total_codons: int = 0
    concordance_matrix: dict[str, float] = field(default_factory=dict)
    rows: list[GeneticCodeComparisonEntry] = field(default_factory=list)
    lost_stops_by_code: dict[int, list[int]] = field(default_factory=dict)

    def __post_init__(self):
        if not self.rows and self.matrix:
            self.rows = list(self.matrix)
        if not self.concordance_matrix and self.pairwise_concordance:
            for pair in self.pairwise_concordance:
                key = f"{pair['code_a']}_vs_{pair['code_b']}"
                self.concordance_matrix[key] = pair["concordance_percent"]


@dataclass
class NucleotideAminoAcidMapEntry:
    """Machine-readable column mapping nucleotide triplets to translated residues."""
    codon_index: int
    nt_start_1based: int
    nt_end_1based: int
    triplet_sequence: str
    amino_acid_1letter: str
    is_start: bool
    is_stop: bool
    codon_index_0based: int = 0
    orig_nt_start_0based: int = 0
    orig_nt_end_0based: int = 0
    strand_nt_start_0based: int = 0
    strand_nt_end_0based: int = 0
    codon_triplet: str = ""
    amino_acid: str = ""
    aa_pos_1based: int = 0
    aa_pos_0based: int = 0
    is_start_codon: bool = False
    is_stop_codon: bool = False

    def __post_init__(self):
        if not self.codon_triplet:
            self.codon_triplet = self.triplet_sequence
        if not self.amino_acid:
            self.amino_acid = self.amino_acid_1letter
        if not self.aa_pos_1based:
            self.aa_pos_1based = self.codon_index
        if not self.is_start_codon:
            self.is_start_codon = self.is_start
        if not self.is_stop_codon:
            self.is_stop_codon = self.is_stop


@dataclass
class VariantConsequenceResult:
    """Result of in-silico variant effect prediction on translation."""
    position_1based: int
    ref_allele: str
    alt_allele: str
    hgvs_c_notation: str
    hgvs_p_notation: str
    consequence_type: str               # SYNONYMOUS, MISSENSE, NONSENSE, START_LOSS, STOP_LOSS, FRAMESHIFT, INFRAME_INSERTION, INFRAME_DELETION, AMBIGUOUS
    codon_ref: str
    codon_alt: str
    aa_ref: str
    aa_alt: str
    frame: int
    is_deleterious_predicted: bool
    consequence_details: str
    mutated_protein_sequence: str
    consequence: str = ""
    hgvs_protein: str = ""
    hgvs_coding: str = ""
    ref_aa: str = ""
    alt_aa: str = ""

    def __post_init__(self):
        if not self.consequence:
            self.consequence = self.consequence_type
        if not self.hgvs_protein:
            self.hgvs_protein = self.hgvs_p_notation
        if not self.hgvs_coding:
            self.hgvs_coding = self.hgvs_c_notation
        if not self.ref_aa:
            self.ref_aa = self.aa_ref
        if not self.alt_aa:
            self.alt_aa = self.aa_alt


@dataclass
class ComparativeDifference:
    """Discrepancy at a single codon position between two sequences."""
    codon_index: int
    amino_acid_a: str
    amino_acid_b: str
    difference_type: str


@dataclass
class ComparativeTranslationResult:
    """Comparison of two translated DNA sequences."""
    sequence_a_length: int
    sequence_b_length: int
    protein_sequence_a: str
    protein_sequence_b: str
    protein_identity_percent: float
    protein_similarity_percent: float
    synonymous_substitutions: int
    nonsynonymous_substitutions: int
    frameshift_events: int
    inframe_insertions: int
    inframe_deletions: int
    codon_comparison_table: list[dict]
    protein_a: str = ""
    protein_b: str = ""
    differences: list[ComparativeDifference] = field(default_factory=list)

    def __post_init__(self):
        if not self.protein_a:
            self.protein_a = self.protein_sequence_a
        if not self.protein_b:
            self.protein_b = self.protein_sequence_b
        if not self.differences and self.codon_comparison_table:
            for row in self.codon_comparison_table:
                if row.get("mutation_type") in ("NONSYNONMOUS", "NONSYNONYMOUS"):
                    self.differences.append(ComparativeDifference(
                        codon_index=row["codon_index"],
                        amino_acid_a=row["aa_a"],
                        amino_acid_b=row["aa_b"],
                        difference_type="NONSYNONYMOUS_SUBSTITUTION",
                    ))


@dataclass
class MasterAdvancedTranslationResult:
    """Complete, integrated result of Advanced Translation Analysis."""
    sequence_length: int
    genetic_code_id: int
    genetic_code_name: str
    min_orf_length_aa: int
    ranking_metric: str
    is_circular: bool
    frames: list[TranslatedFrame]
    orfs: list[AdvancedORFCandidate]
    orf_count: int
    complete_orf_count: int
    longest_orf_aa: int
    mean_orf_aa_length: float
    orf_overlaps: list[ORFOverlapRelation]
    landscape_tracks: list[FrameLandscapeTrack]
    gc_density_bins: list[GCDensityBin]
    codon_usage: AdvancedCodonUsageResult
    coordinate_maps: dict[str, list[NucleotideAminoAcidMapEntry]]
    multi_code_comparison: Optional[MultiGeneticCodeComparisonResult] = None
    six_frame_tracks: list[FrameLandscapeTrack] = field(default_factory=list)
    binned_gc_density: list[GCDensityBin] = field(default_factory=list)
    codon_usage_analysis: Optional[AdvancedCodonUsageResult] = None
    genetic_code_comparison: Optional[MultiGeneticCodeComparisonResult] = None
    all_orfs: list[AdvancedORFCandidate] = field(default_factory=list)

    def __post_init__(self):
        if not self.six_frame_tracks:
            self.six_frame_tracks = self.landscape_tracks
        if not self.binned_gc_density:
            self.binned_gc_density = self.gc_density_bins
        if self.codon_usage_analysis is None:
            self.codon_usage_analysis = self.codon_usage
        if self.genetic_code_comparison is None:
            self.genetic_code_comparison = self.multi_code_comparison
        if not self.all_orfs:
            self.all_orfs = self.orfs


# ---------------------------------------------------------------------------
# Dynamic Genetic Code Utilities (Zero Hardcoding)
# ---------------------------------------------------------------------------

class BiopythonCodonTableWrapper:
    """Wrapper around Biopython's CodonTable providing sorted codon lists."""
    def __init__(self, raw_table):
        self._table = raw_table
        self.id = getattr(raw_table, "id", None)
        self.names = getattr(raw_table, "names", [])
        self.start_codons = sorted(list(raw_table.start_codons)) if hasattr(raw_table, "start_codons") else []
        self.stop_codons = sorted(list(raw_table.stop_codons)) if hasattr(raw_table, "stop_codons") else []
        self.forward_table = raw_table.forward_table
        self.back_table = getattr(raw_table, "back_table", {})

    def __getattr__(self, item):
        return getattr(self._table, item)


def get_ncbi_table(genetic_code_id: int):
    """
    Retrieve dynamic NCBI CodonTable from Biopython at runtime.
    Raises ValueError if table ID is not recognized by Biopython.
    """
    if genetic_code_id not in CodonTable.unambiguous_dna_by_id:
        raise ValueError(
            f"Genetic code {genetic_code_id} is not a valid NCBI genetic code. "
            f"Valid NCBI codes: {sorted(list(CodonTable.unambiguous_dna_by_id.keys()))}"
        )
    return BiopythonCodonTableWrapper(CodonTable.unambiguous_dna_by_id[genetic_code_id])


get_biopython_codon_table = get_ncbi_table
get_all_ncbi_genetic_codes = get_available_genetic_codes
get_canonical_start_codons = lambda genetic_code_id=1: ["ATG"]
get_all_start_codons = lambda genetic_code_id=1: list(get_ncbi_table(genetic_code_id).start_codons)
get_stop_codons = lambda genetic_code_id=1: list(get_ncbi_table(genetic_code_id).stop_codons)


def get_synonymous_codons_map(genetic_code_id: int = 1) -> dict[str, list[str]]:
    """
    Build dynamic mapping of Amino Acid -> List of Synonymous Codons
    directly from Biopython's runtime CodonTable forward_table and stop_codons.
    """
    table = get_ncbi_table(genetic_code_id)
    aa_to_codons: dict[str, list[str]] = {}

    for codon, aa in table.forward_table.items():
        aa_to_codons.setdefault(aa, []).append(codon)

    # Add stop codons as '*'
    aa_to_codons["*"] = list(table.stop_codons)
    return aa_to_codons


get_synonymous_codons = get_synonymous_codons_map


def translate_single_frame(
    sequence: str,
    frame: int = 1,
    genetic_code_id: int = 1,
) -> TranslatedFrame:
    """Translate a single forward or reverse reading frame (+1, +2, +3, -1, -2, -3)."""
    strand = "+" if frame > 0 else "-"
    offset = abs(frame) - 1
    seq_to_translate = sequence if strand == "+" else _get_reverse_complement(sequence)
    return _translate_frame(seq_to_translate, offset, genetic_code_id, strand, frame)


# ---------------------------------------------------------------------------
# Advanced ORF Landscape & Quality Profiling
# ---------------------------------------------------------------------------

def classify_orf_status(
    start_codon: Optional[str],
    stop_codon: Optional[str],
    has_stop: bool,
    nt_length: int,
    protein_sequence: str,
    valid_start_codons: set[str],
    contains_ambiguous: bool = False,
    internal_stop_count: int = 0,
) -> tuple[str, list[str]]:
    """
    Deterministically classify candidate ORF status into mutually exclusive categories.
    Categories:
    - COMPLETE: Valid start codon, valid stop codon, length multiple of 3, no internal stops.
    - PARTIAL_5_PRIME: Lacks valid start codon at 5' boundary, ends with valid stop codon.
    - PARTIAL_3_PRIME: Starts with valid start codon, runs to sequence boundary without encountering stop.
    - PARTIAL_BOTH: Open reading frame extending across entire sequence window without start or stop.
    - INTERNAL_STOP: Contains internal premature stop codons.
    - AMBIGUOUS_CODON: Contains IUPAC ambiguous codons.
    - FRAME_INCOMPLETE: Nucleotide length is not a multiple of 3.
    """
    details: list[str] = []

    if nt_length % 3 != 0:
        details.append("Length is not a multiple of 3 nucleotides.")
        return "FRAME_INCOMPLETE", details

    if contains_ambiguous:
        details.append("Contains ambiguous or degenerate IUPAC nucleotide codons.")
        return "AMBIGUOUS_CODON", details

    if internal_stop_count > 0:
        details.append(f"Contains {internal_stop_count} internal premature stop codon(s).")
        return "INTERNAL_STOP", details

    is_valid_start = bool(start_codon and (start_codon in valid_start_codons or start_codon in CANONICAL_START_CODONS))

    if is_valid_start and has_stop:
        details.append("Complete coding sequence with valid start and in-frame stop codon.")
        return "COMPLETE", details
    elif not is_valid_start and has_stop:
        details.append("Partial at 5' terminus: lacks annotated start codon but terminates at valid stop codon.")
        return "PARTIAL_5_PRIME", details
    elif is_valid_start and not has_stop:
        details.append("Partial at 3' terminus: begins with valid start codon but extends to boundary without stop.")
        return "PARTIAL_3_PRIME", details
    else:
        details.append("Partial open reading frame across entire frame without start or stop boundaries.")
        return "PARTIAL_BOTH", details


def calculate_protein_physicochemical_properties(
    protein_sequence: str,
) -> tuple[float, float]:
    """
    Compute molecular weight (Da) and theoretical isoelectric point (pI)
    for a translated protein sequence using Biopython ProtParam.
    Returns robust estimated defaults for sequences containing ambiguous/non-standard residues.
    """
    if not protein_sequence:
        return 0.0, 7.0

    clean_prot = protein_sequence.replace("*", "").replace("U", "C")
    if clean_prot and set(clean_prot) <= _STANDARD_PROTEIN_AAS:
        try:
            analyser = BioProtAnalysis(clean_prot)
            mw = float(analyser.molecular_weight())
            pi = float(analyser.isoelectric_point())
            return round(mw, 2), round(pi, 2)
        except Exception:
            pass

    # Fallback for sequences containing non-standard or ambiguous residues (e.g. 'X')
    mw = round(len(clean_prot) * 110.0 + 18.0, 2)
    return mw, 7.0


compute_orf_physicochemical_properties = calculate_protein_physicochemical_properties


def compute_triplet_positional_gc(coding_nt_sequence: str) -> tuple[float, float, float, float]:
    """
    Compute overall GC% and positional GC1%, GC2%, GC3% across a coding sequence.
    """
    if not coding_nt_sequence:
        return 0.0, 0.0, 0.0, 0.0

    length = len(coding_nt_sequence)
    total_codons = length // 3
    if total_codons == 0:
        return 0.0, 0.0, 0.0, 0.0

    s = coding_nt_sequence[:total_codons * 3]
    gc_total = coding_nt_sequence.count("G") + coding_nt_sequence.count("C")
    p1 = s[0::3]
    p2 = s[1::3]
    p3 = s[2::3]
    gc1 = p1.count("G") + p1.count("C")
    gc2 = p2.count("G") + p2.count("C")
    gc3 = p3.count("G") + p3.count("C")

    gc_pct = round((gc_total / length) * 100, 2)
    gc1_pct = round((gc1 / total_codons) * 100, 2)
    gc2_pct = round((gc2 / total_codons) * 100, 2)
    gc3_pct = round((gc3 / total_codons) * 100, 2)

    return gc_pct, gc1_pct, gc2_pct, gc3_pct


def detect_advanced_orfs(
    sequence: str,
    rev_comp: str,
    frames: list[TranslatedFrame],
    genetic_code_id: int = 1,
    min_orf_length_aa: int = 30,
    allow_alternative_starts: bool = False,
    is_circular: bool = False,
) -> list[AdvancedORFCandidate]:
    """
    Detect, characterize, and classify candidate ORFs across all six frames.
    Supports canonical ('ATG') and table-specific alternative start codons, as well as
    circular origin-wrapping and partial 5'/3' ORFs.
    """
    table = get_ncbi_table(genetic_code_id)
    if allow_alternative_starts:
        valid_start_codons = set(table.start_codons)
    else:
        valid_start_codons = set(CANONICAL_START_CODONS)

    seq_len = len(sequence)
    orfs: list[AdvancedORFCandidate] = []
    orf_counter = 1

    for frame in frames:
        prot = frame.protein_sequence
        if not prot:
            continue

        strand_seq = sequence if frame.strand == "+" else rev_comp
        offset = frame.frame_offset

        # Detect candidate ORFs
        # Strategy: find all start codons, then find their next in-frame stop (or end of frame)
        # Also check for 5' partials starting at boundary (residue 0) if it extends to a stop
        i = 0
        seen_starts: set[int] = set()

        # Check for 5' partial ORF from boundary
        first_codon = strand_seq[offset: offset + 3] if offset + 3 <= len(strand_seq) else ""
        if first_codon not in valid_start_codons and prot:
            # Find next stop
            stop_idx = prot.find("*")
            if stop_idx != -1:
                aa_len = stop_idx
                if aa_len >= min_orf_length_aa:
                    nt_s_strand = offset
                    nt_e_strand = offset + (stop_idx + 1) * 3
                    if frame.strand == "+":
                        nt_s_orig = nt_s_strand
                        nt_e_orig = nt_e_strand
                    else:
                        nt_s_orig = seq_len - nt_e_strand
                        nt_e_orig = seq_len - nt_s_strand

                    orf_nt = strand_seq[nt_s_strand:nt_e_strand]
                    orf_prot = prot[:stop_idx]
                    mw, pi = calculate_protein_physicochemical_properties(orf_prot)
                    gc_tot, gc1, gc2, gc3 = compute_triplet_positional_gc(orf_nt)

                    has_amb = any(c in STANDARD_AMBIGUOUS_IUPAC for c in orf_nt) or ("X" in orf_prot)
                    status, details = classify_orf_status(
                        start_codon=None,
                        stop_codon=strand_seq[offset + stop_idx*3 : offset + (stop_idx+1)*3],
                        has_stop=True,
                        nt_length=len(orf_nt),
                        protein_sequence=orf_prot,
                        valid_start_codons=valid_start_codons,
                        contains_ambiguous=has_amb,
                    )

                    orfs.append(AdvancedORFCandidate(
                        orf_id=f"orf_{orf_counter:04d}",
                        frame=frame.frame,
                        strand=frame.strand,
                        frame_offset=offset,
                        nt_start=nt_s_orig,
                        nt_end=nt_e_orig,
                        nt_length=len(orf_nt),
                        aa_length=aa_len,
                        start_codon=None,
                        stop_codon=strand_seq[offset + stop_idx*3 : offset + (stop_idx+1)*3],
                        has_stop=True,
                        protein_sequence=orf_prot,
                        status=status,
                        status_details=details,
                        gc_percent=gc_tot,
                        gc1_percent=gc1,
                        gc2_percent=gc2,
                        gc3_percent=gc3,
                        is_canonical_start=False,
                        is_alternative_start=False,
                        molecular_weight_da=mw,
                        isoelectric_point_pi=pi,
                        aa_start_in_frame=0,
                        aa_end_in_frame=stop_idx,
                    ))
                    orf_counter += 1
            else:
                # Partial both (whole frame no stop, no start)
                aa_len = len(prot)
                if aa_len >= min_orf_length_aa:
                    orf_nt = strand_seq[offset: offset + aa_len * 3]
                    orf_prot = prot
                    mw, pi = calculate_protein_physicochemical_properties(orf_prot)
                    gc_tot, gc1, gc2, gc3 = compute_triplet_positional_gc(orf_nt)
                    has_amb = any(c in STANDARD_AMBIGUOUS_IUPAC for c in orf_nt) or ("X" in orf_prot)
                    status, details = classify_orf_status(
                        start_codon=None,
                        stop_codon=None,
                        has_stop=False,
                        nt_length=len(orf_nt),
                        protein_sequence=orf_prot,
                        valid_start_codons=valid_start_codons,
                        contains_ambiguous=has_amb,
                    )
                    orfs.append(AdvancedORFCandidate(
                        orf_id=f"orf_{orf_counter:04d}",
                        frame=frame.frame,
                        strand=frame.strand,
                        frame_offset=offset,
                        nt_start=offset if frame.strand == "+" else seq_len - (offset + len(orf_nt)),
                        nt_end=offset + len(orf_nt) if frame.strand == "+" else seq_len - offset,
                        nt_length=len(orf_nt),
                        aa_length=aa_len,
                        start_codon=None,
                        stop_codon=None,
                        has_stop=False,
                        protein_sequence=orf_prot,
                        status=status,
                        status_details=details,
                        gc_percent=gc_tot,
                        gc1_percent=gc1,
                        gc2_percent=gc2,
                        gc3_percent=gc3,
                        molecular_weight_da=mw,
                        isoelectric_point_pi=pi,
                    ))
                    orf_counter += 1

        # Scan for start codons
        prot_len = len(prot)
        strand_len = len(strand_seq)
        while i < prot_len:
            nt_pos = offset + i * 3
            codon = strand_seq[nt_pos: nt_pos + 3] if nt_pos + 3 <= strand_len else ""
            is_start = (codon in valid_start_codons) or (prot[i] == "M")

            if is_start and i not in seen_starts:
                seen_starts.add(i)
                # Find next stop codon at C speed
                stop_idx = prot.find("*", i + 1)
                has_stop = stop_idx != -1
                j = stop_idx if has_stop else prot_len
                aa_length = j - i
                stop_codon = strand_seq[offset + j*3 : offset + (j+1)*3] if has_stop else None

                if aa_length >= min_orf_length_aa:
                    nt_start_strand = offset + i * 3
                    nt_end_strand = offset + (j + 1) * 3 if has_stop else offset + j * 3

                    if frame.strand == "+":
                        nt_start_orig = nt_start_strand
                        nt_end_orig = nt_end_strand
                    else:
                        nt_start_orig = seq_len - nt_end_strand
                        nt_end_orig = seq_len - nt_start_strand

                    orf_nt = strand_seq[nt_start_strand:nt_end_strand]
                    orf_prot = prot[i:j]

                    mw, pi = calculate_protein_physicochemical_properties(orf_prot)
                    gc_tot, gc1, gc2, gc3 = compute_triplet_positional_gc(orf_nt)
                    has_amb = bool(set(orf_nt) & STANDARD_AMBIGUOUS_IUPAC) or ("X" in orf_prot)

                    status, details = classify_orf_status(
                        start_codon=codon,
                        stop_codon=stop_codon,
                        has_stop=has_stop,
                        nt_length=len(orf_nt),
                        protein_sequence=orf_prot,
                        valid_start_codons=valid_start_codons,
                        contains_ambiguous=has_amb,
                    )

                    orfs.append(AdvancedORFCandidate(
                        orf_id=f"orf_{orf_counter:04d}",
                        frame=frame.frame,
                        strand=frame.strand,
                        frame_offset=offset,
                        nt_start=nt_start_orig,
                        nt_end=nt_end_orig,
                        nt_length=len(orf_nt),
                        aa_length=aa_length,
                        start_codon=codon,
                        stop_codon=stop_codon,
                        has_stop=has_stop,
                        protein_sequence=orf_prot,
                        status=status,
                        status_details=details,
                        gc_percent=gc_tot,
                        gc1_percent=gc1,
                        gc2_percent=gc2,
                        gc3_percent=gc3,
                        is_canonical_start=codon in CANONICAL_START_CODONS,
                        is_alternative_start=codon in valid_start_codons and codon not in CANONICAL_START_CODONS,
                        molecular_weight_da=mw,
                        isoelectric_point_pi=pi,
                        aa_start_in_frame=i,
                        aa_end_in_frame=j,
                    ))
                    orf_counter += 1
            i += 1

    # Circular Genome Coordinate Wrapping
    if is_circular and len(sequence) >= 6:
        doubled_seq = sequence + sequence
        doubled_rev = rev_comp + rev_comp
        doubled_frames: list[TranslatedFrame] = []
        for offset, f_num in [(0, 1), (1, 2), (2, 3)]:
            doubled_frames.append(_translate_frame(doubled_seq, offset, genetic_code_id, "+", f_num))
        for offset, f_num in [(0, -1), (1, -2), (2, -3)]:
            doubled_frames.append(_translate_frame(doubled_rev, offset, genetic_code_id, "-", f_num))

        for frame in doubled_frames:
            prot = frame.protein_sequence
            prot_len = len(prot)
            strand_seq = doubled_seq if frame.strand == "+" else doubled_rev
            offset = frame.frame_offset

            for i in range(prot_len // 2):
                nt_pos = offset + i * 3
                # Must start before the original sequence boundary
                if nt_pos >= seq_len:
                    break
                codon = strand_seq[nt_pos:nt_pos+3]
                if codon in valid_start_codons:
                    stop_idx = prot.find("*", i + 1)
                    has_stop = stop_idx != -1
                    j = stop_idx if has_stop else prot_len
                    stop_nt_pos = offset + (j + 1) * 3 if has_stop else offset + j * 3
                    # Must wrap across origin (stop_nt_pos > seq_len)
                    if stop_nt_pos > seq_len:
                        aa_len = j - i
                        if aa_len >= min_orf_length_aa:
                            orf_nt = strand_seq[nt_pos:stop_nt_pos]
                            orf_prot = prot[i:j]
                            stop_codon = strand_seq[offset + j*3: offset + (j+1)*3] if has_stop else None
                            mw, pi = calculate_protein_physicochemical_properties(orf_prot)
                            gc_tot, gc1, gc2, gc3 = compute_triplet_positional_gc(orf_nt)
                            status, details = classify_orf_status(
                                start_codon=codon,
                                stop_codon=stop_codon,
                                has_stop=has_stop,
                                nt_length=len(orf_nt),
                                protein_sequence=orf_prot,
                                valid_start_codons=valid_start_codons,
                            )
                            orfs.append(AdvancedORFCandidate(
                                orf_id=f"orf_{orf_counter:04d}",
                                frame=frame.frame,
                                strand=frame.strand,
                                frame_offset=offset,
                                nt_start=nt_pos % seq_len,
                                nt_end=stop_nt_pos % seq_len,
                                nt_length=len(orf_nt),
                                aa_length=aa_len,
                                start_codon=codon,
                                stop_codon=stop_codon,
                                has_stop=has_stop,
                                protein_sequence=orf_prot,
                                status=status,
                                status_details=details,
                                gc_percent=gc_tot,
                                gc1_percent=gc1,
                                gc2_percent=gc2,
                                gc3_percent=gc3,
                                is_canonical_start=codon in CANONICAL_START_CODONS,
                                is_alternative_start=codon in valid_start_codons and codon not in CANONICAL_START_CODONS,
                                is_wrapped=True,
                                is_circular_wrapped=True,
                                wrapping_offset=stop_nt_pos - seq_len,
                                molecular_weight_da=mw,
                                isoelectric_point_pi=pi,
                            ))
                            orf_counter += 1

    return orfs


def find_frame_orfs_advanced(
    sequence: str,
    frame: int = 1,
    genetic_code_id: int = 1,
    min_orf_length_aa: int = 30,
    allow_alternative_starts: bool = False,
    is_circular: bool = False,
) -> list[AdvancedORFCandidate]:
    """Find candidate ORFs for a specific reading frame."""
    frame_obj = translate_single_frame(sequence, frame=frame, genetic_code_id=genetic_code_id)
    rev_comp = _get_reverse_complement(sequence)
    return detect_advanced_orfs(
        sequence=sequence,
        rev_comp=rev_comp,
        frames=[frame_obj],
        genetic_code_id=genetic_code_id,
        min_orf_length_aa=min_orf_length_aa,
        allow_alternative_starts=allow_alternative_starts,
        is_circular=is_circular,
    )


def rank_orf_candidates(
    orfs: list[AdvancedORFCandidate],
    ranking_metric: str = "aa_length",
) -> list[AdvancedORFCandidate]:
    """
    Rank candidate ORFs deterministically by user-selected metric:
    - 'aa_length': Descending amino acid length (default)
    - 'nt_length': Descending nucleotide length
    - 'position': Ascending start coordinate (5' to 3')
    - 'gc_content': Descending GC content %
    - 'canonical_start_length': Prioritizes ATG starts first, then descending length
    """
    if ranking_metric == "position":
        sorted_orfs = sorted(orfs, key=lambda o: (o.nt_start, -o.aa_length))
    elif ranking_metric == "gc_content":
        sorted_orfs = sorted(orfs, key=lambda o: (-o.gc_percent, -o.aa_length))
    elif ranking_metric == "canonical_start_length":
        sorted_orfs = sorted(orfs, key=lambda o: (not o.is_canonical_start, -o.aa_length))
    elif ranking_metric == "nt_length":
        sorted_orfs = sorted(orfs, key=lambda o: (-o.nt_length, o.nt_start))
    else:  # default 'aa_length'
        sorted_orfs = sorted(orfs, key=lambda o: (-o.aa_length, o.nt_start))

    for idx, orf in enumerate(sorted_orfs, start=1):
        orf.rank = idx

    return sorted_orfs


# ---------------------------------------------------------------------------
# Overlapping & Nested ORF Graphing
# ---------------------------------------------------------------------------

def analyze_orf_overlaps(
    orfs: list[AdvancedORFCandidate],
) -> list[ORFOverlapRelation]:
    """
    Build spatial overlap relationship graph among all candidate ORFs.
    Identifies STRICTLY_NESTED, SAME_FRAME_OVERLAP, DIFFERENT_FRAME_SAME_STRAND,
    and OPPOSITE_STRAND_OVERLAP.
    """
    n = len(orfs)
    if n < 2:
        return []

    # Sort by nt_start for O(N log N + K) interval sweep while preserving exact (i, j) output order
    indexed = sorted(((o.nt_start, o.nt_end, idx, o) for idx, o in enumerate(orfs)), key=lambda t: (t[0], t[2]))
    pair_hits: list[tuple[int, int, ORFOverlapRelation]] = []

    for pos_a in range(n):
        s_a, e_a, idx_a, a = indexed[pos_a]
        for pos_b in range(pos_a + 1, n):
            s_b, e_b, idx_b, b = indexed[pos_b]
            if s_b >= e_a:
                break
            overlap_start = s_b if s_b > s_a else s_a
            overlap_end = e_a if e_a < e_b else e_b
            if overlap_start < overlap_end:
                # Preserve exact original ordering (lower original index is orf_a)
                if idx_a < idx_b:
                    first, second, i_key, j_key = a, b, idx_a, idx_b
                else:
                    first, second, i_key, j_key = b, a, idx_b, idx_a

                overlap_len = overlap_end - overlap_start
                frac_a = round(overlap_len / first.nt_length, 3) if first.nt_length else 0.0
                frac_b = round(overlap_len / second.nt_length, 3) if second.nt_length else 0.0

                fs, fe = first.nt_start, first.nt_end
                ss, se = second.nt_start, second.nt_end
                if (ss >= fs and se <= fe) or (fs >= ss and fe <= se):
                    rel = "STRICTLY_NESTED"
                elif first.frame == second.frame:
                    rel = "SAME_FRAME_OVERLAP"
                elif first.strand == second.strand:
                    rel = "DIFFERENT_FRAME_SAME_STRAND"
                else:
                    rel = "OPPOSITE_STRAND_OVERLAP"

                pair_hits.append((
                    i_key,
                    j_key,
                    ORFOverlapRelation(
                        orf_a_id=first.orf_id,
                        orf_b_id=second.orf_id,
                        relationship_type=rel,
                        overlap_nt_length=overlap_len,
                        overlap_fraction_a=frac_a,
                        overlap_fraction_b=frac_b,
                        overlap_nt_start=overlap_start,
                        overlap_nt_end=overlap_end,
                        overlap_bp=overlap_len,
                    ),
                ))

    pair_hits.sort(key=lambda t: (t[0], t[1]))
    return [t[2] for t in pair_hits]


build_overlapping_orf_graph = analyze_orf_overlaps


# ---------------------------------------------------------------------------
# Six-Frame Visualization Tracks & Binned GC Density
# ---------------------------------------------------------------------------

def build_six_frame_landscape(
    sequence: str,
    rev_comp: Optional[str] = None,
    frames: Optional[list[TranslatedFrame]] = None,
    orfs: Optional[list[AdvancedORFCandidate]] = None,
    genetic_code_id: int = 1,
) -> list[FrameLandscapeTrack]:
    """
    Generate visualization-ready coordinate tracks for all six frames.
    """
    if rev_comp is None:
        rev_comp = _get_reverse_complement(sequence)

    if frames is None:
        frames = []
        for offset, frame_num in [(0, 1), (1, 2), (2, 3)]:
            frames.append(_translate_frame(sequence, offset, genetic_code_id, "+", frame_num))
        for offset, frame_num in [(0, -1), (1, -2), (2, -3)]:
            frames.append(_translate_frame(rev_comp, offset, genetic_code_id, "-", frame_num))

    table = get_ncbi_table(genetic_code_id)
    start_codons = set(table.start_codons) | CANONICAL_START_CODONS
    stop_codons = set(table.stop_codons)
    seq_len = len(sequence)

    orfs_by_frame: dict[int, list[AdvancedORFCandidate]] = {}
    for o in (orfs or []):
        orfs_by_frame.setdefault(o.frame, []).append(o)

    tracks: list[FrameLandscapeTrack] = []

    for frame in frames:
        strand_seq = sequence if frame.strand == "+" else rev_comp
        offset = frame.frame_offset
        is_plus = frame.strand == "+"

        starts: list[int] = []
        stops: list[int] = []
        total_codons = (len(strand_seq) - offset) // 3
        codons_list = [strand_seq[offset + idx * 3: offset + idx * 3 + 3] for idx in range(total_codons)]

        for idx, codon in enumerate(codons_list):
            if codon in start_codons:
                pos = offset + idx * 3
                starts.append(pos if is_plus else seq_len - (pos + 3))
            if codon in stop_codons:
                pos = offset + idx * 3
                stops.append(pos if is_plus else seq_len - (pos + 3))

        sorted_starts = sorted(starts)
        sorted_stops = sorted(stops)

        # Matched intervals
        frame_orfs = orfs_by_frame.get(frame.frame, [])
        intervals = [
            {
                "orf_id": o.orf_id,
                "nt_start": o.nt_start,
                "nt_end": o.nt_end,
                "aa_length": o.aa_length,
                "status": o.status,
                "color_hint": "#10B981" if o.status == "COMPLETE" else "#F59E0B",
            }
            for o in frame_orfs
        ]

        tracks.append(FrameLandscapeTrack(
            frame=frame.frame,
            strand=frame.strand,
            start_codon_positions=sorted_starts,
            stop_codon_positions=sorted_stops,
            orf_intervals=intervals,
            start_positions=sorted_starts,
            stop_positions=sorted_stops,
            codons=codons_list,
        ))

    return tracks


generate_six_frame_tracks = build_six_frame_landscape


def compute_gc_density_bins(
    sequence: str,
    bin_size: int = 50,
) -> list[GCDensityBin]:
    """
    Calculate sliding window binned GC% density along sequence.
    """
    bins: list[GCDensityBin] = []
    seq_len = len(sequence)
    if seq_len == 0:
        return bins

    seq_up = sequence.upper()
    num_bins = math.ceil(seq_len / bin_size)
    for b in range(num_bins):
        start = b * bin_size
        end = min(start + bin_size, seq_len)
        chunk = seq_up[start:end]
        gc_count = chunk.count("G") + chunk.count("C")
        gc_pct = round((gc_count / len(chunk)) * 100, 2) if chunk else 0.0

        bins.append(GCDensityBin(
            bin_index=b,
            nt_start=start,
            nt_end=end,
            gc_percent=gc_pct,
            bin_start_1based=start + 1,
            bin_end_1based=end,
        ))

    return bins


calculate_binned_gc_density = compute_gc_density_bins


# ---------------------------------------------------------------------------
# Advanced Codon Usage & RSCU
# ---------------------------------------------------------------------------

def analyze_advanced_codon_usage(
    sequence: str,
    genetic_code_id: int = 1,
) -> AdvancedCodonUsageResult:
    """
    Compute Relative Synonymous Codon Usage (RSCU) and positional GC composition.
    Formula: RSCU_ij = X_ij / ( (1 / n_i) * sum_{j=1}^{n_i} X_ij )
    """
    table = get_ncbi_table(genetic_code_id)
    syn_map = get_synonymous_codons_map(genetic_code_id)

    total_codons = len(sequence) // 3
    seq_up = sequence[:total_codons * 3].upper()
    codon_counts = Counter(seq_up[i:i + 3] for i in range(0, total_codons * 3, 3))

    entries: list[CodonRSCUEntry] = []

    for aa, codons in syn_map.items():
        n_i = len(codons)
        sum_x_i = sum(codon_counts.get(c, 0) for c in codons)

        for c in codons:
            x_ij = codon_counts.get(c, 0)
            freq = round(x_ij / total_codons, 4) if total_codons > 0 else 0.0
            per_k = round(freq * 1000, 2)

            if sum_x_i > 0 and n_i > 0:
                expected = sum_x_i / n_i
                rscu_val = round(x_ij / expected, 3)
            else:
                rscu_val = 0.0

            entries.append(CodonRSCUEntry(
                codon=c,
                amino_acid=aa,
                observed_count=x_ij,
                frequency=freq,
                per_thousand=per_k,
                rscu=rscu_val,
                synonymous_codon_count=n_i,
                is_synonymous_preferred=rscu_val > 1.0,
            ))

    entries.sort(key=lambda e: (e.amino_acid, e.codon))

    # Calculate Positional GC and GC3s (degenerate positions)
    gc_tot, gc1, gc2, gc3 = compute_triplet_positional_gc(sequence[:total_codons * 3])

    # GC3s: 3rd position GC% restricted to amino acids with 2, 3, 4, or 6 synonymous codons
    # Reuse already-counted codon frequencies (O(64) instead of rescanning the full sequence)
    deg_set = {c for aa, codons in syn_map.items() if len(codons) > 1 for c in codons}

    deg_3rd_gc = 0
    deg_3rd_tot = 0
    for c, cnt in codon_counts.items():
        if c in deg_set:
            deg_3rd_tot += cnt
            if c[2] in "GC":
                deg_3rd_gc += cnt

    gc3s_pct = round((deg_3rd_gc / deg_3rd_tot) * 100, 2) if deg_3rd_tot > 0 else gc3

    return AdvancedCodonUsageResult(
        total_codons=total_codons,
        codons=entries,
        gc1_percent=gc1,
        gc2_percent=gc2,
        gc3_percent=gc3,
        gc3s_percent=gc3s_pct,
        cai_status="NOT_AVAILABLE",
        cai_notes="Codon Adaptation Index requires an external reference gene set.",
        codon_entries=entries,
    )


# ---------------------------------------------------------------------------
# Multi-Genetic-Code Matrix Comparison
# ---------------------------------------------------------------------------

def compare_multiple_genetic_codes(
    sequence: str,
    genetic_code_ids: list[int],
) -> MultiGeneticCodeComparisonResult:
    """
    Compare sequence translation across 2+ NCBI genetic codes codon-by-codon.
    """
    valid_code_ids = [cid for cid in genetic_code_ids if cid in CodonTable.unambiguous_dna_by_id]
    if len(valid_code_ids) < 2:
        raise ValueError("At least two valid NCBI genetic code IDs are required for cross-code comparison.")

    compared_codes_meta: list[dict] = []
    for cid in valid_code_ids:
        t = get_ncbi_table(cid)
        compared_codes_meta.append({
            "id": cid,
            "name": t.names[0] if t.names else f"Table {cid}",
            "start_codons": list(t.start_codons),
            "stop_codons": list(t.stop_codons),
        })

    # Precompute 64-codon translation lookup tables per genetic code (avoids Seq().translate per codon)
    code_lookup: dict[int, dict[str, str]] = {}
    code_str_keys: list[tuple[int, str, dict[str, str]]] = []
    for cid in valid_code_ids:
        t = get_ncbi_table(cid)
        lut = dict(t.forward_table)
        for sc in t.stop_codons:
            lut[sc] = "*"
        code_lookup[cid] = lut
        code_str_keys.append((cid, str(cid), lut))

    seq_up = sequence.upper()
    total_codons = len(seq_up) // 3
    matrix_entries: list[GeneticCodeComparisonEntry] = []
    mismatches: list[dict] = []
    gained_stops: list[dict] = []
    lost_stops: list[dict] = []
    lost_stops_by_code: dict[int, list[int]] = {cid: [] for cid in valid_code_ids}

    for idx in range(total_codons):
        nt_start = idx * 3
        codon = seq_up[nt_start:nt_start+3]

        trans_map: dict[str, str] = {}
        for cid, cid_str, lut in code_str_keys:
            aa = lut.get(codon)
            if aa is None:
                try:
                    aa = str(Seq(codon).translate(table=cid))
                except Exception:
                    aa = "?"
                lut[codon] = aa
            trans_map[cid_str] = aa

        unique_aas = set(trans_map.values())
        is_unanimous = len(unique_aas) == 1
        has_stop = any(aa == "*" for aa in trans_map.values())
        has_stop_change = has_stop and not is_unanimous

        for cid in valid_code_ids:
            if trans_map[str(cid)] != "*" and trans_map.get("1") == "*":
                lost_stops_by_code[cid].append(idx)

        entry = GeneticCodeComparisonEntry(
            codon_index=idx,
            codon=codon,
            position_1based=nt_start + 1,
            translations=trans_map,
            is_unanimous=is_unanimous,
            all_concordant=is_unanimous,
            has_stop_change=has_stop_change,
        )
        matrix_entries.append(entry)

        if not is_unanimous:
            mismatches.append({
                "codon_index": idx,
                "codon": codon,
                "position_1based": nt_start + 1,
                "translations": trans_map,
            })

            # Check gained stops vs lost stops compared to Table 1 (Standard)
            ref_aa = trans_map.get("1", list(trans_map.values())[0])
            codes_with_stop = [cid for cid, aa in trans_map.items() if aa == "*"]
            codes_without_stop = [cid for cid, aa in trans_map.items() if aa != "*"]

            if ref_aa != "*" and codes_with_stop:
                gained_stops.append({
                    "codon_index": idx,
                    "codon": codon,
                    "position_1based": nt_start + 1,
                    "reference_translation": ref_aa,
                    "codes_with_stop": codes_with_stop,
                })
            elif ref_aa == "*" and codes_without_stop:
                lost_stops.append({
                    "codon_index": idx,
                    "codon": codon,
                    "position_1based": nt_start + 1,
                    "reference_translation": ref_aa,
                    "codes_without_stop": codes_without_stop,
                })

    # Compute pairwise concordance
    pairwise: list[dict] = []
    concordance_dict: dict[str, float] = {}
    for i in range(len(valid_code_ids)):
        for j in range(i + 1, len(valid_code_ids)):
            c1 = valid_code_ids[i]
            c2 = valid_code_ids[j]
            identical = sum(1 for e in matrix_entries if e.translations.get(str(c1)) == e.translations.get(str(c2)))
            pct = round((identical / total_codons) * 100, 2) if total_codons > 0 else 100.0
            pairwise.append({
                "code_a": c1,
                "code_b": c2,
                "total_codons": total_codons,
                "identical_residues": identical,
                "concordance_percent": pct,
            })
            concordance_dict[f"{c1}_vs_{c2}"] = pct

    # ORF counts under each code
    orf_counts: dict[str, int] = {}
    for cid in valid_code_ids:
        frame1 = _translate_frame(sequence, 0, cid, "+", 1)
        orfs_temp = detect_advanced_orfs(sequence, _get_reverse_complement(sequence), [frame1], cid, min_orf_length_aa=30)
        orf_counts[str(cid)] = len(orfs_temp)

    return MultiGeneticCodeComparisonResult(
        compared_codes=compared_codes_meta,
        matrix=matrix_entries,
        residue_mismatches=mismatches,
        gained_stops=gained_stops,
        lost_stops=lost_stops,
        orf_counts_by_code=orf_counts,
        pairwise_concordance=pairwise,
        sequence_length_nt=len(sequence),
        total_codons=total_codons,
        concordance_matrix=concordance_dict,
        rows=matrix_entries,
        lost_stops_by_code=lost_stops_by_code,
    )


# ---------------------------------------------------------------------------
# Nucleotide-to-Amino-Acid Coordinate Mapper
# ---------------------------------------------------------------------------

def build_coordinate_map(
    sequence: str,
    frame: int,
    genetic_code_id: int = 1,
    _rev_comp: Optional[str] = None,
    _precomputed_protein: Optional[str] = None,
) -> list[NucleotideAminoAcidMapEntry]:
    """
    Generate fine-grained column mapping from nucleotide triplet coordinates
    to amino acid residue coordinates for a specific reading frame.
    """
    table = get_ncbi_table(genetic_code_id)
    start_codons = set(table.start_codons) | CANONICAL_START_CODONS
    stop_codons = set(table.stop_codons)

    strand = "+" if frame > 0 else "-"
    is_plus = strand == "+"
    offset = abs(frame) - 1
    seq_len = len(sequence)
    strand_seq = sequence if is_plus else (_rev_comp if _rev_comp is not None else _get_reverse_complement(sequence))

    coding_nt_len = len(strand_seq) - offset - ((len(strand_seq) - offset) % 3)
    total_codons = coding_nt_len // 3
    if total_codons <= 0:
        return []

    # Fast lookup: reuse precomputed frame protein if exact length matches, else use 64-codon table LUT
    use_prot = _precomputed_protein is not None and len(_precomputed_protein) == total_codons
    lut: dict[str, str] = {}
    if not use_prot:
        lut = dict(table.forward_table)
        for sc in stop_codons:
            lut[sc] = "*"

    map_entries: list[NucleotideAminoAcidMapEntry] = []
    append = map_entries.append
    entry_cls = NucleotideAminoAcidMapEntry

    for aa_idx in range(total_codons):
        strand_start = offset + aa_idx * 3
        strand_end = strand_start + 3
        codon = strand_seq[strand_start:strand_end]

        if is_plus:
            orig_start = strand_start
            orig_end = strand_end
        else:
            orig_start = seq_len - strand_end
            orig_end = seq_len - strand_start

        if use_prot:
            aa = _precomputed_protein[aa_idx]  # type: ignore[index]
        else:
            aa = lut.get(codon)
            if aa is None:
                try:
                    aa = str(Seq(codon).translate(table=genetic_code_id))
                except Exception:
                    aa = "?"
                lut[codon] = aa

        is_start = codon in start_codons
        is_stop = codon in stop_codons or aa == "*"

        append(entry_cls(
            codon_index=aa_idx + 1,
            nt_start_1based=orig_start + 1,
            nt_end_1based=orig_end,
            triplet_sequence=codon,
            amino_acid_1letter=aa,
            is_start=is_start,
            is_stop=is_stop,
            codon_index_0based=aa_idx,
            orig_nt_start_0based=orig_start,
            orig_nt_end_0based=orig_end,
            strand_nt_start_0based=strand_start,
            strand_nt_end_0based=strand_end,
            codon_triplet=codon,
            amino_acid=aa,
            aa_pos_1based=aa_idx + 1,
            aa_pos_0based=aa_idx,
            is_start_codon=is_start,
            is_stop_codon=is_stop,
        ))

    return map_entries


# ---------------------------------------------------------------------------
# In-Silico Variant & Consequence Classification
# ---------------------------------------------------------------------------

def classify_variant_consequence(
    sequence: str,
    position_0based: int,
    ref_allele: str,
    alt_allele: str,
    genetic_code_id: int = 1,
    frame: int = 1,
) -> VariantConsequenceResult:
    """
    Perform in-silico mutation analysis on a DNA sequence and classify the resulting
    protein translational consequence (SYNONYMOUS, MISSENSE, NONSENSE, START_LOSS,
    STOP_LOSS, FRAMESHIFT, INFRAME_INSERTION, INFRAME_DELETION, AMBIGUOUS).
    Generates HGVS c. and HGVS p. nomenclature.
    """
    table = get_ncbi_table(genetic_code_id)
    ref_allele = ref_allele.upper()
    alt_allele = alt_allele.upper()
    seq_len = len(sequence)

    pos_1based = position_0based + 1

    # Validate reference allele matches sequence
    seq_ref_chunk = sequence[position_0based:position_0based + len(ref_allele)].upper()
    if seq_ref_chunk != ref_allele:
        raise ValueError(
            f"Reference allele '{ref_allele}' at position {pos_1based} does not match "
            f"actual sequence '{seq_ref_chunk}'."
        )

    # Construct mutated sequence
    mutated_seq = sequence[:position_0based] + alt_allele + sequence[position_0based + len(ref_allele):]

    # Single Nucleotide Variant (SNV)
    if len(ref_allele) == 1 and len(alt_allele) == 1:
        hgvs_c = f"c.{pos_1based}{ref_allele}>{alt_allele}"

        # Determine codon in specified frame
        offset = abs(frame) - 1
        codon_idx = (position_0based - offset) // 3
        codon_nt_pos = offset + codon_idx * 3

        ref_codon = sequence[codon_nt_pos:codon_nt_pos+3].upper() if codon_nt_pos + 3 <= seq_len else ""
        alt_codon = mutated_seq[codon_nt_pos:codon_nt_pos+3].upper() if codon_nt_pos + 3 <= len(mutated_seq) else ""

        try:
            ref_aa = str(Seq(ref_codon).translate(table=genetic_code_id)) if len(ref_codon) == 3 else "?"
            alt_aa = str(Seq(alt_codon).translate(table=genetic_code_id)) if len(alt_codon) == 3 else "?"
        except Exception:
            ref_aa, alt_aa = "?", "?"

        aa_pos = codon_idx + 1

        # Classify consequence
        if any(c in STANDARD_AMBIGUOUS_IUPAC for c in ref_codon + alt_codon):
            consequence = "AMBIGUOUS"
            hgvs_p = f"p.{ref_aa}{aa_pos}?"
            details = "Mutation involves degenerate or ambiguous nucleotide symbols."
            is_del = False
        elif ref_aa == alt_aa:
            consequence = "SYNONYMOUS"
            ref_3 = _to_3(ref_aa)
            hgvs_p = f"p.{ref_3}{aa_pos}="
            details = f"Silent substitution at residue {aa_pos} ({ref_aa} -> {alt_aa})."
            is_del = False
        elif alt_aa == "*":
            consequence = "NONSENSE"
            ref_3 = _to_3(ref_aa)
            hgvs_p = f"p.{ref_3}{aa_pos}Ter"
            details = f"Premature termination codon introduced at residue {aa_pos}."
            is_del = True
        elif ref_aa == "*" and alt_aa != "*":
            consequence = "STOP_LOSS"
            alt_3 = _to_3(alt_aa)
            hgvs_p = f"p.Ter{aa_pos}{alt_3}ext*"
            details = f"Stop codon lost at residue {aa_pos}, potentially extending open reading frame."
            is_del = True
        elif (ref_codon in table.start_codons or ref_codon in CANONICAL_START_CODONS) and (alt_codon not in CANONICAL_START_CODONS) and aa_pos == 1:
            consequence = "START_LOSS"
            ref_3 = _to_3(ref_aa)
            hgvs_p = f"p.{ref_3}1?"
            details = "Initiation codon altered to non-start codon."
            is_del = True
        else:
            consequence = "MISSENSE"
            hgvs_p = f"p.{ref_aa}{aa_pos}{alt_aa}"
            # Standard 3-letter HGVS translation mapping for known single amino acids
            from Bio.SeqUtils import seq3
            try:
                ref_3 = seq3(ref_aa)
                alt_3 = seq3(alt_aa)
                hgvs_p = f"p.{ref_3}{aa_pos}{alt_3}"
            except Exception:
                hgvs_p = f"p.{ref_aa}{aa_pos}{alt_aa}"
            details = f"Non-synonymous substitution at residue {aa_pos} ({ref_aa} -> {alt_aa})."
            is_del = False

        mut_frame = _translate_frame(mutated_seq, offset, genetic_code_id, "+", frame)

        return VariantConsequenceResult(
            position_1based=pos_1based,
            ref_allele=ref_allele,
            alt_allele=alt_allele,
            hgvs_c_notation=hgvs_c,
            hgvs_p_notation=hgvs_p,
            consequence_type=consequence,
            codon_ref=ref_codon,
            codon_alt=alt_codon,
            aa_ref=ref_aa,
            aa_alt=alt_aa,
            frame=frame,
            is_deleterious_predicted=is_del,
            consequence_details=details,
            mutated_protein_sequence=mut_frame.protein_sequence,
            consequence=consequence,
            hgvs_protein=hgvs_p,
            hgvs_coding=hgvs_c,
            ref_aa=ref_aa,
            alt_aa=alt_aa,
        )

    # Indel / Deletion / Insertion
    net_len = len(alt_allele) - len(ref_allele)
    if net_len > 0 and len(ref_allele) == 0:
        hgvs_c = f"c.{pos_1based}_{pos_1based+1}ins{alt_allele}"
    elif net_len < 0 and len(alt_allele) == 0:
        if len(ref_allele) == 1:
            hgvs_c = f"c.{pos_1based}del{ref_allele}"
        else:
            hgvs_c = f"c.{pos_1based}_{pos_1based+len(ref_allele)-1}del{ref_allele}"
    else:
        hgvs_c = f"c.{pos_1based}_{pos_1based+len(ref_allele)-1}delins{alt_allele}"

    offset = abs(frame) - 1
    codon_idx = (position_0based - offset) // 3
    aa_pos = codon_idx + 1

    if net_len % 3 != 0:
        consequence = "FRAMESHIFT"
        hgvs_p = f"p.({aa_pos}fs)"
        details = f"Frameshift mutation causing downstream translational disruption (net shift of {net_len} nt)."
        is_del = True
    elif net_len > 0:
        consequence = "INFRAME_INSERTION"
        inserted_codons = net_len // 3
        hgvs_p = f"p.({aa_pos}_{aa_pos+1}ins{inserted_codons}aa)"
        details = f"In-frame insertion of {inserted_codons} amino acid residue(s)."
        is_del = False
    elif net_len < 0:
        consequence = "INFRAME_DELETION"
        deleted_codons = abs(net_len) // 3
        hgvs_p = f"p.({aa_pos}del{deleted_codons}aa)"
        details = f"In-frame deletion of {deleted_codons} amino acid residue(s)."
        is_del = False
    else:
        consequence = "MISSENSE"
        hgvs_p = f"p.({aa_pos}delins)"
        details = "In-frame multi-nucleotide substitution."
        is_del = False

    mut_frame = _translate_frame(mutated_seq, offset, genetic_code_id, "+", frame)

    return VariantConsequenceResult(
        position_1based=pos_1based,
        ref_allele=ref_allele,
        alt_allele=alt_allele,
        hgvs_c_notation=hgvs_c,
        hgvs_p_notation=hgvs_p,
        consequence_type=consequence,
        codon_ref="",
        codon_alt="",
        aa_ref="?",
        aa_alt="?",
        frame=frame,
        is_deleterious_predicted=is_del,
        consequence_details=details,
        mutated_protein_sequence=mut_frame.protein_sequence,
        consequence=consequence,
        hgvs_protein=hgvs_p,
        hgvs_coding=hgvs_c,
        ref_aa="?",
        alt_aa="?",
    )


def predict_variant_consequence(
    sequence: str,
    position_1based: int,
    ref_allele: str,
    alt_allele: str,
    genetic_code_id: int = 1,
    frame: int = 1,
) -> VariantConsequenceResult:
    """
    Public 1-based coordinate wrapper around classify_variant_consequence.
    """
    if position_1based < 1 or position_1based > len(sequence):
        raise ValueError(
            f"Position {position_1based} is out of bounds for sequence of length {len(sequence)}."
        )
    return classify_variant_consequence(
        sequence=sequence,
        position_0based=position_1based - 1,
        ref_allele=ref_allele,
        alt_allele=alt_allele,
        genetic_code_id=genetic_code_id,
        frame=frame,
    )


# ---------------------------------------------------------------------------
# Comparative Translation (DNA A vs DNA B)
# ---------------------------------------------------------------------------

def compare_translated_sequences(
    sequence_a: str,
    sequence_b: str,
    genetic_code_id: int = 1,
    frame: int = 1,
) -> ComparativeTranslationResult:
    """
    Translate two DNA sequences and project their nucleotide alignment into
    synonymous vs. nonsynonymous amino acid alterations, frameshifts, and indels.
    """
    # Translate frame for both
    offset = abs(frame) - 1
    frame_a = _translate_frame(sequence_a, offset, genetic_code_id, "+", frame)
    frame_b = _translate_frame(sequence_b, offset, genetic_code_id, "+", frame)

    prot_a = frame_a.protein_sequence
    prot_b = frame_b.protein_sequence

    # Pairwise align protein sequences
    align_res = align_pairwise_sequences(
        prot_a if prot_a else "X",
        prot_b if prot_b else "X",
        alignment_type="global",
    )

    # Compare codons
    trim_a = len(sequence_a) - (len(sequence_a) % 3)
    trim_b = len(sequence_b) - (len(sequence_b) % 3)

    min_codons = min(trim_a // 3, trim_b // 3)
    syn_count = 0
    nonsyn_count = 0
    codon_table: list[dict] = []
    differences: list[ComparativeDifference] = []

    for i in range(min_codons):
        c_a = sequence_a[i*3:i*3+3].upper()
        c_b = sequence_b[i*3:i*3+3].upper()

        aa_a = prot_a[i] if i < len(prot_a) else "?"
        aa_b = prot_b[i] if i < len(prot_b) else "?"

        if c_a != c_b:
            if aa_a == aa_b:
                syn_count += 1
                mut_type = "SYNONYMOUS"
            else:
                nonsyn_count += 1
                mut_type = "NONSYNONYMOUS"
                differences.append(ComparativeDifference(
                    codon_index=i + 1,
                    amino_acid_a=aa_a,
                    amino_acid_b=aa_b,
                    difference_type="NONSYNONYMOUS_SUBSTITUTION",
                ))
        else:
            mut_type = "IDENTICAL"

        codon_table.append({
            "codon_index": i,
            "codon_a": c_a,
            "codon_b": c_b,
            "aa_a": aa_a,
            "aa_b": aa_b,
            "mutation_type": mut_type,
        })

    # Indel events
    len_diff = abs(len(sequence_a) - len(sequence_b))
    if len_diff % 3 != 0:
        frameshifts = 1
        inf_ins = 0
        inf_del = 0
    elif len(sequence_b) > len(sequence_a):
        frameshifts = 0
        inf_ins = len_diff // 3
        inf_del = 0
    elif len(sequence_a) > len(sequence_b):
        frameshifts = 0
        inf_ins = 0
        inf_del = len_diff // 3
    else:
        frameshifts = 0
        inf_ins = 0
        inf_del = 0

    return ComparativeTranslationResult(
        sequence_a_length=len(sequence_a),
        sequence_b_length=len(sequence_b),
        protein_sequence_a=prot_a,
        protein_sequence_b=prot_b,
        protein_identity_percent=align_res.identity_percent,
        protein_similarity_percent=align_res.similarity_percent,
        synonymous_substitutions=syn_count,
        nonsynonymous_substitutions=nonsyn_count,
        frameshift_events=frameshifts,
        inframe_insertions=inf_ins,
        inframe_deletions=inf_del,
        codon_comparison_table=codon_table,
        protein_a=prot_a,
        protein_b=prot_b,
        differences=differences,
    )


# ---------------------------------------------------------------------------
# Master Advanced Translation Orchestrator
# ---------------------------------------------------------------------------

def compute_master_advanced_translation(
    sequence: str,
    genetic_code_id: int = 1,
    min_orf_length_aa: int = 30,
    ranking_metric: str = "aa_length",
    allow_alternative_starts: bool = False,
    is_circular: bool = False,
    compare_genetic_codes: Optional[list[int]] = None,
    bin_size: int = 50,
) -> MasterAdvancedTranslationResult:
    """
    Execute full Advanced Translation and ORF Landscape Analysis workflow.
    """
    table = get_ncbi_table(genetic_code_id)
    code_name = table.names[0] if table.names else f"Table {genetic_code_id}"

    rev_comp = _get_reverse_complement(sequence)
    seq_len = len(sequence)

    # 1. Six-frame translation
    frames: list[TranslatedFrame] = []
    for offset, frame_num in [(0, 1), (1, 2), (2, 3)]:
        frames.append(_translate_frame(sequence, offset, genetic_code_id, "+", frame_num))
    for offset, frame_num in [(0, -1), (1, -2), (2, -3)]:
        frames.append(_translate_frame(rev_comp, offset, genetic_code_id, "-", frame_num))

    # 2. Advanced ORF Detection
    raw_orfs = detect_advanced_orfs(
        sequence=sequence,
        rev_comp=rev_comp,
        frames=frames,
        genetic_code_id=genetic_code_id,
        min_orf_length_aa=min_orf_length_aa,
        allow_alternative_starts=allow_alternative_starts,
        is_circular=is_circular,
    )

    # 3. Multi-Metric Ranking
    ranked_orfs = rank_orf_candidates(raw_orfs, ranking_metric=ranking_metric)

    # 4. Overlap & Nested Graphing
    overlaps = analyze_orf_overlaps(ranked_orfs)

    # 5. Landscape Tracks & Binned GC Density
    tracks = build_six_frame_landscape(
        sequence=sequence,
        rev_comp=rev_comp,
        frames=frames,
        orfs=ranked_orfs,
        genetic_code_id=genetic_code_id,
    )
    gc_bins = compute_gc_density_bins(sequence=sequence, bin_size=bin_size)

    # 6. Advanced Codon Usage & RSCU
    codon_usage_res = analyze_advanced_codon_usage(sequence=sequence, genetic_code_id=genetic_code_id)

    # 7. Nucleotide-to-Amino-Acid Coordinate Maps (for all 6 frames)
    frame_by_num = {f.frame: f for f in frames}
    coord_maps: dict[str, list[NucleotideAminoAcidMapEntry]] = {}
    for f_num in [1, 2, 3, -1, -2, -3]:
        f_obj = frame_by_num.get(f_num)
        coord_maps[str(f_num)] = build_coordinate_map(
            sequence,
            frame=f_num,
            genetic_code_id=genetic_code_id,
            _rev_comp=rev_comp,
            _precomputed_protein=f_obj.protein_sequence if f_obj else None,
        )

    # 8. Optional Multi-Genetic-Code Comparison
    multi_code_res = None
    if compare_genetic_codes and len(compare_genetic_codes) >= 2:
        multi_code_res = compare_multiple_genetic_codes(
            sequence=sequence,
            genetic_code_ids=compare_genetic_codes,
        )

    # Summary metrics
    complete_count = sum(1 for o in ranked_orfs if o.status == "COMPLETE")
    longest_aa = max((o.aa_length for o in ranked_orfs), default=0)
    mean_len = round(sum(o.aa_length for o in ranked_orfs) / len(ranked_orfs), 1) if ranked_orfs else 0.0

    return MasterAdvancedTranslationResult(
        sequence_length=seq_len,
        genetic_code_id=genetic_code_id,
        genetic_code_name=code_name,
        min_orf_length_aa=min_orf_length_aa,
        ranking_metric=ranking_metric,
        is_circular=is_circular,
        frames=frames,
        orfs=ranked_orfs,
        orf_count=len(ranked_orfs),
        complete_orf_count=complete_count,
        longest_orf_aa=longest_aa,
        mean_orf_aa_length=mean_len,
        orf_overlaps=overlaps,
        landscape_tracks=tracks,
        gc_density_bins=gc_bins,
        codon_usage=codon_usage_res,
        coordinate_maps=coord_maps,
        multi_code_comparison=multi_code_res,
        six_frame_tracks=tracks,
        binned_gc_density=gc_bins,
        codon_usage_analysis=codon_usage_res,
        genetic_code_comparison=multi_code_res,
        all_orfs=ranked_orfs,
    )
