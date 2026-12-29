"""
Advanced Sequence Analysis Engine for The Reading Frame v2.

Provides research-grade nucleotide sequence analytics including:
- Sliding-window composition profiling with zero-denominator safe GC/AT skew
- Configurable K-mer statistical frequency and Observed/Expected ratio analysis
- Information-theoretic sequence complexity (Shannon entropy)
- Low-complexity region detection (homopolymers, STRs/microsatellites, repeated k-mers)
- Thermodynamic melting temperature (Tm) models (Wallace, Marmur-Doty, SantaLucia NN, Schildkraut)
- Molecular weight calculations (ssDNA, dsDNA, ssRNA)
- IUPAC degenerate motif & pattern scanner with flanking context & strand support
- Reverse-complement composition and cryptographic lineage
- In-silico restriction enzyme digestion simulator
"""

from __future__ import annotations

import math
import re
import hashlib
from collections import Counter
from typing import Dict, List, Optional, Tuple
from dataclasses import dataclass

from app.bio.sequence import (
    STANDARD_BASES,
    SequenceStatistics,
    compute_statistics,
)

DNA_COMPLEMENT: Dict[str, str] = {
    "A": "T", "T": "A", "G": "C", "C": "G",
    "U": "A", "a": "t", "t": "a", "g": "c", "c": "g", "u": "a",
    "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
    "B": "V", "D": "H", "H": "D", "V": "B", "N": "N",
}
_DNA_COMP_TRANS = str.maketrans(DNA_COMPLEMENT)
_NON_ACGT_SPLIT_RE = re.compile(r"[^ACGT]+")

def base_reverse_complement(seq: str) -> str:
    """Return the reverse complement of a nucleotide string."""
    return seq.translate(_DNA_COMP_TRANS)[::-1]


# ============================================================================
# IUPAC Degenerate Code Mapping & Regex Conversion
# ============================================================================

IUPAC_DEGENERATE_MAP: Dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "U": "T",  # normalize U to T for DNA regex
    "R": "[AG]",
    "Y": "[CT]",
    "S": "[GC]",
    "W": "[AT]",
    "K": "[GT]",
    "M": "[AC]",
    "B": "[CGT]",
    "D": "[AGT]",
    "H": "[ACT]",
    "V": "[ACG]",
    "N": "[ACGT]",
}


def iupac_to_regex_pattern(motif: str) -> str:
    """
    Converts an IUPAC nucleotide motif (e.g. 'RGYW', 'GAATTC') to a regex pattern.
    """
    clean_motif = motif.upper().strip()
    regex_parts = []
    for char in clean_motif:
        if char in IUPAC_DEGENERATE_MAP:
            regex_parts.append(IUPAC_DEGENERATE_MAP[char])
        else:
            # Fallback for literal characters
            regex_parts.append(re.escape(char))
    return "".join(regex_parts)


# ============================================================================
# 1. Sliding-Window Composition & Skew Analyzer
# ============================================================================

@dataclass
class WindowProfile:
    window_index: int
    start_1based: int
    end_1based: int
    start_0based: int
    end_0based: int
    window_length: int
    a_count: int
    t_count: int
    g_count: int
    c_count: int
    ambiguous_count: int
    gc_percent: Optional[float]
    at_percent: Optional[float]
    gc_skew: Optional[float]  # None if G+C == 0 (Zero-denominator safety)
    at_skew: Optional[float]  # None if A+T == 0 (Zero-denominator safety)
    shannon_entropy: float


@dataclass
class SlidingWindowAnalysis:
    window_size: int
    step_size: int
    total_windows: int
    windows: List[WindowProfile]
    mean_gc_percent: Optional[float]
    mean_at_percent: Optional[float]
    mean_gc_skew: Optional[float]
    mean_at_skew: Optional[float]
    mean_entropy: float
    min_gc_percent: Optional[float]
    max_gc_percent: Optional[float]
    min_gc_skew: Optional[float]
    max_gc_skew: Optional[float]


def calculate_shannon_entropy(seq: str) -> float:
    """
    Computes Shannon entropy H in bits for a sequence across standard DNA bases.
    H = - sum(p_i * log2(p_i)) for p_i > 0
    Maximum possible entropy for 4 equiprobable bases = 2.0 bits.
    """
    length = len(seq)
    if length == 0:
        return 0.0

    counts = Counter(seq.upper())
    log2 = math.log2
    entropy = 0.0
    for count in counts.values():
        if count > 0:
            p = count / length
            entropy -= p * log2(p)

    return round(entropy, 4)


def analyze_sliding_window(
    sequence: str,
    window_size: int = 100,
    step_size: int = 20,
) -> SlidingWindowAnalysis:
    """
    Performs sliding-window composition profiling with zero-denominator safe GC/AT skew.
    """
    seq_len = len(sequence)
    if seq_len == 0:
        return SlidingWindowAnalysis(
            window_size=window_size,
            step_size=step_size,
            total_windows=0,
            windows=[],
            mean_gc_percent=None,
            mean_at_percent=None,
            mean_gc_skew=None,
            mean_at_skew=None,
            mean_entropy=0.0,
            min_gc_percent=None,
            max_gc_percent=None,
            min_gc_skew=None,
            max_gc_skew=None,
        )

    # If sequence is shorter than window_size, evaluate the whole sequence as a single window
    effective_window = min(window_size, seq_len) if window_size > 0 else seq_len
    effective_step = max(1, step_size)

    upper_seq = sequence.upper()
    windows: List[WindowProfile] = []

    start_0 = 0
    idx = 0

    while start_0 < seq_len:
        end_0 = min(start_0 + effective_window, seq_len)
        subseq = upper_seq[start_0:end_0]
        w_len = len(subseq)

        a = subseq.count("A")
        t = subseq.count("T")
        g = subseq.count("G")
        c = subseq.count("C")
        ambig = w_len - (a + t + g + c)

        standard_sum = a + t + g + c
        gc_sum = g + c
        at_sum = a + t

        # Zero-denominator protection for GC/AT Percent
        gc_pct = round((gc_sum / standard_sum) * 100.0, 2) if standard_sum > 0 else None
        at_pct = round((at_sum / standard_sum) * 100.0, 2) if standard_sum > 0 else None

        # Zero-denominator protection for Skew
        # When G+C == 0 or A+T == 0, skew is strictly None (NOT_CALCULABLE)
        gc_skew = round((g - c) / gc_sum, 4) if gc_sum > 0 else None
        at_skew = round((a - t) / at_sum, 4) if at_sum > 0 else None

        if ambig == 0:
            ent = 0.0
            for cnt in (a, t, g, c):
                if cnt > 0:
                    p = cnt / w_len
                    ent -= p * math.log2(p)
            entropy = round(ent, 4)
        else:
            entropy = calculate_shannon_entropy(subseq)

        windows.append(WindowProfile(
            window_index=idx,
            start_1based=start_0 + 1,
            end_1based=end_0,
            start_0based=start_0,
            end_0based=end_0,
            window_length=w_len,
            a_count=a,
            t_count=t,
            g_count=g,
            c_count=c,
            ambiguous_count=ambig,
            gc_percent=gc_pct,
            at_percent=at_pct,
            gc_skew=gc_skew,
            at_skew=at_skew,
            shannon_entropy=entropy,
        ))

        idx += 1
        if end_0 >= seq_len:
            break
        start_0 += effective_step

    # Aggregates
    valid_gc_pcts = [w.gc_percent for w in windows if w.gc_percent is not None]
    valid_at_pcts = [w.at_percent for w in windows if w.at_percent is not None]
    valid_gc_skews = [w.gc_skew for w in windows if w.gc_skew is not None]
    valid_at_skews = [w.at_skew for w in windows if w.at_skew is not None]
    entropies = [w.shannon_entropy for w in windows]

    mean_gc = round(sum(valid_gc_pcts) / len(valid_gc_pcts), 2) if valid_gc_pcts else None
    mean_at = round(sum(valid_at_pcts) / len(valid_at_pcts), 2) if valid_at_pcts else None
    mean_gc_skew = round(sum(valid_gc_skews) / len(valid_gc_skews), 4) if valid_gc_skews else None
    mean_at_skew = round(sum(valid_at_skews) / len(valid_at_skews), 4) if valid_at_skews else None
    mean_entropy = round(sum(entropies) / len(entropies), 4) if entropies else 0.0

    return SlidingWindowAnalysis(
        window_size=window_size,
        step_size=step_size,
        total_windows=len(windows),
        windows=windows,
        mean_gc_percent=mean_gc,
        mean_at_percent=mean_at,
        mean_gc_skew=mean_gc_skew,
        mean_at_skew=mean_at_skew,
        mean_entropy=mean_entropy,
        min_gc_percent=min(valid_gc_pcts) if valid_gc_pcts else None,
        max_gc_percent=max(valid_gc_pcts) if valid_gc_pcts else None,
        min_gc_skew=min(valid_gc_skews) if valid_gc_skews else None,
        max_gc_skew=max(valid_gc_skews) if valid_gc_skews else None,
    )


# ============================================================================
# 2. K-mer Frequency & Statistical Profiling
# ============================================================================

@dataclass
class KMerStat:
    kmer: str
    length: int
    observed_count: int
    frequency: float
    expected_probability: float
    expected_count: float
    observed_expected_ratio: Optional[float]


@dataclass
class KMerLengthProfile:
    k: int
    total_valid_kmers: int
    unique_kmers_observed: int
    possible_kmers_count: int
    kmers: List[KMerStat]
    cpg_observed_expected_ratio: Optional[float] = None  # Specifically tracked for k=2


@dataclass
class KMerAnalysisResult:
    k_values: List[int]
    exclude_ambiguous: bool
    profiles: Dict[str, KMerLengthProfile]


def analyze_kmers(
    sequence: str,
    k_values: Optional[List[int]] = None,
    exclude_ambiguous: bool = True,
) -> KMerAnalysisResult:
    """
    Computes k-mer frequencies, expected frequencies based on single-nucleotide
    probabilities, and Observed/Expected ratios (e.g. for CpG island detection).
    """
    if k_values is None:
        k_values = [1, 2, 3]

    clean_seq = sequence.upper()
    seq_len = len(clean_seq)

    # Calculate single base frequencies for background probability model
    a_cnt = clean_seq.count("A")
    t_cnt = clean_seq.count("T")
    g_cnt = clean_seq.count("G")
    c_cnt = clean_seq.count("C")
    std_total = a_cnt + t_cnt + g_cnt + c_cnt

    base_probs = {
        "A": (a_cnt / std_total) if std_total > 0 else 0.25,
        "T": (t_cnt / std_total) if std_total > 0 else 0.25,
        "G": (g_cnt / std_total) if std_total > 0 else 0.25,
        "C": (c_cnt / std_total) if std_total > 0 else 0.25,
    }

    profiles: Dict[str, KMerLengthProfile] = {}

    valid_chunks = _NON_ACGT_SPLIT_RE.split(clean_seq) if exclude_ambiguous else [clean_seq]

    for k in k_values:
        if k < 1 or k > 6 or seq_len < k:
            continue

        if k == 1 and exclude_ambiguous:
            counts: Dict[str, int] = {}
            for base_ch, base_cnt in (("A", a_cnt), ("T", t_cnt), ("G", g_cnt), ("C", c_cnt)):
                if base_cnt > 0:
                    counts[base_ch] = base_cnt
            total_valid = std_total
        else:
            counts = Counter()
            for chunk in valid_chunks:
                clen = len(chunk)
                if clen >= k:
                    counts.update(chunk[i:i + k] for i in range(clen - k + 1))
            total_valid = sum(counts.values())

        kmer_stats: List[KMerStat] = []
        cpg_ratio: Optional[float] = None

        for kmer, count in sorted(counts.items(), key=lambda x: (-x[1], x[0])):
            freq = round(count / total_valid, 6) if total_valid > 0 else 0.0

            # Expected probability = product of constituent base probabilities
            exp_prob = 1.0
            for b in kmer:
                exp_prob *= base_probs.get(b, 0.25)

            exp_count = round(exp_prob * total_valid, 4)
            oe_ratio = round(count / exp_count, 4) if exp_count > 0 else None

            if k == 2 and kmer == "CG":
                cpg_ratio = oe_ratio

            kmer_stats.append(KMerStat(
                kmer=kmer,
                length=k,
                observed_count=count,
                frequency=freq,
                expected_probability=round(exp_prob, 6),
                expected_count=exp_count,
                observed_expected_ratio=oe_ratio,
            ))

        profiles[str(k)] = KMerLengthProfile(
            k=k,
            total_valid_kmers=total_valid,
            unique_kmers_observed=len(counts),
            possible_kmers_count=4 ** k,
            kmers=kmer_stats,
            cpg_observed_expected_ratio=cpg_ratio,
        )

    return KMerAnalysisResult(
        k_values=k_values,
        exclude_ambiguous=exclude_ambiguous,
        profiles=profiles,
    )


# ============================================================================
# 3. Information-Theoretic Sequence Complexity & Entropy
# ============================================================================

@dataclass
class SequenceEntropyProfile:
    whole_sequence_entropy_bits: float
    max_possible_entropy_bits: float  # 2.0 bits for 4 DNA bases
    normalized_entropy: float  # H / H_max in [0.0, 1.0]
    alphabet_size: int
    unique_symbols_observed: int
    symbol_probabilities: Dict[str, float]
    sliding_window_entropy_mean: float


def compute_sequence_entropy(
    sequence: str,
    window_size: int = 100,
    step_size: int = 20,
    _precomputed_sliding_window: Optional[SlidingWindowAnalysis] = None,
) -> SequenceEntropyProfile:
    """
    Computes full information-theoretic entropy metrics for the sequence.
    """
    clean_seq = sequence.upper()
    seq_len = len(clean_seq)

    if seq_len == 0:
        return SequenceEntropyProfile(
            whole_sequence_entropy_bits=0.0,
            max_possible_entropy_bits=2.0,
            normalized_entropy=0.0,
            alphabet_size=4,
            unique_symbols_observed=0,
            symbol_probabilities={},
            sliding_window_entropy_mean=0.0,
        )

    counts = Counter(clean_seq)
    probs = {b: round(c / seq_len, 6) for b, c in counts.items()}

    log2 = math.log2
    ent = 0.0
    for c in counts.values():
        if c > 0:
            p = c / seq_len
            ent -= p * log2(p)
    whole_entropy = round(ent, 4)
    max_entropy = 2.0  # log2(4) for ACGT
    norm_entropy = round(min(1.0, whole_entropy / max_entropy), 4)

    sw = (
        _precomputed_sliding_window
        if _precomputed_sliding_window is not None
        else analyze_sliding_window(clean_seq, window_size=window_size, step_size=step_size)
    )

    return SequenceEntropyProfile(
        whole_sequence_entropy_bits=whole_entropy,
        max_possible_entropy_bits=max_entropy,
        normalized_entropy=norm_entropy,
        alphabet_size=4,
        unique_symbols_observed=len(counts),
        symbol_probabilities=probs,
        sliding_window_entropy_mean=sw.mean_entropy,
    )


# ============================================================================
# 4. Low-Complexity & Repetition Analysis
# ============================================================================

@dataclass
class HomopolymerRun:
    base: str
    start_1based: int
    end_1based: int
    length: int
    sequence: str


@dataclass
class ShortTandemRepeat:
    unit: str
    unit_length: int
    repeat_count: int
    start_1based: int
    end_1based: int
    full_sequence: str

    @property
    def unit_sequence(self) -> str:
        return self.unit


@dataclass
class RepeatedKMer:
    kmer: str
    length: int
    occurrences_count: int
    positions_1based: List[int]


@dataclass
class LowComplexityAnalysis:
    homopolymers: List[HomopolymerRun]
    short_tandem_repeats: List[ShortTandemRepeat]
    repeated_kmers: List[RepeatedKMer]
    total_low_complexity_bases: int
    low_complexity_percent: float


def detect_low_complexity_and_repeats(
    sequence: str,
    min_homopolymer_length: int = 4,
    min_str_repeats: int = 3,
    max_str_unit_length: int = 6,
) -> LowComplexityAnalysis:
    """
    Detects homopolymers, Short Tandem Repeats (STRs / microsatellites),
    and prominent repeated oligonucleotides.
    """
    clean_seq = sequence.upper()
    seq_len = len(clean_seq)
    if seq_len == 0:
        return LowComplexityAnalysis(
            homopolymers=[],
            short_tandem_repeats=[],
            repeated_kmers=[],
            total_low_complexity_bases=0,
            low_complexity_percent=0.0,
        )

    low_complexity_mask = [False] * seq_len

    # 1. Homopolymers: identical base runs >= min_homopolymer_length
    homopolymers: List[HomopolymerRun] = []
    i = 0
    while i < seq_len:
        base = clean_seq[i]
        start_0 = i
        while i < seq_len and clean_seq[i] == base:
            i += 1
        run_len = i - start_0
        if run_len >= min_homopolymer_length:
            homopolymers.append(HomopolymerRun(
                base=base,
                start_1based=start_0 + 1,
                end_1based=i,
                length=run_len,
                sequence=clean_seq[start_0:i],
            ))
            for k in range(start_0, i):
                low_complexity_mask[k] = True

    # 2. Short Tandem Repeats (STRs): period 1..6, repeats >= 3
    # Use non-overlapping greedy scanning from shortest unit to longest unit
    strs: List[ShortTandemRepeat] = []

    # We scan for units of length 1 to max_str_unit_length
    pos = 0
    while pos < seq_len:
        best_match = None
        for unit_len in range(1, max_str_unit_length + 1):
            if pos + unit_len * min_str_repeats > seq_len:
                continue
            unit = clean_seq[pos:pos+unit_len]
            # Fast rejection: must repeat at least twice before checking primitive unit or counting
            if clean_seq[pos + unit_len:pos + unit_len * 2] != unit:
                continue
            # Check if unit is composed of a smaller sub-unit (primitive unit check)
            if unit_len > 1:
                is_primitive = True
                for sub_len in range(1, unit_len):
                    if unit_len % sub_len == 0:
                        sub_unit = unit[:sub_len]
                        if sub_unit * (unit_len // sub_len) == unit:
                            is_primitive = False
                            break
                if not is_primitive:
                    continue

            # Count consecutive repeats (already verified first 2 copies match)
            repeats = 2
            curr = pos + unit_len * 2
            while curr + unit_len <= seq_len and clean_seq[curr:curr+unit_len] == unit:
                repeats += 1
                curr += unit_len

            if repeats >= min_str_repeats:
                # Candidate found
                span_len = repeats * unit_len
                if best_match is None or span_len > (best_match[1] * best_match[2]):
                    best_match = (unit, unit_len, repeats, pos, curr)

        if best_match:
            unit, u_len, rep_cnt, s_0, e_0 = best_match
            # Only record if not redundant with homopolymer of unit_len == 1
            strs.append(ShortTandemRepeat(
                unit=unit,
                unit_length=u_len,
                repeat_count=rep_cnt,
                start_1based=s_0 + 1,
                end_1based=e_0,
                full_sequence=clean_seq[s_0:e_0],
            ))
            for k in range(s_0, e_0):
                low_complexity_mask[k] = True
            pos = e_0
        else:
            pos += 1

    # 3. Repeated K-mers (k=6 by default, occurrences >= 2)
    repeated_kmers: List[RepeatedKMer] = []
    if seq_len >= 6:
        k_val = 6
        kmer_pos_map: Dict[str, List[int]] = {}
        # Fast-path when whole sequence is standard ACGT (no per-base generator check)
        if clean_seq.count("A") + clean_seq.count("T") + clean_seq.count("G") + clean_seq.count("C") == seq_len:
            for idx in range(seq_len - k_val + 1):
                kmer = clean_seq[idx:idx+k_val]
                lst = kmer_pos_map.get(kmer)
                if lst is None:
                    kmer_pos_map[kmer] = [idx + 1]
                else:
                    lst.append(idx + 1)
        else:
            for m in re.finditer(r"[ACGT]{6,}", clean_seq):
                seg = m.group(0)
                base_off = m.start() + 1
                for rel in range(len(seg) - k_val + 1):
                    kmer = seg[rel:rel+k_val]
                    lst = kmer_pos_map.get(kmer)
                    if lst is None:
                        kmer_pos_map[kmer] = [base_off + rel]
                    else:
                        lst.append(base_off + rel)

        for kmer, positions in sorted(kmer_pos_map.items(), key=lambda x: (-len(x[1]), x[0])):
            if len(positions) >= 2:
                repeated_kmers.append(RepeatedKMer(
                    kmer=kmer,
                    length=k_val,
                    occurrences_count=len(positions),
                    positions_1based=positions,
                ))

    total_lc_bases = sum(low_complexity_mask)
    lc_pct = round((total_lc_bases / seq_len) * 100.0, 2)

    return LowComplexityAnalysis(
        homopolymers=homopolymers,
        short_tandem_repeats=strs,
        repeated_kmers=repeated_kmers[:50],  # top 50
        total_low_complexity_bases=total_lc_bases,
        low_complexity_percent=lc_pct,
    )


# ============================================================================
# 5. DNA Thermodynamics (Melting Temperature, Tm) Calculator
# ============================================================================

# SantaLucia (1998) Unified Nearest-Neighbor Parameters (in 1 M NaCl)
# dH in kcal/mol, dS in cal/(mol*K)
SANTALUCIA_NN_PARAMS: Dict[str, Tuple[float, float]] = {
    "AA": (-7.9, -22.2),
    "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4),
    "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7),
    "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4),
    "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0),
    "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2),
    "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2),
    "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9),
    "CC": (-8.0, -19.9),
}


@dataclass
class ThermodynamicAnalysis:
    sequence_length: int
    gc_percent: float
    salt_na_mm: float
    primer_concentration_nm: float
    wallace_rule_tm: float
    marmur_doty_tm: float
    santalucia_nn_tm: Optional[float]
    schildkraut_tm: float
    delta_h_kcal_mol: Optional[float]
    delta_s_cal_mol_k: Optional[float]
    delta_g_kcal_mol_37c: Optional[float]
    primary_recommended_tm: float
    recommendation_rationale: str

    @property
    def tm_wallace_c(self) -> float:
        return self.wallace_rule_tm

    @property
    def tm_marmur_doty_c(self) -> float:
        return self.marmur_doty_tm

    @property
    def tm_santalucia_c(self) -> Optional[float]:
        return self.santalucia_nn_tm

    @property
    def tm_schildkraut_c(self) -> float:
        return self.schildkraut_tm

    @property
    def delta_s_cal_k_mol(self) -> Optional[float]:
        return self.delta_s_cal_mol_k

    @property
    def delta_g_37_kcal_mol(self) -> Optional[float]:
        return self.delta_g_kcal_mol_37c


def calculate_thermodynamics(
    sequence: str,
    salt_na_mm: float = 50.0,
    primer_conc_nm: float = 250.0,
) -> ThermodynamicAnalysis:
    """
    Computes DNA melting temperatures using:
    1. Wallace Rule (short oligos <= 14 nt)
    2. Marmur-Doty / Chester (longer sequences)
    3. SantaLucia (1998) Unified Nearest-Neighbor model with salt correction
    4. Schildkraut & Lifson empirical salt-adjusted formula
    """
    clean_seq = sequence.upper()
    seq_len = len(clean_seq)

    a = clean_seq.count("A")
    t = clean_seq.count("T")
    g = clean_seq.count("G")
    c = clean_seq.count("C")
    std_total = a + t + g + c

    gc_pct = (g + c) / std_total * 100.0 if std_total > 0 else 0.0

    # 1. Wallace Rule: Tm = 2*(A+T) + 4*(G+C)
    wallace_tm = round(2.0 * (a + t) + 4.0 * (g + c), 2)

    # 2. Marmur-Doty / Chester: Tm = 64.9 + 41 * (G+C - 16.4) / (A+T+G+C)
    if std_total > 0:
        marmur_doty_tm = round(64.9 + 41.0 * ((g + c) - 16.4) / std_total, 2)
    else:
        marmur_doty_tm = 0.0

    # 4. Schildkraut & Lifson (1965): Tm = 81.5 + 16.6*log10([Na+]) + 0.41*(%GC) - 675/L
    na_molar = salt_na_mm / 1000.0
    if na_molar > 0 and seq_len > 0:
        schildkraut_tm = round(81.5 + 16.6 * math.log10(na_molar) + 0.41 * gc_pct - (675.0 / seq_len), 2)
    else:
        schildkraut_tm = 0.0

    # 3. SantaLucia (1998) Nearest-Neighbor Model
    # Applicable if sequence contains only standard ACGT and length >= 2
    is_standard = (std_total == seq_len)
    santalucia_tm: Optional[float] = None
    delta_h: Optional[float] = None
    delta_s: Optional[float] = None
    delta_g_37: Optional[float] = None

    if is_standard and seq_len >= 2:
        dh_sum = 0.0
        ds_sum = 0.0

        # Sum of NN dinucleotide steps via Counter over overlapping pairs
        di_counts = Counter(clean_seq[i:i + 2] for i in range(seq_len - 1))
        for pair, cnt in di_counts.items():
            params = SANTALUCIA_NN_PARAMS.get(pair)
            if params is not None:
                dh_sum += params[0] * cnt
                ds_sum += params[1] * cnt

        # Initiation with terminal G-C (+0.1 kcal/mol, -2.8 cal/(mol*K)) or A-T (+2.3 kcal/mol, +4.1 cal/(mol*K))
        term_5 = clean_seq[0]
        term_3 = clean_seq[-1]

        for term in [term_5, term_3]:
            if term in ("G", "C"):
                dh_sum += 0.1
                ds_sum += -2.8
            elif term in ("A", "T"):
                dh_sum += 2.3
                ds_sum += 4.1

        # Salt correction for entropy: dS(salt) = 0.368 * (N - 1) * ln([Na+])
        if na_molar > 0:
            ds_sum += 0.368 * (seq_len - 1) * math.log(na_molar)

        # Primer concentration in Molar (default 250 nM = 2.5e-7 M)
        ct_molar = primer_conc_nm * 1e-9
        r_const = 1.9872  # cal / (mol * K)

        # For non-self-complementary oligonucleotides: CT/4
        # Tm = dH * 1000 / (dS + R * ln(CT/4)) - 273.15
        denom = ds_sum + r_const * math.log(ct_molar / 4.0)
        if denom != 0:
            tm_kelvin = (dh_sum * 1000.0) / denom
            santalucia_tm = round(tm_kelvin - 273.15, 2)
            delta_h = round(dh_sum, 2)
            delta_s = round(ds_sum, 2)
            # delta G at 37 C (310.15 K) in kcal/mol = dH - T * dS/1000
            delta_g_37 = round(dh_sum - (310.15 * ds_sum / 1000.0), 2)

    # Primary recommendation rationale
    if seq_len <= 14:
        primary_tm = wallace_tm
        rationale = "Wallace Rule recommended for short oligonucleotides (<= 14 bp)."
    elif santalucia_tm is not None:
        primary_tm = santalucia_tm
        rationale = f"SantaLucia (1998) Nearest-Neighbor thermodynamic model recommended for standard DNA duplexes (Salt={salt_na_mm}mM, Primer={primer_conc_nm}nM)."
    else:
        primary_tm = marmur_doty_tm
        rationale = "Marmur-Doty formula recommended for longer sequences with ambiguous bases."

    return ThermodynamicAnalysis(
        sequence_length=seq_len,
        gc_percent=round(gc_pct, 2),
        salt_na_mm=salt_na_mm,
        primer_concentration_nm=primer_conc_nm,
        wallace_rule_tm=wallace_tm,
        marmur_doty_tm=marmur_doty_tm,
        santalucia_nn_tm=santalucia_tm,
        schildkraut_tm=schildkraut_tm,
        delta_h_kcal_mol=delta_h,
        delta_s_cal_mol_k=delta_s,
        delta_g_kcal_mol_37c=delta_g_37,
        primary_recommended_tm=primary_tm,
        recommendation_rationale=rationale,
    )


# ============================================================================
# 6. Molecular Weight Estimator (ssDNA, dsDNA, ssRNA)
# ============================================================================

@dataclass
class MolecularWeightAnalysis:
    sequence_length: int
    ss_dna_daltons: float
    ss_dna_kda: float
    ds_dna_daltons: float
    ds_dna_kda: float
    ss_rna_daltons: float
    ss_rna_kda: float
    terminal_group_assumption: str
    formula_disclosures: Dict[str, str]

    @property
    def ssdna_da(self) -> float:
        return self.ss_dna_daltons

    @property
    def ssdna_kda(self) -> float:
        return self.ss_dna_kda

    @property
    def dsdna_da(self) -> float:
        return self.ds_dna_daltons

    @property
    def dsdna_kda(self) -> float:
        return self.ds_dna_kda

    @property
    def ssrna_da(self) -> float:
        return self.ss_rna_daltons

    @property
    def ssrna_kda(self) -> float:
        return self.ss_rna_kda


def calculate_molecular_weight(sequence: str) -> MolecularWeightAnalysis:
    """
    Calculates molecular weight in Daltons (g/mol) and kDa for:
    - ssDNA (linear, unphosphorylated 5'-OH and 3'-OH)
    - dsDNA (linear duplex)
    - ssRNA (linear, 5'-triphosphate or unphosphorylated standard)
    """
    clean_seq = sequence.upper()
    seq_len = len(clean_seq)

    a = clean_seq.count("A")
    t = clean_seq.count("T")
    u = clean_seq.count("U")
    g = clean_seq.count("G")
    c = clean_seq.count("C")

    # Standard nucleotide monophosphate anhydrous molecular weights (g/mol):
    # dAMP: 313.21, dTMP: 304.20, dCMP: 289.18, dGMP: 329.21
    # ssDNA: sum(monophosphates) - 61.96 (for removal of H2O and free 5'-OH / 3'-OH)
    if seq_len > 0:
        ss_dna_mw = (a * 313.21) + (t * 304.20) + (c * 289.18) + (g * 329.21) - 61.96
        # dsDNA: (A+T)*617.41 + (G+C)*618.44 - 61.96
        ds_dna_mw = ((a + t) * 617.41) + ((g + c) * 618.44) - 61.96
        # ssRNA: AMP (329.21), UMP (306.17), CMP (305.18), GMP (345.21) + 159.0
        eff_u = u if u > 0 else t  # treat T as U for RNA calculation
        ss_rna_mw = (a * 329.21) + (eff_u * 306.17) + (c * 305.18) + (g * 345.21) + 159.0
    else:
        ss_dna_mw = 0.0
        ds_dna_mw = 0.0
        ss_rna_mw = 0.0

    return MolecularWeightAnalysis(
        sequence_length=seq_len,
        ss_dna_daltons=round(ss_dna_mw, 2),
        ss_dna_kda=round(ss_dna_mw / 1000.0, 4),
        ds_dna_daltons=round(ds_dna_mw, 2),
        ds_dna_kda=round(ds_dna_mw / 1000.0, 4),
        ss_rna_daltons=round(ss_rna_mw, 2),
        ss_rna_kda=round(ss_rna_mw / 1000.0, 4),
        terminal_group_assumption="Linear molecule with unphosphorylated 5'-OH and 3'-OH groups.",
        formula_disclosures={
            "ssDNA": "MW = (A * 313.21) + (T * 304.20) + (C * 289.18) + (G * 329.21) - 61.96 g/mol",
            "dsDNA": "MW = ((A + T) * 617.41) + ((G + C) * 618.44) - 61.96 g/mol",
            "ssRNA": "MW = (A * 329.21) + (U * 306.17) + (C * 305.18) + (G * 345.21) + 159.0 g/mol",
        },
    )


# ============================================================================
# 7. Motif & IUPAC Degenerate Pattern Scanner
# ============================================================================

@dataclass
class MotifMatch:
    motif: str
    strand: str  # '+' or '-'
    start_1based: int
    end_1based: int
    start_0based: int
    end_0based: int
    matched_sequence: str
    flanking_5p: str
    flanking_3p: str

    @property
    def flanking_context_5p(self) -> str:
        return self.flanking_5p

    @property
    def flanking_context_3p(self) -> str:
        return self.flanking_3p


@dataclass
class MotifScanResult:
    motifs_queried: List[str]
    total_matches: int
    matches: List[MotifMatch]

    @property
    def hits(self) -> List[MotifMatch]:
        return self.matches


def scan_motifs(
    sequence: str,
    motifs: List[str],
    search_reverse_strand: bool = False,
    flank_length: int = 10,
    max_matches_per_motif: int = 500,
) -> MotifScanResult:
    """
    Scans sequence for exact and IUPAC degenerate motifs (e.g. 'RGYW', 'GAATTC').
    Supports overlapping matches via regex lookahead and dual-strand inspection.
    """
    clean_seq = sequence.upper()
    seq_len = len(clean_seq)

    if seq_len == 0 or not motifs:
        return MotifScanResult(motifs_queried=motifs, total_matches=0, matches=[])

    rev_comp_seq = base_reverse_complement(clean_seq)
    all_matches: List[MotifMatch] = []

    for motif in motifs:
        if not motif.strip():
            continue
        clean_motif = motif.upper().strip()
        regex_pat = iupac_to_regex_pattern(clean_motif)
        # Use lookahead to capture overlapping matches: (?=(pattern))
        lookahead_pat = f"(?=({regex_pat}))"

        # 1. Forward Strand (+)
        matches_found = 0
        for m in re.finditer(lookahead_pat, clean_seq):
            if matches_found >= max_matches_per_motif:
                break
            s_0 = m.start()
            matched_str = m.group(1)
            e_0 = s_0 + len(matched_str)

            flank_5 = clean_seq[max(0, s_0 - flank_length):s_0]
            flank_3 = clean_seq[e_0:min(seq_len, e_0 + flank_length)]

            all_matches.append(MotifMatch(
                motif=clean_motif,
                strand="+",
                start_1based=s_0 + 1,
                end_1based=e_0,
                start_0based=s_0,
                end_0based=e_0,
                matched_sequence=matched_str,
                flanking_5p=flank_5,
                flanking_3p=flank_3,
            ))
            matches_found += 1

        # 2. Reverse Complement Strand (-)
        if search_reverse_strand:
            matches_rev = 0
            for m in re.finditer(lookahead_pat, rev_comp_seq):
                if matches_rev >= max_matches_per_motif:
                    break
                # Coordinate on reverse complement
                s_rev_0 = m.start()
                matched_str = m.group(1)
                e_rev_0 = s_rev_0 + len(matched_str)

                # Transform coordinates to forward 5'->3' coordinates
                # forward_start = seq_len - e_rev_0
                # forward_end = seq_len - s_rev_0
                fwd_s_0 = seq_len - e_rev_0
                fwd_e_0 = seq_len - s_rev_0

                flank_5 = clean_seq[max(0, fwd_s_0 - flank_length):fwd_s_0]
                flank_3 = clean_seq[fwd_e_0:min(seq_len, fwd_e_0 + flank_length)]

                all_matches.append(MotifMatch(
                    motif=clean_motif,
                    strand="-",
                    start_1based=fwd_s_0 + 1,
                    end_1based=fwd_e_0,
                    start_0based=fwd_s_0,
                    end_0based=fwd_e_0,
                    matched_sequence=matched_str,
                    flanking_5p=flank_5,
                    flanking_3p=flank_3,
                ))
                matches_rev += 1

    # Sort matches by start coordinate
    all_matches.sort(key=lambda x: (x.start_1based, x.strand))

    return MotifScanResult(
        motifs_queried=motifs,
        total_matches=len(all_matches),
        matches=all_matches,
    )


# ============================================================================
# 8. Reverse-Complement Full Analysis
# ============================================================================

@dataclass
class ReverseComplementAnalysis:
    original_sequence_hash: str
    reverse_complement_sequence: str
    reverse_complement_hash: str
    length: int
    gc_percent: float
    at_percent: float


def compute_reverse_complement_analysis(sequence: str) -> ReverseComplementAnalysis:
    """
    Computes reverse-complement sequence with full composition and cryptographic hash lineage.
    """
    clean_seq = sequence.upper()
    rev_comp = base_reverse_complement(clean_seq)

    orig_hash = hashlib.sha256(clean_seq.encode("utf-8")).hexdigest()
    rev_hash = hashlib.sha256(rev_comp.encode("utf-8")).hexdigest()

    stats = compute_statistics(rev_comp)

    return ReverseComplementAnalysis(
        original_sequence_hash=orig_hash,
        reverse_complement_sequence=rev_comp,
        reverse_complement_hash=rev_hash,
        length=len(rev_comp),
        gc_percent=stats.gc_percent,
        at_percent=stats.at_percent,
    )


# ============================================================================
# 9. In-Silico Restriction Enzyme Digestion Simulator
# ============================================================================

@dataclass
class RestrictionEnzyme:
    name: str
    recognition_site: str
    cut_offset_forward: int  # 0-based offset within recognition site on 5'->3' strand
    overhang_type: str  # '5prime_sticky', '3prime_sticky', 'blunt'


@dataclass
class DigestionFragment:
    fragment_index: int
    start_1based: int
    end_1based: int
    length: int
    sequence: str


@dataclass
class EnzymeDigestionResult:
    enzyme_name: str
    recognition_site: str
    cut_count: int
    cut_positions_1based: List[int]
    fragment_sizes: List[int]
    fragments: List[DigestionFragment]

    @property
    def cut_positions(self) -> List[int]:
        return self.cut_positions_1based


@dataclass
class RestrictionDigestionAnalysis:
    enzymes_evaluated: int
    results: List[EnzymeDigestionResult]

    @property
    def enzymes(self) -> List[EnzymeDigestionResult]:
        return self.results


# Standard catalog of common research restriction enzymes
STANDARD_RESTRICTION_ENZYMES: List[RestrictionEnzyme] = [
    RestrictionEnzyme(name="EcoRI", recognition_site="GAATTC", cut_offset_forward=1, overhang_type="5prime_sticky"),  # G^AATTC
    RestrictionEnzyme(name="BamHI", recognition_site="GGATCC", cut_offset_forward=1, overhang_type="5prime_sticky"),  # G^GATCC
    RestrictionEnzyme(name="HindIII", recognition_site="AAGCTT", cut_offset_forward=1, overhang_type="5prime_sticky"),# A^AGCTT
    RestrictionEnzyme(name="NotI", recognition_site="GCGGCCGC", cut_offset_forward=2, overhang_type="5prime_sticky"), # GC^GGCCGC
    RestrictionEnzyme(name="XhoI", recognition_site="CTCGAG", cut_offset_forward=1, overhang_type="5prime_sticky"),  # C^TCGAG
    RestrictionEnzyme(name="PstI", recognition_site="CTGCAG", cut_offset_forward=5, overhang_type="3prime_sticky"),  # CTGCA^G
    RestrictionEnzyme(name="SmaI", recognition_site="CCCGGG", cut_offset_forward=3, overhang_type="blunt"),          # CCC^GGG
    RestrictionEnzyme(name="TaqI", recognition_site="TCGA", cut_offset_forward=1, overhang_type="5prime_sticky"),    # T^CGA
    RestrictionEnzyme(name="AluI", recognition_site="AGCT", cut_offset_forward=2, overhang_type="blunt"),            # AG^CT
    RestrictionEnzyme(name="HaeIII", recognition_site="GGCC", cut_offset_forward=2, overhang_type="blunt"),          # GG^CC
    RestrictionEnzyme(name="DpnI", recognition_site="GATC", cut_offset_forward=2, overhang_type="blunt"),            # GA^TC
    RestrictionEnzyme(name="BglII", recognition_site="AGATCT", cut_offset_forward=1, overhang_type="5prime_sticky"), # A^GATCT
    RestrictionEnzyme(name="ClaI", recognition_site="ATCGAT", cut_offset_forward=2, overhang_type="5prime_sticky"),  # AT^CGAT
    RestrictionEnzyme(name="SpeI", recognition_site="ACTAGT", cut_offset_forward=1, overhang_type="5prime_sticky"),  # A^CTAGT
    RestrictionEnzyme(name="XbaI", recognition_site="TCTAGA", cut_offset_forward=1, overhang_type="5prime_sticky"),  # T^CTAGA
    RestrictionEnzyme(name="SalI", recognition_site="GTCGAC", cut_offset_forward=1, overhang_type="5prime_sticky"),  # G^TCGAC
    RestrictionEnzyme(name="SacI", recognition_site="GAGCTC", cut_offset_forward=5, overhang_type="3prime_sticky"),  # GAGCT^C
    RestrictionEnzyme(name="KpnI", recognition_site="GGTACC", cut_offset_forward=5, overhang_type="3prime_sticky"),  # GGTAC^C
    RestrictionEnzyme(name="NdeI", recognition_site="CATATG", cut_offset_forward=2, overhang_type="5prime_sticky"),  # CA^TATG
    RestrictionEnzyme(name="NcoI", recognition_site="CCATGG", cut_offset_forward=1, overhang_type="5prime_sticky"),  # C^CATGG
]

# Alias for standard catalog
RESTRICTION_ENZYME_CATALOG = STANDARD_RESTRICTION_ENZYMES


def simulate_restriction_digestion(
    sequence: str,
    enzyme_names: Optional[List[str]] = None,
    custom_enzymes: Optional[List[RestrictionEnzyme]] = None,
) -> RestrictionDigestionAnalysis:
    """
    Simulates in-silico restriction enzyme digestion, identifying cut positions
    and computing resulting fragment size distributions.
    """
    clean_seq = sequence.upper()
    seq_len = len(clean_seq)

    enzymes_to_run: List[RestrictionEnzyme] = []

    if custom_enzymes:
        enzymes_to_run.extend(custom_enzymes)

    if enzyme_names:
        name_set = {n.upper().strip() for n in enzyme_names}
        for enz in STANDARD_RESTRICTION_ENZYMES:
            if enz.name.upper() in name_set:
                enzymes_to_run.append(enz)
    elif not custom_enzymes:
        # Default: evaluate all standard catalog enzymes
        enzymes_to_run = STANDARD_RESTRICTION_ENZYMES

    results: List[EnzymeDigestionResult] = []

    for enzyme in enzymes_to_run:
        site = enzyme.recognition_site.upper()
        cut_positions: List[int] = []
        if set(site) <= STANDARD_BASES:
            # Fast C-level str.find loop for exact non-degenerate recognition sites
            pos = clean_seq.find(site, 0)
            cut_off = enzyme.cut_offset_forward
            while pos != -1:
                cut_positions.append(pos + cut_off)
                pos = clean_seq.find(site, pos + 1)
        else:
            regex_pat = iupac_to_regex_pattern(site)
            lookahead_pat = f"(?=({regex_pat}))"
            for m in re.finditer(lookahead_pat, clean_seq):
                cut_positions.append(m.start() + enzyme.cut_offset_forward)

        cut_positions = sorted(set(cut_positions))

        # Build fragments
        fragments: List[DigestionFragment] = []
        fragment_sizes: List[int] = []

        if not cut_positions:
            # Undigested whole fragment
            if seq_len > 0:
                fragments.append(DigestionFragment(
                    fragment_index=1,
                    start_1based=1,
                    end_1based=seq_len,
                    length=seq_len,
                    sequence=clean_seq,
                ))
                fragment_sizes.append(seq_len)
        else:
            # Boundaries: [0, cut_1, cut_2, ..., seq_len]
            bounds = [0] + cut_positions + [seq_len]
            for f_idx in range(len(bounds) - 1):
                f_start_0 = bounds[f_idx]
                f_end_0 = bounds[f_idx + 1]
                f_len = f_end_0 - f_start_0
                if f_len > 0:
                    fragments.append(DigestionFragment(
                        fragment_index=len(fragments) + 1,
                        start_1based=f_start_0 + 1,
                        end_1based=f_end_0,
                        length=f_len,
                        sequence=clean_seq[f_start_0:f_end_0],
                    ))
                    fragment_sizes.append(f_len)

        results.append(EnzymeDigestionResult(
            enzyme_name=enzyme.name,
            recognition_site=enzyme.recognition_site,
            cut_count=len(cut_positions),
            cut_positions_1based=cut_positions,
            fragment_sizes=fragment_sizes,
            fragments=fragments,
        ))

    return RestrictionDigestionAnalysis(
        enzymes_evaluated=len(results),
        results=results,
    )


# ============================================================================
# Master Orchestration Function for Advanced Sequence Analysis
# ============================================================================

@dataclass
class MasterAdvancedSequenceResult:
    sequence_length: int
    sequence_hash: str
    baseline_statistics: SequenceStatistics
    sliding_window_analysis: SlidingWindowAnalysis
    kmer_analysis: KMerAnalysisResult
    entropy_profile: SequenceEntropyProfile
    low_complexity_analysis: LowComplexityAnalysis
    thermodynamic_analysis: ThermodynamicAnalysis
    molecular_weight_analysis: MolecularWeightAnalysis
    motif_scan_result: Optional[MotifScanResult]
    reverse_complement_analysis: ReverseComplementAnalysis
    restriction_digestion_analysis: RestrictionDigestionAnalysis


def compute_master_advanced_sequence_analysis(
    sequence: str,
    window_size: int = 100,
    step_size: int = 20,
    k_values: Optional[List[int]] = None,
    motifs: Optional[List[str]] = None,
    search_motif_reverse_strand: bool = False,
    restriction_enzymes: Optional[List[str]] = None,
    salt_na_mm: float = 50.0,
    primer_conc_nm: float = 250.0,
) -> MasterAdvancedSequenceResult:
    """
    Executes full multi-tier advanced sequence analysis on a nucleotide sequence.
    """
    clean_seq = sequence.upper()
    seq_hash = hashlib.sha256(clean_seq.encode("utf-8")).hexdigest()

    baseline_stats = compute_statistics(clean_seq)
    sliding_win = analyze_sliding_window(clean_seq, window_size=window_size, step_size=step_size)
    kmers = analyze_kmers(clean_seq, k_values=k_values)
    entropy = compute_sequence_entropy(
        clean_seq,
        window_size=window_size,
        step_size=step_size,
        _precomputed_sliding_window=sliding_win,
    )
    low_comp = detect_low_complexity_and_repeats(clean_seq)
    thermo = calculate_thermodynamics(clean_seq, salt_na_mm=salt_na_mm, primer_conc_nm=primer_conc_nm)
    mol_wt = calculate_molecular_weight(clean_seq)

    motif_res = None
    if motifs:
        motif_res = scan_motifs(clean_seq, motifs=motifs, search_reverse_strand=search_motif_reverse_strand)

    rev_comp = compute_reverse_complement_analysis(clean_seq)
    restr = simulate_restriction_digestion(clean_seq, enzyme_names=restriction_enzymes)

    return MasterAdvancedSequenceResult(
        sequence_length=len(clean_seq),
        sequence_hash=seq_hash,
        baseline_statistics=baseline_stats,
        sliding_window_analysis=sliding_win,
        kmer_analysis=kmers,
        entropy_profile=entropy,
        low_complexity_analysis=low_comp,
        thermodynamic_analysis=thermo,
        molecular_weight_analysis=mol_wt,
        motif_scan_result=motif_res,
        reverse_complement_analysis=rev_comp,
        restriction_digestion_analysis=restr,
    )
