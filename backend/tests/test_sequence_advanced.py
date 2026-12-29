"""
Unit tests for Advanced Sequence Analysis Engine (app/bio/sequence_advanced.py).
Tests:
- Sliding-window composition & zero-denominator safe skew logic
- K-mer statistical frequency and Observed/Expected ratio modeling
- Information-theoretic Shannon entropy against mathematical limits
- Low-complexity, homopolymer, and STR detection
- DNA thermodynamics (Wallace, Marmur-Doty, SantaLucia Nearest-Neighbor, Schildkraut)
- Molecular weight calculations for ssDNA, dsDNA, ssRNA
- Motif scanner with exact & IUPAC degenerate regex compilation
- In-silico restriction enzyme digestion
"""

import math
import pytest
from app.bio.sequence_advanced import (
    analyze_sliding_window,
    analyze_kmers,
    compute_sequence_entropy,
    detect_low_complexity_and_repeats,
    calculate_thermodynamics,
    calculate_molecular_weight,
    scan_motifs,
    simulate_restriction_digestion,
    compute_master_advanced_sequence_analysis,
    RESTRICTION_ENZYME_CATALOG,
)


def test_zero_denominator_safe_gc_at_skew():
    """
    Test zero-denominator safe skew rule:
    When G+C == 0 or A+T == 0, skew must be strictly None (NOT_CALCULABLE),
    never replaced with artificial 0.0.
    """
    # Mononucleotide poly-A: G+C == 0
    seq_poly_a = "AAAAAAAAAA"
    res_a = analyze_sliding_window(seq_poly_a, window_size=5, step_size=5)
    assert res_a.mean_gc_skew is None
    assert res_a.mean_at_skew == 1.0  # (5 - 0) / (5 + 0) = 1.0
    for win in res_a.windows:
        assert win.gc_skew is None
        assert win.at_skew == 1.0

    # Mononucleotide poly-G: A+T == 0
    seq_poly_g = "GGGGGGGGGG"
    res_g = analyze_sliding_window(seq_poly_g, window_size=5, step_size=5)
    assert res_g.mean_gc_skew == 1.0  # (5 - 0) / (5 + 0) = 1.0
    assert res_g.mean_at_skew is None
    for win in res_g.windows:
        assert win.gc_skew == 1.0
        assert win.at_skew is None

    # Balanced sequence
    seq_balanced = "ACGTACGT"
    res_bal = analyze_sliding_window(seq_balanced, window_size=4, step_size=4)
    assert res_bal.mean_gc_skew == 0.0  # (1 - 1) / 2 = 0.0
    assert res_bal.mean_at_skew == 0.0  # (1 - 1) / 2 = 0.0


def test_shannon_entropy_mathematical_limits():
    """
    Test Shannon entropy against theoretical bounds:
    - Homopolymer: H = 0.0 bits
    - Uniform 4-base distribution: H = 2.0 bits (max theoretical)
    - 2-base equal distribution: H = 1.0 bit
    """
    # 1. Homopolymer (0.0 bits)
    ent_homo = compute_sequence_entropy("AAAAAAA")
    assert ent_homo.whole_sequence_entropy_bits == 0.0
    assert ent_homo.normalized_entropy == 0.0
    assert ent_homo.unique_symbols_observed == 1

    # 2. Uniform 4-base distribution (2.0 bits)
    ent_uniform = compute_sequence_entropy("ACGTACGTACGT")
    assert pytest.approx(ent_uniform.whole_sequence_entropy_bits, rel=1e-3) == 2.0
    assert pytest.approx(ent_uniform.normalized_entropy, rel=1e-3) == 1.0
    assert ent_uniform.unique_symbols_observed == 4

    # 3. Two equal bases (1.0 bit)
    ent_two = compute_sequence_entropy("ATATATAT")
    assert pytest.approx(ent_two.whole_sequence_entropy_bits, rel=1e-3) == 1.0
    assert pytest.approx(ent_two.normalized_entropy, rel=1e-3) == 0.5


def test_kmer_distributions_and_cpg_observed_expected():
    """
    Test k-mer distributions and Observed/Expected ratio (e.g. CpG islands).
    """
    seq = "CGCGCGCGCG"  # 5 CG dinucleotides, 5 C's, 5 G's, len=10
    kmer_res = analyze_kmers(seq, k_values=[1, 2])

    assert "1" in kmer_res.profiles
    assert "2" in kmer_res.profiles

    # Monomers
    monomers = {item.kmer: item for item in kmer_res.profiles["1"].kmers}
    assert monomers["C"].observed_count == 5
    assert monomers["G"].observed_count == 5

    # Dimers (Total dimers = 10 - 2 + 1 = 9; 5 CG and 4 GC)
    dimers = {item.kmer: item for item in kmer_res.profiles["2"].kmers}
    assert dimers["CG"].observed_count == 5
    assert dimers["GC"].observed_count == 4
    # Expected prob P(C)*P(G) = 0.5 * 0.5 = 0.25 -> Expected count = 9 * 0.25 = 2.25
    assert pytest.approx(dimers["CG"].expected_count, rel=1e-2) == 2.25
    # O/E = 5 / 2.25 = 2.222
    assert pytest.approx(dimers["CG"].observed_expected_ratio, rel=1e-2) == 2.222


def test_low_complexity_and_repeats():
    """
    Test homopolymer runs, Short Tandem Repeats (STRs), and repeated k-mers.
    """
    seq = "AAACCCCCGATGATGATGATTTTT"
    res = detect_low_complexity_and_repeats(seq)

    # Homopolymers (len >= 4): CCCCC (len 5) and TTTTT (len 5)
    homo_types = [h.base for h in res.homopolymers]
    assert "C" in homo_types
    assert "T" in homo_types
    c_homo = next(h for h in res.homopolymers if h.base == "C")
    assert c_homo.length == 5
    assert c_homo.start_1based == 4
    assert c_homo.end_1based == 8

    # STRs: GATGATGATGAT (GAT repeated 4 times)
    assert len(res.short_tandem_repeats) > 0
    str_gat = next((s for s in res.short_tandem_repeats if s.unit_sequence == "GAT"), None)
    assert str_gat is not None
    assert str_gat.repeat_count == 4


def test_dna_thermodynamics():
    """
    Test Wallace rule, Marmur-Doty, and SantaLucia Nearest-Neighbor Tm calculations.
    """
    # Short oligo (10 bp): ATGCGGTCGA (4 AT, 6 GC)
    # Wallace: 2*(4) + 4*(6) = 8 + 24 = 32 °C
    tm_short = calculate_thermodynamics("ATGCGGTCGA", salt_na_mm=50.0, primer_conc_nm=250.0)
    assert tm_short.tm_wallace_c == 32.0
    assert tm_short.tm_santalucia_c is not None
    assert tm_short.delta_h_kcal_mol is not None
    assert tm_short.delta_s_cal_k_mol is not None
    assert tm_short.delta_g_37_kcal_mol is not None

    # Longer oligo: verify Marmur-Doty Chester calculation
    long_seq = "ATGCGATCGATCGATCGATC" * 3  # 60 bp
    tm_long = calculate_thermodynamics(long_seq, salt_na_mm=50.0, primer_conc_nm=250.0)
    assert tm_long.tm_marmur_doty_c is not None
    assert tm_long.tm_schildkraut_c is not None
    assert tm_long.tm_santalucia_c is not None


def test_molecular_weight_calculations():
    """
    Test exact ssDNA, dsDNA, and ssRNA molecular weight estimations.
    """
    seq = "ACGT"  # 1 A, 1 C, 1 G, 1 T
    # ssDNA: A(313.21) + T(304.20) + C(289.18) + G(329.21) - 61.96 = 1235.80 - 61.96 = 1173.84
    mw = calculate_molecular_weight(seq)
    assert pytest.approx(mw.ssdna_da, rel=1e-3) == 1173.84
    assert pytest.approx(mw.ssdna_kda, rel=1e-3) == 1.17384
    # dsDNA: (A+T)*617.41 + (G+C)*618.44 - 61.96 = 2*617.41 + 2*618.44 - 61.96 = 2409.74
    assert pytest.approx(mw.dsdna_da, rel=1e-3) == 2409.74


def test_iupac_motif_scanner():
    """
    Test exact and IUPAC degenerate motif scanning with flanking context.
    """
    seq = "TTTATGCGAATGCGCCCGGG"
    # Scan ATG and degenerate RYG (R=A/G, Y=C/T)
    res = scan_motifs(seq, motifs=["ATG", "RYG"], search_reverse_strand=True)

    assert len(res.hits) >= 2
    exact_hits = [h for h in res.hits if h.motif == "ATG"]
    assert len(exact_hits) == 2
    assert exact_hits[0].start_1based == 4
    assert exact_hits[0].matched_sequence == "ATG"
    assert exact_hits[0].flanking_context_5p == "TTT"

    # Verify reverse strand scanning found hits
    rev_hits = [h for h in res.hits if h.strand == "-"]
    assert len(rev_hits) > 0


def test_restriction_digestion_simulation():
    """
    Test in-silico restriction enzyme digestion (EcoRI: G^AATTC).
    """
    seq = "GGGGAATTCGGGGAATTCGGGG"
    # EcoRI recognition: GAATTC at pos 4..9 and pos 13..18
    # Cut after G (pos 4 and pos 13)
    res = simulate_restriction_digestion(seq, enzyme_names=["EcoRI"])

    assert len(res.enzymes) == 1
    ecori = res.enzymes[0]
    assert ecori.cut_count == 2
    assert ecori.cut_positions == [4, 13]
    assert len(ecori.fragments) == 3
    # Fragment lengths should sum to total sequence length (22)
    assert sum(ecori.fragment_sizes) == len(seq)
    assert ecori.fragment_sizes == [4, 9, 9]


def test_master_advanced_analysis_orchestrator():
    """
    Test end-to-end master advanced sequence analysis function.
    """
    seq = "ATGCGATCGATCGATCGATCGATCGATCGA"
    master = compute_master_advanced_sequence_analysis(
        sequence=seq,
        window_size=15,
        step_size=5,
        k_values=[1, 2],
        motifs=["GATC"],
        restriction_enzymes=["EcoRI", "BamHI", "HindIII"],
    )

    assert master.sequence_length == len(seq)
    assert master.sliding_window_analysis is not None
    assert len(master.sliding_window_analysis.windows) > 0
    assert master.entropy_profile.normalized_entropy > 0.9
    assert master.thermodynamic_analysis.tm_santalucia_c is not None
    assert master.molecular_weight_analysis.ssdna_da > 0
    assert len(master.motif_scan_result.hits) > 0
    assert master.reverse_complement_analysis.reverse_complement_sequence is not None
