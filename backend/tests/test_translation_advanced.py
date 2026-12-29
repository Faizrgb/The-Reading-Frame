"""
Unit tests for the Advanced Translation and Six-Frame ORF Landscape Engine.
Tests:
- Dynamic Biopython Codon Table querying (NCBI tables)
- Coordinate mapping (triplets <-> residues)
- Six-frame translation with exact boundary offsets
- Deterministic ORF detection and classification (COMPLETE, PARTIAL_5_PRIME, PARTIAL_3_PRIME, PARTIAL_BOTH, AMBIGUOUS_CODON)
- Physicochemical property calculation (MW in Da, pI)
- Overlapping and nested ORF spatial graphs
- Visualization tracks and binned GC density
- Codon usage, RSCU, and positional GC composition (GC1/GC2/GC3/GC3s)
- Cross-genetic-code comparison matrix (NCBI table discrepancies)
- In-silico variant consequence prediction (HGVS nomenclature, missense, nonsense, synonymous, frameshift, etc.)
- Comparative translation of paired DNA sequences
- Circular sequence coordinate wrapping
- Master orchestrator execution
"""

import pytest
from Bio.Data import CodonTable

from app.bio.translation_advanced import (
    get_biopython_codon_table,
    get_all_ncbi_genetic_codes,
    get_canonical_start_codons,
    get_all_start_codons,
    get_stop_codons,
    get_synonymous_codons,
    build_coordinate_map,
    translate_single_frame,
    find_frame_orfs_advanced,
    classify_orf_status,
    calculate_protein_physicochemical_properties,
    build_overlapping_orf_graph,
    generate_six_frame_tracks,
    calculate_binned_gc_density,
    analyze_advanced_codon_usage,
    compare_multiple_genetic_codes,
    predict_variant_consequence,
    compare_translated_sequences,
    compute_master_advanced_translation,
    ORFClassification,
    VariantClassification,
)


def test_dynamic_biopython_codon_tables():
    """Verify that all codon tables derive dynamically from Biopython without hardcoded dictionaries."""
    codes = get_all_ncbi_genetic_codes()
    assert len(codes) > 10
    standard = next(c for c in codes if c["id"] == 1)
    assert standard["name"] == "Standard"
    assert "ATG" in standard["start_codons"]
    assert "TAA" in standard["stop_codons"]
    assert "TAG" in standard["stop_codons"]
    assert "TGA" in standard["stop_codons"]

    # Table 2: Vertebrate Mitochondrial (AGA, AGG, TAA, TAG are stops; UGA is Trp; AUA is Met)
    table_2 = get_biopython_codon_table(2)
    assert table_2.stop_codons == ["AGA", "AGG", "TAA", "TAG"]
    assert table_2.forward_table["TGA"] == "W"
    assert table_2.forward_table["ATA"] == "M"

    # Canonical starts vs alternative starts
    canonical_starts = get_canonical_start_codons(1)
    assert canonical_starts == ["ATG"]
    all_starts_11 = get_all_start_codons(11)  # Bacterial
    assert "ATG" in all_starts_11
    assert "GTG" in all_starts_11
    assert "TTG" in all_starts_11

    # Synonymous codons
    syn = get_synonymous_codons(1)
    assert len(syn["L"]) == 6  # TTA, TTG, CTT, CTC, CTA, CTG
    assert len(syn["M"]) == 1  # ATG
    assert len(syn["W"]) == 1  # TGG


def test_coordinate_map_generation():
    """Verify 1-based coordinate triplet mapping across forward and reverse frames."""
    seq = "ATGGCCATTTAA"  # 12 nt -> Met Ala Ile Stop in frame +1
    coords_f1 = build_coordinate_map(seq, frame=1, genetic_code_id=1)
    assert len(coords_f1) == 4
    # Triplet 1: ATG -> M
    assert coords_f1[0].codon_index == 1
    assert coords_f1[0].amino_acid_1letter == "M"
    assert coords_f1[0].triplet_sequence == "ATG"
    assert coords_f1[0].nt_start_1based == 1
    assert coords_f1[0].nt_end_1based == 3
    assert coords_f1[0].is_start is True
    assert coords_f1[0].is_stop is False

    # Triplet 4: TAA -> *
    assert coords_f1[3].amino_acid_1letter == "*"
    assert coords_f1[3].is_stop is True

    # Frame +2 with 1 nt offset
    coords_f2 = build_coordinate_map(seq, frame=2, genetic_code_id=1)
    assert coords_f2[0].nt_start_1based == 2
    assert coords_f2[0].nt_end_1based == 4
    assert coords_f2[0].triplet_sequence == "TGG"
    assert coords_f2[0].amino_acid_1letter == "W"


def test_single_frame_translation():
    """Verify translation of forward and reverse frames with Biopython table rules."""
    seq = "ATGGCCATTTAA"
    res_f1 = translate_single_frame(seq, frame=1, genetic_code_id=1)
    assert res_f1.protein_sequence == "MAI*"
    assert res_f1.length_aa == 4
    assert res_f1.stop_codon_count == 1

    # Frame -1: reverse complement of ATGGCCATTTAA is TTAAATGGCCAT
    # frame -1 reads TTA (L) AAT (N) GGC (G) CAT (H)
    res_r1 = translate_single_frame(seq, frame=-1, genetic_code_id=1)
    assert res_r1.protein_sequence == "LNGH"
    assert res_r1.stop_codon_count == 0


def test_deterministic_orf_classification():
    """Verify deterministic classification of complete and partial candidate ORFs."""
    # Complete ORF: ATG ... TAA
    coding_seq = "ATG" + "GCC" * 40 + "TAA"  # 126 nt -> 41 aa + stop
    orfs_complete = find_frame_orfs_advanced(
        sequence=coding_seq,
        frame=1,
        genetic_code_id=1,
        min_orf_length_aa=30,
        allow_alternative_starts=False,
    )
    assert len(orfs_complete) == 1
    c_orf = orfs_complete[0]
    assert c_orf.classification == ORFClassification.COMPLETE.value
    assert c_orf.has_start is True
    assert c_orf.has_stop is True
    assert c_orf.start_codon == "ATG"
    assert c_orf.stop_codon == "TAA"
    assert c_orf.aa_length == 41  # Excludes stop from aa_length

    # Partial 5' ORF: begins without start codon at boundary, ends with Stop
    p5_seq = "GCC" * 40 + "TAA"  # 123 nt -> 40 aa + stop
    orfs_p5 = find_frame_orfs_advanced(
        sequence=p5_seq,
        frame=1,
        genetic_code_id=1,
        min_orf_length_aa=30,
        allow_alternative_starts=False,
    )
    assert len(orfs_p5) == 1
    assert orfs_p5[0].classification == ORFClassification.PARTIAL_5_PRIME.value
    assert orfs_p5[0].has_start is False
    assert orfs_p5[0].has_stop is True

    # Partial 3' ORF: begins with ATG, reaches end of sequence without Stop
    p3_seq = "ATG" + "GCC" * 40  # 123 nt -> 41 aa
    orfs_p3 = find_frame_orfs_advanced(
        sequence=p3_seq,
        frame=1,
        genetic_code_id=1,
        min_orf_length_aa=30,
        allow_alternative_starts=False,
    )
    assert len(orfs_p3) == 1
    assert orfs_p3[0].classification == ORFClassification.PARTIAL_3_PRIME.value
    assert orfs_p3[0].has_start is True
    assert orfs_p3[0].has_stop is False

    # Partial Both: no start and no stop
    pb_seq = "GCC" * 40  # 120 nt -> 40 aa
    orfs_pb = find_frame_orfs_advanced(
        sequence=pb_seq,
        frame=1,
        genetic_code_id=1,
        min_orf_length_aa=30,
        allow_alternative_starts=False,
    )
    assert len(orfs_pb) == 1
    assert orfs_pb[0].classification == ORFClassification.PARTIAL_BOTH.value
    assert orfs_pb[0].has_start is False
    assert orfs_pb[0].has_stop is False

    # Ambiguous Codon
    amb_seq = "ATG" + "GCC" * 20 + "NNN" + "GCC" * 20 + "TAA"
    orfs_amb = find_frame_orfs_advanced(
        sequence=amb_seq,
        frame=1,
        genetic_code_id=1,
        min_orf_length_aa=30,
        allow_alternative_starts=False,
    )
    assert len(orfs_amb) >= 1
    matching_amb = [o for o in orfs_amb if "X" in o.protein_sequence]
    assert len(matching_amb) > 0
    assert matching_amb[0].classification == ORFClassification.AMBIGUOUS_CODON.value


def test_physicochemical_properties():
    """Verify Biopython ProtParam molecular weight and theoretical pI calculation."""
    # Polyalanine peptide (40 Ala)
    poly_a = "A" * 40
    mw, pi = calculate_protein_physicochemical_properties(poly_a)
    assert mw > 2000.0  # ~40 * 71 + 18 Da = ~2858 Da
    assert 5.0 < pi < 7.0

    # Polylysine peptide (Basic, high pI)
    poly_k = "K" * 30
    mw_k, pi_k = calculate_protein_physicochemical_properties(poly_k)
    assert pi_k > 9.0

    # Sequence with ambiguous residue 'X'
    prot_x = "AAAAAXAAAAA"
    mw_x, pi_x = calculate_protein_physicochemical_properties(prot_x)
    assert mw_x > 0
    assert pi_x == 7.0  # Fallback for uncomputable pI with non-standard amino acids


def test_overlapping_orf_graph():
    """Verify detection of spatial relationships among candidate ORFs."""
    # Create two candidate complete ORFs:
    # ORF 1: 0..300, frame +1
    # ORF 2: 60..240, frame +1 (strictly nested within ORF 1)
    seq = "ATG" + "GCC" * 98 + "TAA" + "ATG" + "GCC" * 58 + "TAA"
    all_orfs = find_frame_orfs_advanced(seq, frame=1, genetic_code_id=1, min_orf_length_aa=30)
    # Mocking two overlapping ORFs directly
    orf_a = all_orfs[0]
    # Synthetic nested ORF
    from app.bio.translation_advanced import CandidateORFResult
    orf_nested = CandidateORFResult(
        orf_id="orf_test_nested",
        frame=1,
        strand="+",
        frame_offset=0,
        nt_start=orf_a.nt_start + 30,
        nt_end=orf_a.nt_end - 30,
        nt_length=orf_a.nt_length - 60,
        aa_length=orf_a.aa_length - 20,
        start_codon="ATG",
        stop_codon="TAA",
        has_start=True,
        has_stop=True,
        protein_sequence="A" * (orf_a.aa_length - 20),
        classification=ORFClassification.COMPLETE.value,
        molecular_weight_da=1000.0,
        isoelectric_point_pi=6.0,
        gc_content_percent=50.0,
    )
    graph = build_overlapping_orf_graph([orf_a, orf_nested])
    assert len(graph) == 1
    assert graph[0].relationship_type == "STRICTLY_NESTED"
    assert graph[0].overlap_bp == orf_nested.nt_length


def test_visualization_tracks_and_binned_gc():
    """Verify generation of six-frame visual tracks and binned GC density."""
    seq = "ATGAAATTTGGGCCC" * 10  # 150 bp
    tracks = generate_six_frame_tracks(seq, genetic_code_id=1)
    assert len(tracks) == 6
    f1_track = next(t for t in tracks if t.frame == 1)
    assert len(f1_track.start_positions) > 0
    assert len(f1_track.codons) == 50

    binned_gc = calculate_binned_gc_density(seq, bin_size=50)
    assert len(binned_gc) == 3
    assert all(0.0 <= b.gc_percent <= 100.0 for b in binned_gc)
    assert binned_gc[0].bin_start_1based == 1
    assert binned_gc[0].bin_end_1based == 50


def test_advanced_codon_usage_and_rscu():
    """Verify Relative Synonymous Codon Usage (RSCU) and positional GC composition."""
    # Sequence with Alanine: GCT, GCC, GCA, GCG in equal numbers (10 of each)
    coding_seq = ("GCT" * 10) + ("GCC" * 10) + ("GCA" * 10) + ("GCG" * 10)
    cu = analyze_advanced_codon_usage(coding_seq, genetic_code_id=1)
    assert cu.total_codons == 40
    # RSCU for all 4 alanine codons should be ~1.0
    ala_entries = [c for c in cu.codon_entries if c.amino_acid == "A"]
    assert len(ala_entries) == 4
    for entry in ala_entries:
        assert pytest.approx(entry.rscu, rel=1e-2) == 1.0

    # Test skewed alanine usage (only GCC used for Ala)
    skewed_seq = "GCC" * 40
    cu_skewed = analyze_advanced_codon_usage(skewed_seq, genetic_code_id=1)
    gcc_entry = next(c for c in cu_skewed.codon_entries if c.codon == "GCC")
    assert pytest.approx(gcc_entry.rscu, rel=1e-2) == 4.0  # 4 synonymous codons, all on GCC
    gct_entry = next(c for c in cu_skewed.codon_entries if c.codon == "GCT")
    assert gct_entry.rscu == 0.0

    # Positional GC (GCC * 40: pos1=G (100% GC), pos2=C (100% GC), pos3=C (100% GC))
    assert cu_skewed.positional_gc.gc1_percent == 100.0
    assert cu_skewed.positional_gc.gc2_percent == 100.0
    assert cu_skewed.positional_gc.gc3_percent == 100.0
    assert cu_skewed.positional_gc.gc3s_percent == 100.0

    # CAI should be None with explicit disclosures when reference is omitted
    assert cu.cai_result.cai_value is None
    assert "NOT_CALCULABLE" in cu.cai_result.calculation_status or "NOT_AVAILABLE" in cu.cai_result.calculation_status


def test_cross_genetic_code_comparison_matrix():
    """Verify multi-code matrix comparison across standard (1) and mitochondrial (2) codes."""
    # Sequence with UGA (Stop in 1, Trp in 2) and AUA (Ile in 1, Met in 2)
    seq = "ATGTGAAUA"  # Codons: ATG (Met/Met), TGA (Stop/Trp), AUA (Ile/Met)
    comp = compare_multiple_genetic_codes(seq, genetic_code_ids=[1, 2])
    assert comp.sequence_length_nt == 9
    assert comp.total_codons == 3
    assert comp.concordance_matrix["1_vs_2"] < 100.0

    # Codon 1: ATG (M vs M -> Match)
    row_1 = comp.rows[0]
    assert row_1.all_concordant is True
    assert row_1.translations["1"] == "M"
    assert row_1.translations["2"] == "M"

    # Codon 2: TGA (* vs W -> Discordant, lost stop in code 2)
    row_2 = comp.rows[1]
    assert row_2.all_concordant is False
    assert row_2.translations["1"] == "*"
    assert row_2.translations["2"] == "W"
    assert row_2.has_stop_change is True
    assert 2 in comp.lost_stops_by_code

    # Codon 3: AUA (I vs M -> Discordant)
    row_3 = comp.rows[2]
    assert row_3.all_concordant is False
    assert row_3.translations["1"] == "I"
    assert row_3.translations["2"] == "M"


def test_variant_consequence_prediction():
    """Verify in-silico variant effect classification and HGVS nomenclature."""
    ref_seq = "ATGGCCATTTAA"  # Met Ala Ile Stop (12 nt)

    # 1. Synonymous: nt 6 C -> T (GCC -> GCT, Ala -> Ala)
    var_syn = predict_variant_consequence(
        sequence=ref_seq,
        position_1based=6,
        ref_allele="C",
        alt_allele="T",
        genetic_code_id=1,
        frame=1,
    )
    assert var_syn.consequence == VariantClassification.SYNONYMOUS.value
    assert "p.Ala2=" in var_syn.hgvs_protein
    assert var_syn.hgvs_coding == "c.6C>T"
    assert var_syn.ref_aa == "A"
    assert var_syn.alt_aa == "A"

    # 2. Missense: nt 4 G -> A (GCC -> ACC, Ala -> Thr)
    var_mis = predict_variant_consequence(
        sequence=ref_seq,
        position_1based=4,
        ref_allele="G",
        alt_allele="A",
        genetic_code_id=1,
        frame=1,
    )
    assert var_mis.consequence == VariantClassification.MISSENSE.value
    assert var_mis.hgvs_protein == "p.Ala2Thr"
    assert var_mis.hgvs_coding == "c.4G>A"
    assert var_mis.ref_aa == "A"
    assert var_mis.alt_aa == "T"

    # 3. Nonsense: nt 8 T -> A (ATT -> AAT=Asn, wait: nt 7 A -> T: ATT -> TTT=Phe; nt 8: ATT -> AAT; nt 10 TAA -> TAA; let's do codon 2 GCC -> TAA: nt 4-5 GC -> TA)
    # Let's test codon 3 ATT -> TAA: mutate position 7 A->T, 8 T->A (or single point nonsense: codon TTC -> TAA: nt 8 T->A in AAG -> TAG)
    ref_nonsense = "ATGAAGATTTAA"  # Met Lys Ile Stop (AAG is Lys, TAG is Stop)
    var_non = predict_variant_consequence(
        sequence=ref_nonsense,
        position_1based=4,
        ref_allele="A",
        alt_allele="T",
        genetic_code_id=1,
        frame=1,
    )
    assert var_non.consequence == VariantClassification.NONSENSE.value
    assert var_non.hgvs_protein == "p.Lys2Ter"
    assert var_non.alt_aa == "*"

    # 4. Start Loss: nt 1 A -> C (ATG -> CTG, Met -> Leu at start)
    var_start_loss = predict_variant_consequence(
        sequence=ref_seq,
        position_1based=1,
        ref_allele="A",
        alt_allele="C",
        genetic_code_id=1,
        frame=1,
    )
    assert var_start_loss.consequence == VariantClassification.START_LOSS.value
    assert "p.Met1?" in var_start_loss.hgvs_protein

    # 5. Stop Loss: nt 10 T -> C (TAA -> CAA=Gln at stop codon)
    var_stop_loss = predict_variant_consequence(
        sequence=ref_seq,
        position_1based=10,
        ref_allele="T",
        alt_allele="C",
        genetic_code_id=1,
        frame=1,
    )
    assert var_stop_loss.consequence == VariantClassification.STOP_LOSS.value
    assert "ext*" in var_stop_loss.hgvs_protein

    # 6. Frameshift insertion: 1 nt insertion
    var_fs = predict_variant_consequence(
        sequence=ref_seq,
        position_1based=4,
        ref_allele="G",
        alt_allele="GA",
        genetic_code_id=1,
        frame=1,
    )
    assert var_fs.consequence == VariantClassification.FRAMESHIFT.value
    assert "fs" in var_fs.hgvs_protein

    # 7. In-frame deletion: 3 nt deletion
    var_indel = predict_variant_consequence(
        sequence=ref_seq,
        position_1based=4,
        ref_allele="GCC",
        alt_allele="",
        genetic_code_id=1,
        frame=1,
    )
    assert var_indel.consequence == VariantClassification.INFRAME_DELETION.value
    assert "del" in var_indel.hgvs_protein


def test_comparative_translation():
    """Verify DNA sequence pair comparative translation aligning translated peptides."""
    seq_a = "ATGGCCATTTAA"  # MAI*
    seq_b = "ATGACCATTTAA"  # MTI* (Ala -> Thr at pos 2)
    comp = compare_translated_sequences(seq_a, seq_b, genetic_code_id=1, frame=1)
    assert comp.protein_a == "MAI*"
    assert comp.protein_b == "MTI*"
    assert comp.nonsynonymous_substitutions == 1
    assert comp.synonymous_substitutions == 0
    assert len(comp.differences) == 1
    diff = comp.differences[0]
    assert diff.amino_acid_a == "A"
    assert diff.amino_acid_b == "T"
    assert diff.difference_type == "NONSYNONMOUS_SUBSTITUTION" or diff.difference_type == "NONSYNONYMOUS_SUBSTITUTION"


def test_circular_sequence_wrapping():
    """Verify candidate ORF detection wrapping across the origin in circular sequences."""
    # Place a split ORF: Tail has ATG + 30 codons (93 nt), Head has 10 codons + TAA (33 nt)
    # Total ORF = 126 nt -> 41 aa + stop
    head = "GCC" * 10 + "TAA"  # 33 nt
    tail = "ATG" + "GCC" * 30  # 93 nt
    circular_seq = head + "TTT" * 10 + tail  # 33 + 30 + 93 = 156 nt
    orfs_linear = find_frame_orfs_advanced(
        sequence=circular_seq,
        frame=1,
        genetic_code_id=1,
        min_orf_length_aa=30,
        is_circular=False,
    )
    # In linear mode, the split ORF at the tail is partial 3'
    assert any(o.classification == ORFClassification.PARTIAL_3_PRIME.value for o in orfs_linear)

    # In circular mode, it wraps and forms a complete orf
    orfs_circular = find_frame_orfs_advanced(
        sequence=circular_seq,
        frame=1,
        genetic_code_id=1,
        min_orf_length_aa=30,
        is_circular=True,
    )
    wrapped_orfs = [o for o in orfs_circular if o.is_circular_wrapped]
    assert len(wrapped_orfs) >= 1
    w_orf = wrapped_orfs[0]
    assert w_orf.classification == ORFClassification.COMPLETE.value
    assert w_orf.has_start is True
    assert w_orf.has_stop is True


def test_master_advanced_translation_orchestrator():
    """Verify master orchestrator execution returning all unified analytical components."""
    seq = "ATG" + "GCC" * 40 + "TAA" + "ATG" + "AAA" * 35 + "TAG"  # Two complete ORFs
    master = compute_master_advanced_translation(
        sequence=seq,
        genetic_code_id=1,
        min_orf_length_aa=30,
        ranking_metric="aa_length",
        allow_alternative_starts=False,
        is_circular=False,
        compare_genetic_codes=[1, 2, 11],
        bin_size=50,
    )
    assert master.sequence_length == len(seq)
    assert master.orf_count >= 2
    assert master.complete_orf_count >= 2
    assert master.longest_orf_aa >= 40
    assert len(master.six_frame_tracks) == 6
    assert len(master.binned_gc_density) > 0
    assert master.codon_usage_analysis is not None
    assert master.genetic_code_comparison is not None
    assert len(master.all_orfs) >= 2
    assert master.all_orfs[0].molecular_weight_da > 0
    assert master.all_orfs[0].isoelectric_point_pi > 0
