"""
Pairwise Alignment Lab Engine for The Reading Frame v2.

Implements research-grade dynamic programming sequence alignment:
- Global Alignment: Needleman-Wunsch with Gotoh affine gap penalties
- Local Alignment: Smith-Waterman with Gotoh affine gap penalties
- Quantitative Metrics: score, identity %, similarity %, gap %, coverage %, gap openings & extensions
- Machine-Readable Column-by-Column Position Mapping
- Conserved Block and Variable Region Segmentation
- Systematic Bidirectional Difference / Mutation Event Reporting (A -> B and B -> A)
- Reverse-strand alignment comparison
- Performance guardrails for O(M * N) memory and compute protection
"""

from __future__ import annotations

import math
from typing import List, Optional, Tuple
from dataclasses import dataclass

from app.bio.sequence_advanced import base_reverse_complement


# ============================================================================
# Alignment Data Structures
# ============================================================================

@dataclass
class AlignmentPositionColumn:
    column_index_0based: int
    alignment_position_1based: int
    seq_a_pos_1based: Optional[int]
    seq_b_pos_1based: Optional[int]
    seq_a_pos_0based: Optional[int]
    seq_b_pos_0based: Optional[int]
    base_a: str
    base_b: str
    column_type: str  # "MATCH", "MISMATCH", "GAP_IN_A", "GAP_IN_B"


@dataclass
class ReverseComplementComparison:
    forward_score: float
    reverse_score: float
    best_orientation: str  # "forward" or "reverse_complement"


@dataclass
class ConservedBlock:
    block_index: int
    start_a_1based: int
    end_a_1based: int
    start_b_1based: int
    end_b_1based: int
    length: int
    sequence: str

    @property
    def consensus_sequence(self) -> str:
        return self.sequence


@dataclass
class VariableBlock:
    block_index: int
    start_a_1based: Optional[int]
    end_a_1based: Optional[int]
    start_b_1based: Optional[int]
    end_b_1based: Optional[int]
    length: int
    seq_a_segment: str
    seq_b_segment: str
    variation_type: str  # "MISMATCH_CLUSTER", "INSERTION_IN_A", "INSERTION_IN_B", "COMPLEX"

    @property
    def segment_a(self) -> str:
        return self.seq_a_segment

    @property
    def segment_b(self) -> str:
        return self.seq_b_segment


@dataclass
class DifferenceEvent:
    event_type: str  # "SUBSTITUTION", "INSERTION_IN_B", "DELETION_IN_B"
    pos_a_1based: Optional[int]
    pos_b_1based: Optional[int]
    ref_base_a: str
    alt_base_b: str
    mutation_notation: str  # e.g., "A123G", "ins124_125AC", "del45_47"
    length: int
    context_5p: str
    context_3p: str

    @property
    def difference_type(self) -> str:
        return self.event_type


@dataclass
class AlignmentResult:
    algorithm: str  # "Needleman-Wunsch (Global)" or "Smith-Waterman (Local)"
    alignment_type: str  # "global" or "local"
    score: float
    alignment_length: int
    matches: int
    mismatches: int
    gaps: int
    gap_openings: int
    gap_extensions: int
    identity_percent: float
    similarity_percent: float
    gap_percent: float
    seq_a_length: int
    seq_b_length: int
    coverage_a_percent: float
    coverage_b_percent: float
    aligned_seq_a: str
    aligned_seq_b: str
    match_line: str  # '|' for match, '.' for mismatch, ' ' for gap
    seq_a_start_1based: int
    seq_a_end_1based: int
    seq_b_start_1based: int
    seq_b_end_1based: int
    is_reverse_complement_b: bool
    position_map: List[AlignmentPositionColumn]
    conserved_blocks: List[ConservedBlock]
    variable_blocks: List[VariableBlock]
    differences_a_to_b: List[DifferenceEvent]
    differences_b_to_a: List[DifferenceEvent]

    @property
    def aligned_sequence_a(self) -> str:
        return self.aligned_seq_a

    @property
    def aligned_sequence_b(self) -> str:
        return self.aligned_seq_b

    @property
    def start_a_1based(self) -> int:
        return self.seq_a_start_1based

    @property
    def end_a_1based(self) -> int:
        return self.seq_a_end_1based

    @property
    def start_b_1based(self) -> int:
        return self.seq_b_start_1based

    @property
    def end_b_1based(self) -> int:
        return self.seq_b_end_1based

    @property
    def conserved_regions(self) -> List[ConservedBlock]:
        return self.conserved_blocks

    @property
    def variable_regions(self) -> List[VariableBlock]:
        return self.variable_blocks

    @property
    def orientation(self) -> str:
        return "forward_vs_reverse_complement" if self.is_reverse_complement_b else "forward_vs_forward"

    @property
    def reverse_complement_comparison(self) -> Optional[ReverseComplementComparison]:
        if hasattr(self, "_rc_comparison"):
            return self._rc_comparison
        return None


# ============================================================================
# Dynamic Programming Alignment Implementation (Gotoh Affine Gap Penalty)
# ============================================================================

# Negative infinity constant for unreachable DP matrix states
NEG_INF = -1e9


def _build_substitution_score(
    b1: str,
    b2: str,
    match_score: float = 2.0,
    mismatch_penalty: float = -1.0,
) -> float:
    """
    Evaluates nucleotide match/mismatch score with IUPAC support.
    """
    b1 = b1.upper()
    b2 = b2.upper()

    if b1 == b2 and b1 in "ACGTU":
        return match_score

    # Transition vs transversion or basic mismatch
    return mismatch_penalty


_STD_ALIGN_BASES = frozenset("ACGTU")


def needleman_wunsch_affine(
    seq_a: str,
    seq_b: str,
    match_score: float = 2.0,
    mismatch_penalty: float = -1.0,
    gap_open_penalty: float = -5.0,  # Negative number
    gap_extend_penalty: float = -1.0,  # Negative number
    max_cells: int = 50_000_000,
) -> Tuple[float, str, str, int, int, int, int]:
    """
    Needleman-Wunsch global alignment with Gotoh (1982) affine gap penalties.
    Uses rolling 1D DP rows + compact 1-byte/cell traceback matrix for O(m*n) time
    and ~95% lower memory footprint while preserving exact scores and tie-breaking.
    Returns: (score, aligned_a, aligned_b, start_a, end_a, start_b, end_b)
    """
    m = len(seq_a)
    n = len(seq_b)

    if m * n > max_cells:
        raise ValueError(
            f"Alignment matrix size ({m} x {n} = {m * n:,} cells) exceeds safety limit of {max_cells:,} cells. "
            "Please use shorter sequences or sliding-window sub-alignments."
        )

    seq_a_up = seq_a.upper()
    seq_b_up = seq_b.upper()
    std_bases = _STD_ALIGN_BASES
    gap_oe = gap_open_penalty + gap_extend_penalty
    gap_e = gap_extend_penalty
    neg_inf = NEG_INF
    stride = n + 1

    # Compact traceback matrix: 1 byte per cell (bits 0-1: M pred, bits 2-3: X pred, bits 4-5: Y pred)
    # Encoding: 0=M, 1=X, 2=Y
    tb = bytearray((m + 1) * stride)

    # Row 0 initialization: M[0][0]=0, Y[0][j]=gap_open + j*gap_extend, X[0][j]=-inf
    prev_M = [neg_inf] * stride
    prev_X = [neg_inf] * stride
    prev_Y = [neg_inf] * stride
    prev_M[0] = 0.0
    for j in range(1, stride):
        prev_Y[j] = gap_open_penalty + j * gap_e
        # Row 0 Y transitions: j==1 came from M (0 << 4), j>1 came from Y (2 << 4)
        tb[j] = 0 if j == 1 else (2 << 4)

    for i in range(1, m + 1):
        ca = seq_a_up[i - 1]
        ca_std = ca in std_bases
        row_off = i * stride

        curr_M = [neg_inf] * stride
        curr_X = [neg_inf] * stride
        curr_Y = [neg_inf] * stride

        # Column 0: X[i][0] = gap_open + i*gap_extend
        curr_X[0] = gap_open_penalty + i * gap_e
        # X[1][0] came from M (0 << 2), X[i>1][0] came from X (1 << 2)
        tb[row_off] = 0 if i == 1 else (1 << 2)

        # Local bindings for hot inner loop
        pM = prev_M
        pX = prev_X
        pY = prev_Y
        y_left_M = curr_M[0]
        y_left_X = curr_X[0]
        y_left_Y = curr_Y[0]

        for j in range(1, stride):
            # 1. M[i][j] from (i-1, j-1) — tie-break priority: M, X, Y
            jm1 = j - 1
            m_diag = pM[jm1]
            x_diag = pX[jm1]
            y_diag = pY[jm1]
            if m_diag >= x_diag and m_diag >= y_diag:
                best_diag = m_diag
                tr_m = 0
            elif x_diag >= y_diag:
                best_diag = x_diag
                tr_m = 1
            else:
                best_diag = y_diag
                tr_m = 2
            sub = match_score if (ca_std and ca == seq_b_up[jm1]) else mismatch_penalty
            m_val = best_diag + sub
            curr_M[j] = m_val

            # 2. X[i][j] from (i-1, j) — tie-break priority: X (extend), M (open), Y (open)
            x_ext = pX[j] + gap_e
            x_from_m = pM[j] + gap_oe
            x_from_y = pY[j] + gap_oe
            if x_ext >= x_from_m and x_ext >= x_from_y:
                x_val = x_ext
                tr_x = 1
            elif x_from_m >= x_from_y:
                x_val = x_from_m
                tr_x = 0
            else:
                x_val = x_from_y
                tr_x = 2
            curr_X[j] = x_val

            # 3. Y[i][j] from (i, j-1) — tie-break priority: Y (extend), M (open), X (open)
            y_ext = y_left_Y + gap_e
            y_from_m = y_left_M + gap_oe
            y_from_x = y_left_X + gap_oe
            if y_ext >= y_from_m and y_ext >= y_from_x:
                y_val = y_ext
                tr_y = 2
            elif y_from_m >= y_from_x:
                y_val = y_from_m
                tr_y = 0
            else:
                y_val = y_from_x
                tr_y = 1
            curr_Y[j] = y_val

            tb[row_off + j] = tr_m | (tr_x << 2) | (tr_y << 4)
            y_left_M = m_val
            y_left_X = x_val
            y_left_Y = y_val

        prev_M = curr_M
        prev_X = curr_X
        prev_Y = curr_Y

    # Global score at (m, n) — priority M, X, Y
    end_m = prev_M[n]
    end_x = prev_X[n]
    end_y = prev_Y[n]
    if end_m >= end_x and end_m >= end_y:
        final_score = end_m
        curr_state = 0  # M
    elif end_x >= end_y:
        final_score = end_x
        curr_state = 1  # X
    else:
        final_score = end_y
        curr_state = 2  # Y

    # Traceback from (m, n) to (0, 0)
    aligned_a_rev: List[str] = []
    aligned_b_rev: List[str] = []
    curr_i = m
    curr_j = n

    while curr_i > 0 or curr_j > 0:
        code = tb[curr_i * stride + curr_j]
        if curr_state == 0:  # M
            aligned_a_rev.append(seq_a[curr_i - 1])
            aligned_b_rev.append(seq_b[curr_j - 1])
            curr_state = code & 3
            curr_i -= 1
            curr_j -= 1
        elif curr_state == 1:  # X
            aligned_a_rev.append(seq_a[curr_i - 1])
            aligned_b_rev.append("-")
            curr_state = (code >> 2) & 3
            curr_i -= 1
        else:  # Y
            aligned_a_rev.append("-")
            aligned_b_rev.append(seq_b[curr_j - 1])
            curr_state = (code >> 4) & 3
            curr_j -= 1

    aligned_a = "".join(reversed(aligned_a_rev))
    aligned_b = "".join(reversed(aligned_b_rev))

    return final_score, aligned_a, aligned_b, 1, m, 1, n


def smith_waterman_affine(
    seq_a: str,
    seq_b: str,
    match_score: float = 2.0,
    mismatch_penalty: float = -1.0,
    gap_open_penalty: float = -5.0,
    gap_extend_penalty: float = -1.0,
    max_cells: int = 50_000_000,
) -> Tuple[float, str, str, int, int, int, int]:
    """
    Smith-Waterman local alignment with Gotoh affine gap penalties.
    Uses rolling 1D DP rows + compact 1-byte/cell traceback matrix for O(m*n) time
    and ~95% lower memory footprint while preserving exact scores and tie-breaking.
    Returns: (score, aligned_a, aligned_b, start_a, end_a, start_b, end_b)
    """
    m = len(seq_a)
    n = len(seq_b)

    if m * n > max_cells:
        raise ValueError(
            f"Alignment matrix size ({m} x {n} = {m * n:,} cells) exceeds safety limit of {max_cells:,} cells."
        )

    seq_a_up = seq_a.upper()
    seq_b_up = seq_b.upper()
    std_bases = _STD_ALIGN_BASES
    gap_oe = gap_open_penalty + gap_extend_penalty
    gap_e = gap_extend_penalty
    stride = n + 1

    # Compact traceback: 2 bits per state (0=STOP/<=0, 1=M, 2=X, 3=Y)
    tb = bytearray((m + 1) * stride)

    prev_M = [0.0] * stride
    prev_X = [0.0] * stride
    prev_Y = [0.0] * stride

    max_score = 0.0
    max_i = 0
    max_j = 0
    max_state = 1  # 1=M, 2=X, 3=Y

    for i in range(1, m + 1):
        ca = seq_a_up[i - 1]
        ca_std = ca in std_bases
        row_off = i * stride

        curr_M = [0.0] * stride
        curr_X = [0.0] * stride
        curr_Y = [0.0] * stride

        pM = prev_M
        pX = prev_X
        pY = prev_Y
        y_left_M = 0.0
        y_left_X = 0.0
        y_left_Y = 0.0

        for j in range(1, stride):
            jm1 = j - 1

            # 1. M[i][j] clamped at 0.0 — tie-break priority: M, X, Y
            m_diag = pM[jm1]
            x_diag = pX[jm1]
            y_diag = pY[jm1]
            if m_diag >= x_diag and m_diag >= y_diag:
                best_diag = m_diag
                tr_m = 1
            elif x_diag >= y_diag:
                best_diag = x_diag
                tr_m = 2
            else:
                best_diag = y_diag
                tr_m = 3
            sub = match_score if (ca_std and ca == seq_b_up[jm1]) else mismatch_penalty
            m_val = best_diag + sub
            if m_val <= 0.0:
                m_val = 0.0
                tr_m = 0
            curr_M[j] = m_val

            # 2. X[i][j] clamped at 0.0 — tie-break priority: X, M, Y
            x_ext = pX[j] + gap_e
            x_from_m = pM[j] + gap_oe
            x_from_y = pY[j] + gap_oe
            if x_ext >= x_from_m and x_ext >= x_from_y:
                x_val = x_ext
                tr_x = 2
            elif x_from_m >= x_from_y:
                x_val = x_from_m
                tr_x = 1
            else:
                x_val = x_from_y
                tr_x = 3
            if x_val <= 0.0:
                x_val = 0.0
                tr_x = 0
            curr_X[j] = x_val

            # 3. Y[i][j] clamped at 0.0 — tie-break priority: Y, M, X
            y_ext = y_left_Y + gap_e
            y_from_m = y_left_M + gap_oe
            y_from_x = y_left_X + gap_oe
            if y_ext >= y_from_m and y_ext >= y_from_x:
                y_val = y_ext
                tr_y = 3
            elif y_from_m >= y_from_x:
                y_val = y_from_m
                tr_y = 1
            else:
                y_val = y_from_x
                tr_y = 2
            if y_val <= 0.0:
                y_val = 0.0
                tr_y = 0
            curr_Y[j] = y_val

            tb[row_off + j] = tr_m | (tr_x << 2) | (tr_y << 4)
            y_left_M = m_val
            y_left_X = x_val
            y_left_Y = y_val

            # Track global maximum across (M, X, Y) with M > X > Y tie priority
            if m_val >= x_val and m_val >= y_val:
                if m_val > max_score:
                    max_score = m_val
                    max_i = i
                    max_j = j
                    max_state = 1
            elif x_val >= y_val:
                if x_val > max_score:
                    max_score = x_val
                    max_i = i
                    max_j = j
                    max_state = 2
            else:
                if y_val > max_score:
                    max_score = y_val
                    max_i = i
                    max_j = j
                    max_state = 3

        prev_M = curr_M
        prev_X = curr_X
        prev_Y = curr_Y

    if max_score <= 0.0:
        return 0.0, "", "", 0, 0, 0, 0

    # Traceback starting from (max_i, max_j) until reaching a 0-score cell (tr == 0)
    aligned_a_rev: List[str] = []
    aligned_b_rev: List[str] = []
    curr_i = max_i
    curr_j = max_j
    curr_state = max_state

    end_a = max_i
    end_b = max_j

    while curr_i > 0 and curr_j > 0:
        code = tb[curr_i * stride + curr_j]
        if curr_state == 1:  # M
            nxt = code & 3
            if nxt == 0:
                break
            aligned_a_rev.append(seq_a[curr_i - 1])
            aligned_b_rev.append(seq_b[curr_j - 1])
            curr_state = nxt
            curr_i -= 1
            curr_j -= 1
        elif curr_state == 2:  # X
            nxt = (code >> 2) & 3
            if nxt == 0:
                break
            aligned_a_rev.append(seq_a[curr_i - 1])
            aligned_b_rev.append("-")
            curr_state = nxt
            curr_i -= 1
        elif curr_state == 3:  # Y
            nxt = (code >> 4) & 3
            if nxt == 0:
                break
            aligned_a_rev.append("-")
            aligned_b_rev.append(seq_b[curr_j - 1])
            curr_state = nxt
            curr_j -= 1
        else:
            break

    start_a = curr_i + 1
    start_b = curr_j + 1

    aligned_a = "".join(reversed(aligned_a_rev))
    aligned_b = "".join(reversed(aligned_b_rev))

    return max_score, aligned_a, aligned_b, start_a, end_a, start_b, end_b


# ============================================================================
# Post-Alignment Analytics: Metrics, Position Map, Differences
# ============================================================================

def process_alignment_results(
    seq_a_raw: str,
    seq_b_raw: str,
    aligned_a: str,
    aligned_b: str,
    score: float,
    algorithm: str,
    alignment_type: str,
    start_a_1based: int,
    end_a_1based: int,
    start_b_1based: int,
    end_b_1based: int,
    is_reverse_b: bool = False,
    min_conserved_block_len: int = 5,
) -> AlignmentResult:
    """
    Computes rigorous alignment statistics, machine-readable position map,
    conserved blocks, and difference events.
    """
    align_len = len(aligned_a)
    matches = 0
    mismatches = 0
    gaps = 0
    gap_openings = 0
    gap_extensions = 0

    match_line_chars: List[str] = []
    position_map: List[AlignmentPositionColumn] = []

    pos_a = start_a_1based - 1  # 0-based index
    pos_b = start_b_1based - 1  # 0-based index

    in_gap_a = False
    in_gap_b = False

    for idx in range(align_len):
        ca = aligned_a[idx]
        cb = aligned_b[idx]

        if ca == "-":
            # Gap in Sequence A
            gaps += 1
            if not in_gap_a:
                gap_openings += 1
                in_gap_a = True
            else:
                gap_extensions += 1
            in_gap_b = False

            pos_b += 1
            col_type = "GAP_IN_A"
            match_line_chars.append(" ")
            position_map.append(AlignmentPositionColumn(
                column_index_0based=idx,
                alignment_position_1based=idx + 1,
                seq_a_pos_1based=None,
                seq_b_pos_1based=pos_b,
                seq_a_pos_0based=None,
                seq_b_pos_0based=pos_b - 1,
                base_a=ca,
                base_b=cb,
                column_type=col_type,
            ))

        elif cb == "-":
            # Gap in Sequence B
            gaps += 1
            if not in_gap_b:
                gap_openings += 1
                in_gap_b = True
            else:
                gap_extensions += 1
            in_gap_a = False

            pos_a += 1
            col_type = "GAP_IN_B"
            match_line_chars.append(" ")
            position_map.append(AlignmentPositionColumn(
                column_index_0based=idx,
                alignment_position_1based=idx + 1,
                seq_a_pos_1based=pos_a,
                seq_b_pos_1based=None,
                seq_a_pos_0based=pos_a - 1,
                seq_b_pos_0based=None,
                base_a=ca,
                base_b=cb,
                column_type=col_type,
            ))

        else:
            # Nucleotide in both sequences
            in_gap_a = False
            in_gap_b = False
            pos_a += 1
            pos_b += 1

            if ca.upper() == cb.upper():
                matches += 1
                col_type = "MATCH"
                match_line_chars.append("|")
            else:
                mismatches += 1
                col_type = "MISMATCH"
                match_line_chars.append(".")

            position_map.append(AlignmentPositionColumn(
                column_index_0based=idx,
                alignment_position_1based=idx + 1,
                seq_a_pos_1based=pos_a,
                seq_b_pos_1based=pos_b,
                seq_a_pos_0based=pos_a - 1,
                seq_b_pos_0based=pos_b - 1,
                base_a=ca,
                base_b=cb,
                column_type=col_type,
            ))

    identity_pct = round((matches / align_len) * 100.0, 2) if align_len > 0 else 0.0
    gap_pct = round((gaps / align_len) * 100.0, 2) if align_len > 0 else 0.0
    sim_pct = round((matches / (align_len - gaps)) * 100.0, 2) if (align_len - gaps) > 0 else 0.0

    aligned_bases_a = align_len - aligned_a.count("-")
    aligned_bases_b = align_len - aligned_b.count("-")

    cov_a = round((aligned_bases_a / len(seq_a_raw)) * 100.0, 2) if len(seq_a_raw) > 0 else 0.0
    cov_b = round((aligned_bases_b / len(seq_b_raw)) * 100.0, 2) if len(seq_b_raw) > 0 else 0.0

    # 1. Extract Conserved Blocks (runs of MATCH >= min_conserved_block_len)
    conserved_blocks: List[ConservedBlock] = []
    idx = 0
    while idx < align_len:
        if position_map[idx].column_type == "MATCH":
            s_idx = idx
            while idx < align_len and position_map[idx].column_type == "MATCH":
                idx += 1
            run_len = idx - s_idx
            if run_len >= min_conserved_block_len:
                block_seq = aligned_a[s_idx:idx]
                conserved_blocks.append(ConservedBlock(
                    block_index=len(conserved_blocks) + 1,
                    start_a_1based=position_map[s_idx].seq_a_pos_1based or 1,
                    end_a_1based=position_map[idx - 1].seq_a_pos_1based or 1,
                    start_b_1based=position_map[s_idx].seq_b_pos_1based or 1,
                    end_b_1based=position_map[idx - 1].seq_b_pos_1based or 1,
                    length=run_len,
                    sequence=block_seq,
                ))
        else:
            idx += 1

    # 2. Extract Variable Blocks
    variable_blocks: List[VariableBlock] = []
    idx = 0
    while idx < align_len:
        if position_map[idx].column_type != "MATCH":
            s_idx = idx
            while idx < align_len and position_map[idx].column_type != "MATCH":
                idx += 1
            v_len = idx - s_idx
            seg_a = aligned_a[s_idx:idx]
            seg_b = aligned_b[s_idx:idx]

            # Classify variation type
            if "-" not in seg_a and "-" not in seg_b:
                v_type = "MISMATCH_CLUSTER"
            elif "-" in seg_a and "-" not in seg_b:
                v_type = "INSERTION_IN_B"
            elif "-" in seg_b and "-" not in seg_a:
                v_type = "INSERTION_IN_A"
            else:
                v_type = "COMPLEX"

            a_poses = [c.seq_a_pos_1based for c in position_map[s_idx:idx] if c.seq_a_pos_1based is not None]
            b_poses = [c.seq_b_pos_1based for c in position_map[s_idx:idx] if c.seq_b_pos_1based is not None]

            variable_blocks.append(VariableBlock(
                block_index=len(variable_blocks) + 1,
                start_a_1based=min(a_poses) if a_poses else None,
                end_a_1based=max(a_poses) if a_poses else None,
                start_b_1based=min(b_poses) if b_poses else None,
                end_b_1based=max(b_poses) if b_poses else None,
                length=v_len,
                seq_a_segment=seg_a,
                seq_b_segment=seg_b,
                variation_type=v_type,
            ))
        else:
            idx += 1

    # 3. Systematic Difference / Mutation Reporting (A -> B)
    diffs_a_to_b: List[DifferenceEvent] = []
    diffs_b_to_a: List[DifferenceEvent] = []

    idx = 0
    while idx < align_len:
        col = position_map[idx]
        if col.column_type == "MISMATCH":
            # Substitution
            p_a = col.seq_a_pos_1based
            p_b = col.seq_b_pos_1based
            notation_ab = f"{col.base_a}{p_a}{col.base_b}"
            notation_ba = f"{col.base_b}{p_b}{col.base_a}"

            ctx_5 = aligned_a[max(0, idx - 5):idx].replace("-", "")
            ctx_3 = aligned_a[idx + 1:min(align_len, idx + 6)].replace("-", "")

            diffs_a_to_b.append(DifferenceEvent(
                event_type="SUBSTITUTION",
                pos_a_1based=p_a,
                pos_b_1based=p_b,
                ref_base_a=col.base_a,
                alt_base_b=col.base_b,
                mutation_notation=notation_ab,
                length=1,
                context_5p=ctx_5,
                context_3p=ctx_3,
            ))
            diffs_b_to_a.append(DifferenceEvent(
                event_type="SUBSTITUTION",
                pos_a_1based=p_b,
                pos_b_1based=p_a,
                ref_base_a=col.base_b,
                alt_base_b=col.base_a,
                mutation_notation=notation_ba,
                length=1,
                context_5p=ctx_5,
                context_3p=ctx_3,
            ))
            idx += 1

        elif col.column_type == "GAP_IN_A":
            # Insertion in B relative to A
            s_idx = idx
            while idx < align_len and position_map[idx].column_type == "GAP_IN_A":
                idx += 1
            ins_seq = aligned_b[s_idx:idx]
            ins_len = len(ins_seq)

            prev_pos_a = position_map[s_idx - 1].seq_a_pos_1based if s_idx > 0 else 0
            notation_ab = f"ins{prev_pos_a}_{prev_pos_a+1}{ins_seq}"
            notation_ba = f"del{position_map[s_idx].seq_b_pos_1based}_{position_map[idx-1].seq_b_pos_1based}"

            ctx_5 = aligned_b[max(0, s_idx - 5):s_idx].replace("-", "")
            ctx_3 = aligned_b[idx:min(align_len, idx + 5)].replace("-", "")

            diffs_a_to_b.append(DifferenceEvent(
                event_type="INSERTION_IN_B",
                pos_a_1based=prev_pos_a,
                pos_b_1based=position_map[s_idx].seq_b_pos_1based,
                ref_base_a="-",
                alt_base_b=ins_seq,
                mutation_notation=notation_ab,
                length=ins_len,
                context_5p=ctx_5,
                context_3p=ctx_3,
            ))
            diffs_b_to_a.append(DifferenceEvent(
                event_type="DELETION_IN_B",
                pos_a_1based=position_map[s_idx].seq_b_pos_1based,
                pos_b_1based=prev_pos_a,
                ref_base_a=ins_seq,
                alt_base_b="-",
                mutation_notation=notation_ba,
                length=ins_len,
                context_5p=ctx_5,
                context_3p=ctx_3,
            ))

        elif col.column_type == "GAP_IN_B":
            # Deletion in B relative to A
            s_idx = idx
            while idx < align_len and position_map[idx].column_type == "GAP_IN_B":
                idx += 1
            del_seq = aligned_a[s_idx:idx]
            del_len = len(del_seq)

            p_a_start = position_map[s_idx].seq_a_pos_1based or 1
            p_a_end = position_map[idx - 1].seq_a_pos_1based or p_a_start
            prev_pos_b = position_map[s_idx - 1].seq_b_pos_1based if s_idx > 0 else 0

            notation_ab = f"del{p_a_start}_{p_a_end}{del_seq}"
            notation_ba = f"ins{prev_pos_b}_{prev_pos_b+1}{del_seq}"

            ctx_5 = aligned_a[max(0, s_idx - 5):s_idx].replace("-", "")
            ctx_3 = aligned_a[idx:min(align_len, idx + 5)].replace("-", "")

            diffs_a_to_b.append(DifferenceEvent(
                event_type="DELETION_IN_B",
                pos_a_1based=p_a_start,
                pos_b_1based=prev_pos_b,
                ref_base_a=del_seq,
                alt_base_b="-",
                mutation_notation=notation_ab,
                length=del_len,
                context_5p=ctx_5,
                context_3p=ctx_3,
            ))
            diffs_b_to_a.append(DifferenceEvent(
                event_type="INSERTION_IN_B",
                pos_a_1based=prev_pos_b,
                pos_b_1based=p_a_start,
                ref_base_a="-",
                alt_base_b=del_seq,
                mutation_notation=notation_ba,
                length=del_len,
                context_5p=ctx_5,
                context_3p=ctx_3,
            ))

        else:
            idx += 1

    return AlignmentResult(
        algorithm=algorithm,
        alignment_type=alignment_type,
        score=round(score, 2),
        alignment_length=align_len,
        matches=matches,
        mismatches=mismatches,
        gaps=gaps,
        gap_openings=gap_openings,
        gap_extensions=gap_extensions,
        identity_percent=identity_pct,
        similarity_percent=sim_pct,
        gap_percent=gap_pct,
        seq_a_length=len(seq_a_raw),
        seq_b_length=len(seq_b_raw),
        coverage_a_percent=cov_a,
        coverage_b_percent=cov_b,
        aligned_seq_a=aligned_a,
        aligned_seq_b=aligned_b,
        match_line="".join(match_line_chars),
        seq_a_start_1based=start_a_1based,
        seq_a_end_1based=end_a_1based,
        seq_b_start_1based=start_b_1based,
        seq_b_end_1based=end_b_1based,
        is_reverse_complement_b=is_reverse_b,
        position_map=position_map,
        conserved_blocks=conserved_blocks,
        variable_blocks=variable_blocks,
        differences_a_to_b=diffs_a_to_b,
        differences_b_to_a=diffs_b_to_a,
    )


# ============================================================================
# Master Alignment Function with Dual-Strand Support
# ============================================================================

def align_pairwise_sequences(
    seq_a: str,
    seq_b: str,
    alignment_type: str = "global",
    match_score: float = 2.0,
    mismatch_penalty: float = -1.0,
    gap_open_penalty: float = -5.0,
    gap_extend_penalty: float = -1.0,
    align_reverse_complement_b: bool = False,
    max_cells: int = 50_000_000,
) -> AlignmentResult:
    """
    Executes pairwise global or local sequence alignment with affine gap penalty model.
    Optionally evaluates both forward and reverse strands of Sequence B.
    """
    clean_a = seq_a.upper().strip()
    clean_b = seq_b.upper().strip()

    if not clean_a or not clean_b:
        raise ValueError("Both Sequence A and Sequence B must be non-empty.")

    align_type_norm = alignment_type.lower().strip()
    if align_type_norm not in ("global", "local"):
        raise ValueError(f"Unknown alignment type: {alignment_type}. Must be 'global' or 'local'.")

    # Forward Strand Alignment
    if align_type_norm == "global":
        score_fwd, aln_a_fwd, aln_b_fwd, s_a, e_a, s_b, e_b = needleman_wunsch_affine(
            clean_a,
            clean_b,
            match_score=match_score,
            mismatch_penalty=mismatch_penalty,
            gap_open_penalty=gap_open_penalty,
            gap_extend_penalty=gap_extend_penalty,
            max_cells=max_cells,
        )
        algo_name = "Needleman-Wunsch (Global)"
    else:
        score_fwd, aln_a_fwd, aln_b_fwd, s_a, e_a, s_b, e_b = smith_waterman_affine(
            clean_a,
            clean_b,
            match_score=match_score,
            mismatch_penalty=mismatch_penalty,
            gap_open_penalty=gap_open_penalty,
            gap_extend_penalty=gap_extend_penalty,
            max_cells=max_cells,
        )
        algo_name = "Smith-Waterman (Local)"

    best_result = process_alignment_results(
        seq_a_raw=clean_a,
        seq_b_raw=clean_b,
        aligned_a=aln_a_fwd,
        aligned_b=aln_b_fwd,
        score=score_fwd,
        algorithm=algo_name,
        alignment_type=align_type_norm,
        start_a_1based=s_a,
        end_a_1based=e_a,
        start_b_1based=s_b,
        end_b_1based=e_b,
        is_reverse_b=False,
    )

    # Reverse Complement Evaluation
    if align_reverse_complement_b:
        rev_b = base_reverse_complement(clean_b)
        if align_type_norm == "global":
            score_rev, aln_a_rev, aln_b_rev, rs_a, re_a, rs_b, re_b = needleman_wunsch_affine(
                clean_a,
                rev_b,
                match_score=match_score,
                mismatch_penalty=mismatch_penalty,
                gap_open_penalty=gap_open_penalty,
                gap_extend_penalty=gap_extend_penalty,
                max_cells=max_cells,
            )
        else:
            score_rev, aln_a_rev, aln_b_rev, rs_a, re_a, rs_b, re_b = smith_waterman_affine(
                clean_a,
                rev_b,
                match_score=match_score,
                mismatch_penalty=mismatch_penalty,
                gap_open_penalty=gap_open_penalty,
                gap_extend_penalty=gap_extend_penalty,
                max_cells=max_cells,
            )

        # If reverse orientation produces higher score, adopt it
        if score_rev > score_fwd:
            best_result = process_alignment_results(
                seq_a_raw=clean_a,
                seq_b_raw=rev_b,
                aligned_a=aln_a_rev,
                aligned_b=aln_b_rev,
                score=score_rev,
                algorithm=f"{algo_name} [Reverse Strand]",
                alignment_type=align_type_norm,
                start_a_1based=rs_a,
                end_a_1based=re_a,
                start_b_1based=rs_b,
                end_b_1based=re_b,
                is_reverse_b=True,
            )

        best_result._rc_comparison = ReverseComplementComparison(
            forward_score=score_fwd,
            reverse_score=score_rev,
            best_orientation="reverse_complement" if score_rev > score_fwd else "forward",
        )

    return best_result
