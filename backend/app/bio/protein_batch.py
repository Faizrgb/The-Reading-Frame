"""
Batch Protein Sequence Processing.

Provides bounded, isolated processing for multiple protein sequences to support
multi-FASTA and list inputs without risking catastrophic failure or resource exhaustion.
Strict per-sequence error trapping ensures valid sequences succeed even if others fail.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Optional

from app.config import get_settings
from app.bio.protein import (
    validate_protein_sequence,
    compute_protein_properties,
    compute_advanced_protein_properties,
    ProteinProperties,
    AdvancedProteinProperties,
)

logger = logging.getLogger(__name__)


@dataclass
class BatchProteinInput:
    """A single protein sequence submitted as part of a batch."""
    sequence: str
    id: Optional[str] = None
    label: Optional[str] = None


@dataclass
class BatchProteinOutput:
    """The result of a single protein sequence processed in a batch."""
    status: str  # "success" or "error"
    sequence: str
    id: Optional[str]
    label: Optional[str]
    properties: Optional[ProteinProperties]
    advanced_properties: Optional[AdvancedProteinProperties]
    error: Optional[str]
    warnings: list[str]


@dataclass
class BatchAnalysisResponse:
    """Summary and results for an entire batch of proteins."""
    total_submitted: int
    total_successful: int
    total_failed: int
    results: list[BatchProteinOutput]
    global_errors: list[str]


def parse_protein_multi_fasta(fasta_text: str) -> list[BatchProteinInput]:
    """
    Parse a multi-FASTA string into a list of BatchProteinInput objects.
    """
    inputs: list[BatchProteinInput] = []
    current_header = ""
    current_seq_lines: list[str] = []

    for line in fasta_text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_seq_lines:
                seq = "".join(current_seq_lines)
                inputs.append(BatchProteinInput(
                    sequence=seq,
                    id=None,
                    label=current_header
                ))
            current_header = line[1:].strip()
            current_seq_lines = []
        else:
            current_seq_lines.append(line)

    if current_seq_lines:
        seq = "".join(current_seq_lines)
        inputs.append(BatchProteinInput(
            sequence=seq,
            id=None,
            label=current_header
        ))

    return inputs


def process_protein_batch(
    sequences: list[BatchProteinInput],
    include_advanced: bool = False,
    hydrophobicity_window: int = 9,
    ph_min: float = 0.0,
    ph_max: float = 14.0,
    ph_step: float = 0.5,
    segment_threshold: float = 0.0,
    min_segment_length: int = 5,
    moment_window: int = 11,
) -> BatchAnalysisResponse:
    """
    Process a batch of protein sequences with strict bounds and isolated failure trapping.
    """
    settings = get_settings()
    global_errors: list[str] = []

    if len(sequences) > settings.PROTEIN_BATCH_MAX_SEQUENCES:
        global_errors.append(
            f"Batch contains {len(sequences)} sequences, exceeding the maximum allowed ({settings.PROTEIN_BATCH_MAX_SEQUENCES})."
        )
        return BatchAnalysisResponse(
            total_submitted=len(sequences),
            total_successful=0,
            total_failed=len(sequences),
            results=[],
            global_errors=global_errors,
        )

    total_chars = sum(len(seq.sequence or "") for seq in sequences)
    if total_chars > settings.PROTEIN_BATCH_MAX_TOTAL_CHARS:
        global_errors.append(
            f"Batch contains {total_chars} total characters, exceeding the maximum allowed ({settings.PROTEIN_BATCH_MAX_TOTAL_CHARS})."
        )
        return BatchAnalysisResponse(
            total_submitted=len(sequences),
            total_successful=0,
            total_failed=len(sequences),
            results=[],
            global_errors=global_errors,
        )

    results: list[BatchProteinOutput] = []
    successful = 0
    failed = 0

    for idx, item in enumerate(sequences):
        seq_label = item.label or f"Sequence_{idx + 1}"

        try:
            val_res = validate_protein_sequence(item.sequence)
            if not val_res.is_valid:
                error_msg = "; ".join(val_res.errors)
                results.append(BatchProteinOutput(
                    status="error",
                    sequence=item.sequence,
                    id=item.id,
                    label=seq_label,
                    properties=None,
                    advanced_properties=None,
                    error=error_msg,
                    warnings=val_res.warnings,
                ))
                failed += 1
                continue

            if val_res.clean_length > settings.PROTEIN_BATCH_MAX_SEQUENCE_LENGTH:
                error_msg = f"Sequence length ({val_res.clean_length}) exceeds batch maximum ({settings.PROTEIN_BATCH_MAX_SEQUENCE_LENGTH})."
                results.append(BatchProteinOutput(
                    status="error",
                    sequence=item.sequence,
                    id=item.id,
                    label=seq_label,
                    properties=None,
                    advanced_properties=None,
                    error=error_msg,
                    warnings=val_res.warnings,
                ))
                failed += 1
                continue

            props = compute_protein_properties(val_res.clean_sequence, hydrophobicity_window=hydrophobicity_window)
            adv_props = None

            if include_advanced:
                adv_props = compute_advanced_protein_properties(
                    val_res.clean_sequence,
                    hydrophobicity_window=hydrophobicity_window,
                    ph_min=ph_min,
                    ph_max=ph_max,
                    ph_step=ph_step,
                    segment_threshold=segment_threshold,
                    min_segment_length=min_segment_length,
                    moment_window=moment_window,
                )

            results.append(BatchProteinOutput(
                status="success",
                sequence=val_res.clean_sequence,
                id=item.id,
                label=seq_label,
                properties=props,
                advanced_properties=adv_props,
                error=None,
                warnings=val_res.warnings,
            ))
            successful += 1

        except Exception as e:
            logger.exception(f"Unhandled error processing batch sequence {seq_label}")
            results.append(BatchProteinOutput(
                status="error",
                sequence=item.sequence,
                id=item.id,
                label=seq_label,
                properties=None,
                advanced_properties=None,
                error=f"Internal processing error: {str(e)}",
                warnings=[],
            ))
            failed += 1

    return BatchAnalysisResponse(
        total_submitted=len(sequences),
        total_successful=successful,
        total_failed=failed,
        results=results,
        global_errors=global_errors,
    )
