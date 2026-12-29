"""
SQLAlchemy database models for The Reading Frame.

Schema designed around biological analytical entities, not UI pages.
Supports lineage tracking from sequence → translation → ORF → protein.
"""

from __future__ import annotations

import uuid
from datetime import datetime, timezone

from sqlalchemy import (
    Column, String, Integer, Float, Text, Boolean, DateTime,
    ForeignKey, JSON
)
from sqlalchemy.dialects.postgresql import JSONB
from sqlalchemy.orm import DeclarativeBase, relationship


def _utcnow() -> datetime:
    return datetime.now(timezone.utc)


def _new_uuid() -> str:
    return str(uuid.uuid4())


class Base(DeclarativeBase):
    pass


class Sequence(Base):
    """
    A biological sequence entity — the root of all analytical lineage.
    Stores the canonical, validated, clean sequence.
    """
    __tablename__ = "sequences"

    id = Column(String(36), primary_key=True, default=_new_uuid)
    # Sequence content
    clean_sequence = Column(Text, nullable=False)
    sequence_hash = Column(String(64), nullable=False, index=True)  # SHA-256
    length = Column(Integer, nullable=False)
    sequence_type = Column(String(20), nullable=False, default="dna")  # dna / rna / protein
    # Input metadata
    input_type = Column(String(20), nullable=False, default="raw")   # raw / fasta / upload
    fasta_header = Column(String(500), nullable=True)
    fasta_id = Column(String(200), nullable=True)
    fasta_description = Column(Text, nullable=True)
    original_filename = Column(String(255), nullable=True)
    # Normalization notes
    normalization_notes = Column(JSON, nullable=True)
    # Timestamps
    created_at = Column(DateTime(timezone=True), default=_utcnow, nullable=False)
    # Relationships
    sequence_analyses = relationship("SequenceAnalysis", back_populates="sequence", cascade="all, delete-orphan")
    advanced_analyses = relationship("SequenceAdvancedAnalysis", back_populates="sequence", cascade="all, delete-orphan")
    translations = relationship("Translation", back_populates="sequence", cascade="all, delete-orphan")
    advanced_translations = relationship("TranslationAdvancedAnalysis", back_populates="sequence", cascade="all, delete-orphan")


class SequenceAnalysis(Base):
    """
    Results of a Sequence Analysis run on a Sequence.
    Stores computed statistics, validation results, and warnings.
    """
    __tablename__ = "sequence_analyses"

    id = Column(String(36), primary_key=True, default=_new_uuid)
    sequence_id = Column(String(36), ForeignKey("sequences.id"), nullable=False, index=True)
    # Validation
    is_valid = Column(Boolean, nullable=False)
    errors = Column(JSON, nullable=True)
    warnings = Column(JSON, nullable=True)
    normalization_notes = Column(JSON, nullable=True)
    invalid_characters = Column(JSON, nullable=True)
    ambiguous_bases = Column(JSON, nullable=True)
    # Statistics
    length = Column(Integer, nullable=True)
    a_count = Column(Integer, nullable=True)
    t_count = Column(Integer, nullable=True)
    g_count = Column(Integer, nullable=True)
    c_count = Column(Integer, nullable=True)
    ambiguous_count = Column(Integer, nullable=True)
    gc_percent = Column(Float, nullable=True)
    at_percent = Column(Float, nullable=True)
    a_percent = Column(Float, nullable=True)
    t_percent = Column(Float, nullable=True)
    g_percent = Column(Float, nullable=True)
    c_percent = Column(Float, nullable=True)
    composition_warning = Column(Text, nullable=True)
    # Provenance
    software_version = Column(String(50), nullable=True)
    biopython_version = Column(String(50), nullable=True)
    created_at = Column(DateTime(timezone=True), default=_utcnow, nullable=False)
    # Relationships
    sequence = relationship("Sequence", back_populates="sequence_analyses")


class Translation(Base):
    """
    A six-frame translation result for a Sequence.
    Records the settings used so results are reproducible.
    """
    __tablename__ = "translations"

    id = Column(String(36), primary_key=True, default=_new_uuid)
    sequence_id = Column(String(36), ForeignKey("sequences.id"), nullable=False, index=True)
    # Settings used
    genetic_code_id = Column(Integer, nullable=False, default=1)
    genetic_code_name = Column(String(200), nullable=True)
    min_orf_length_aa = Column(Integer, nullable=False, default=30)
    # Summary
    orf_count = Column(Integer, nullable=True)
    reverse_complement = Column(Text, nullable=True)
    # Full frames + ORFs stored as JSON
    frames_json = Column(JSON, nullable=True)
    orfs_json = Column(JSON, nullable=True)
    # Provenance
    software_version = Column(String(50), nullable=True)
    biopython_version = Column(String(50), nullable=True)
    created_at = Column(DateTime(timezone=True), default=_utcnow, nullable=False)
    # Relationships
    sequence = relationship("Sequence", back_populates="translations")
    orf_candidates = relationship("ORFCandidate", back_populates="translation", cascade="all, delete-orphan")


class ORFCandidate(Base):
    """
    A detected candidate ORF from a Translation.
    Provenance tracks frame, strand, coordinates, and parent translation.
    """
    __tablename__ = "orf_candidates"

    id = Column(String(36), primary_key=True, default=_new_uuid)
    translation_id = Column(String(36), ForeignKey("translations.id"), nullable=False, index=True)
    sequence_id = Column(String(36), ForeignKey("sequences.id"), nullable=False)
    # Frame info
    frame = Column(Integer, nullable=False)          # +1/+2/+3/-1/-2/-3
    strand = Column(String(1), nullable=False)        # + / -
    frame_offset = Column(Integer, nullable=False)    # 0/1/2
    # Coordinates (0-based on original sequence)
    nt_start = Column(Integer, nullable=False)
    nt_end = Column(Integer, nullable=False)
    nt_length = Column(Integer, nullable=False)
    aa_length = Column(Integer, nullable=False)
    start_codon = Column(String(3), nullable=True)
    stop_codon = Column(String(3), nullable=True)
    has_stop = Column(Boolean, nullable=False, default=True)
    # Sequence
    protein_sequence = Column(Text, nullable=False)
    # Timestamps
    created_at = Column(DateTime(timezone=True), default=_utcnow, nullable=False)
    # Relationships
    translation = relationship("Translation", back_populates="orf_candidates")
    protein_analyses = relationship("ProteinAnalysis", back_populates="orf_candidate")


class Protein(Base):
    """
    A protein entity — either from an ORF or directly entered.
    Tracks provenance to its originating ORF where applicable.
    """
    __tablename__ = "proteins"

    id = Column(String(36), primary_key=True, default=_new_uuid)
    # Sequence
    clean_sequence = Column(Text, nullable=False)
    length = Column(Integer, nullable=False)
    # Provenance (nullable — may be direct input)
    source_type = Column(String(20), nullable=False, default="direct")  # direct / orf
    orf_candidate_id = Column(String(36), ForeignKey("orf_candidates.id"), nullable=True)
    source_sequence_id = Column(String(36), ForeignKey("sequences.id"), nullable=True)
    source_frame = Column(Integer, nullable=True)
    source_strand = Column(String(1), nullable=True)
    source_nt_start = Column(Integer, nullable=True)
    source_nt_end = Column(Integer, nullable=True)
    source_genetic_code_id = Column(Integer, nullable=True)
    # User label (optional)
    label = Column(String(255), nullable=True)
    created_at = Column(DateTime(timezone=True), default=_utcnow, nullable=False)
    # Relationships
    protein_analyses = relationship("ProteinAnalysis", back_populates="protein", cascade="all, delete-orphan")
    structures = relationship("ProteinStructure", back_populates="protein", cascade="all, delete-orphan")


class ProteinAnalysis(Base):
    """
    Computed physicochemical properties for a Protein.
    """
    __tablename__ = "protein_analyses"

    id = Column(String(36), primary_key=True, default=_new_uuid)
    protein_id = Column(String(36), ForeignKey("proteins.id"), nullable=False, index=True)
    orf_candidate_id = Column(String(36), ForeignKey("orf_candidates.id"), nullable=True)
    # Properties
    molecular_weight = Column(Float, nullable=True)
    theoretical_pi = Column(Float, nullable=True)
    instability_index = Column(Float, nullable=True)
    instability_class = Column(String(50), nullable=True)
    gravy = Column(Float, nullable=True)
    aliphatic_index = Column(Float, nullable=True)
    aromaticity = Column(Float, nullable=True)
    extinction_coefficient_reduced = Column(Float, nullable=True)
    extinction_coefficient_oxidized = Column(Float, nullable=True)
    charge_at_ph7 = Column(Float, nullable=True)
    helix_fraction = Column(Float, nullable=True)
    sheet_fraction = Column(Float, nullable=True)
    coil_fraction = Column(Float, nullable=True)
    # Full result as JSON (includes composition, profile)
    full_result_json = Column(JSON, nullable=True)
    # Provenance
    hydrophobicity_window = Column(Integer, nullable=True)
    software_version = Column(String(50), nullable=True)
    biopython_version = Column(String(50), nullable=True)
    created_at = Column(DateTime(timezone=True), default=_utcnow, nullable=False)
    # Relationships
    protein = relationship("Protein", back_populates="protein_analyses")
    orf_candidate = relationship("ORFCandidate", back_populates="protein_analyses")


class AMRAnalysis(Base):
    """
    Persistence model for Antimicrobial Resistance (AMR) Analysis runs.
    Tracks lineage back to Sequence, input cryptographic hashes,
    and stores complete unadulterated raw observations, normalized evidence,
    reconciled findings, and analysis manifests in JSONB.
    """
    __tablename__ = "amr_analyses"

    id = Column(String(36), primary_key=True, default=_new_uuid)
    sequence_id = Column(String(36), ForeignKey("sequences.id"), nullable=True, index=True)
    sequence_hash = Column(String(64), nullable=False, index=True)

    # Manifest & Execution Status
    analysis_id = Column(String(64), nullable=False, unique=True, index=True)
    final_status = Column(String(30), nullable=False, default="RUNNING")

    # JSONB Layers preserving raw-to-interpretation hierarchy
    manifest = Column(JSON().with_variant(JSONB, "postgresql"), nullable=False)
    raw_observations = Column(JSON().with_variant(JSONB, "postgresql"), nullable=False, default=list)
    normalized_evidence = Column(JSON().with_variant(JSONB, "postgresql"), nullable=False, default=list)
    reconciled_findings = Column(JSON().with_variant(JSONB, "postgresql"), nullable=False, default=list)

    # Summary metadata & non-diagnostic interpretation
    primary_determinants = Column(JSON().with_variant(JSONB, "postgresql"), nullable=True)
    concordance_summary = Column(JSON().with_variant(JSONB, "postgresql"), nullable=True)
    interpretation_json = Column(JSON().with_variant(JSONB, "postgresql"), nullable=True)

    # Multi-contig FASTA preservation & contig metadata
    original_fasta = Column(Text, nullable=True)
    contig_metadata = Column(JSON().with_variant(JSONB, "postgresql"), nullable=True)
    is_legacy = Column(Boolean, nullable=False, default=False)

    # Timestamps
    created_at = Column(DateTime(timezone=True), default=_utcnow, nullable=False)
    completed_at = Column(DateTime(timezone=True), nullable=True)

    # Relationships
    sequence = relationship("Sequence", backref="amr_analyses")


class SequenceAdvancedAnalysis(Base):
    """
    Persistence model for Advanced Sequence Analysis runs.
    Stores comprehensive analytical results (sliding-window composition & skew,
    k-mer statistical distributions, information-theoretic entropy, repeat & complexity
    profiling, thermodynamic Tm models, molecular weight calculations, motif scan hits,
    and in-silico restriction digestion maps) in JSONB.
    """
    __tablename__ = "sequence_advanced_analyses"

    id = Column(String(36), primary_key=True, default=_new_uuid)
    sequence_id = Column(String(36), ForeignKey("sequences.id"), nullable=False, index=True)
    sequence_hash = Column(String(64), nullable=False, index=True)

    analysis_method = Column(String(50), nullable=False, default="comprehensive_advanced")
    parameters = Column(JSON().with_variant(JSONB, "postgresql"), nullable=False, default=dict)
    results_json = Column(JSON().with_variant(JSONB, "postgresql"), nullable=False, default=dict)

    # Provenance
    software_version = Column(String(50), nullable=True)
    biopython_version = Column(String(50), nullable=True)
    created_at = Column(DateTime(timezone=True), default=_utcnow, nullable=False)

    # Relationships
    sequence = relationship("Sequence", back_populates="advanced_analyses")


class SequenceAlignment(Base):
    """
    Persistence model for Pairwise Alignment Lab runs (Needleman-Wunsch global & Smith-Waterman local).
    Stores aligned sequences, affine gap scoring parameters, detailed metrics,
    machine-readable column position maps, conserved/variable blocks, and bidirectional mutation events.
    """
    __tablename__ = "sequence_alignments"

    id = Column(String(36), primary_key=True, default=_new_uuid)
    sequence_a_id = Column(String(36), ForeignKey("sequences.id"), nullable=True, index=True)
    sequence_b_id = Column(String(36), ForeignKey("sequences.id"), nullable=True, index=True)
    sequence_a_hash = Column(String(64), nullable=False, index=True)
    sequence_b_hash = Column(String(64), nullable=False, index=True)

    alignment_type = Column(String(20), nullable=False, default="global")  # global / local
    algorithm = Column(String(50), nullable=False)  # needleman_wunsch_affine / smith_waterman_affine
    orientation = Column(String(40), nullable=False, default="forward_vs_forward")

    # Scoring parameters
    scoring_parameters = Column(JSON().with_variant(JSONB, "postgresql"), nullable=False, default=dict)

    # Summary metrics
    score = Column(Float, nullable=False)
    alignment_length = Column(Integer, nullable=False)
    identity_percent = Column(Float, nullable=False)
    similarity_percent = Column(Float, nullable=False)
    gap_percent = Column(Float, nullable=False)
    matches = Column(Integer, nullable=False)
    mismatches = Column(Integer, nullable=False)
    gaps = Column(Integer, nullable=False)
    gap_openings = Column(Integer, nullable=False)
    gap_extensions = Column(Integer, nullable=False)

    # Aligned sequence strings with gaps
    aligned_sequence_a = Column(Text, nullable=False)
    aligned_sequence_b = Column(Text, nullable=False)

    # Detailed structured maps & mutation reporting
    position_map_json = Column(JSON().with_variant(JSONB, "postgresql"), nullable=True)
    conserved_regions_json = Column(JSON().with_variant(JSONB, "postgresql"), nullable=True)
    variable_regions_json = Column(JSON().with_variant(JSONB, "postgresql"), nullable=True)
    differences_a_to_b_json = Column(JSON().with_variant(JSONB, "postgresql"), nullable=True)
    differences_b_to_a_json = Column(JSON().with_variant(JSONB, "postgresql"), nullable=True)

    # Provenance
    software_version = Column(String(50), nullable=True)
    created_at = Column(DateTime(timezone=True), default=_utcnow, nullable=False)


class TranslationAdvancedAnalysis(Base):
    """
    Persistence model for Advanced Translation & Six-Frame Landscape runs.
    Stores comprehensive candidate ORF profiling, deterministic classification,
    physicochemical properties (MW, pI), overlapping/nested ORF spatial graphs,
    Relative Synonymous Codon Usage (RSCU), positional GC composition (GC1/GC2/GC3/GC3s),
    and multi-genetic-code concordance matrices.
    """
    __tablename__ = "translation_advanced_analyses"

    id = Column(String(36), primary_key=True, default=_new_uuid)
    sequence_id = Column(String(36), ForeignKey("sequences.id"), nullable=False, index=True)
    sequence_hash = Column(String(64), nullable=False, index=True)

    genetic_code_id = Column(Integer, nullable=False, default=1)
    genetic_code_name = Column(String(200), nullable=True)
    is_circular = Column(Boolean, nullable=False, default=False)
    min_orf_length_nt = Column(Integer, nullable=False, default=90)
    min_orf_length_aa = Column(Integer, nullable=False, default=30)
    start_codon_mode = Column(String(50), nullable=False, default="canonical_and_alternative")

    parameters = Column(JSON().with_variant(JSONB, "postgresql"), nullable=False, default=dict)
    results_json = Column(JSON().with_variant(JSONB, "postgresql"), nullable=False, default=dict)

    # Summary metrics
    orf_count = Column(Integer, nullable=False, default=0)
    complete_orf_count = Column(Integer, nullable=False, default=0)
    longest_orf_aa = Column(Integer, nullable=False, default=0)

    # Provenance
    software_version = Column(String(50), nullable=True)
    biopython_version = Column(String(50), nullable=True)
    created_at = Column(DateTime(timezone=True), default=_utcnow, nullable=False)

    # Relationships
    sequence = relationship("Sequence", back_populates="advanced_translations")


class ProteinStructure(Base):
    """
    Persistence model for macromolecular 3D structures (Phase 3A).
    Supports all 5 tiers of the Structural Evidence Hierarchy:
      Tier 1: Experimental structures (RCSB PDB)
      Tier 2: Predicted structures (AlphaFold DB)
      Tier 3: Repository homology models (SWISS-MODEL)
      Tier 4: On-demand homology models (The Reading Frame modeling engine)
      Tier 5: Structural absence records
    """
    __tablename__ = "protein_structures"

    id = Column(String(36), primary_key=True, default=_new_uuid)
    protein_id = Column(String(36), ForeignKey("proteins.id"), nullable=True, index=True)

    structure_id = Column(String(100), nullable=False, index=True)
    evidence_tier = Column(String(50), nullable=False)
    resource = Column(String(50), nullable=False)
    is_experimental = Column(Boolean, nullable=False, default=False)

    title = Column(String(500), nullable=True)
    chain_id = Column(String(20), nullable=True, default="A")
    organism = Column(String(255), nullable=True)
    format = Column(String(20), nullable=False, default="pdb")

    # Quality & alignment metrics
    resolution_angstrom = Column(Float, nullable=True)
    experimental_method = Column(String(100), nullable=True)
    mean_plddt = Column(Float, nullable=True)
    qmean_score = Column(Float, nullable=True)
    sequence_identity_percent = Column(Float, nullable=True)
    sequence_coverage_percent = Column(Float, nullable=True)
    target_range = Column(String(50), nullable=True)
    template_range = Column(String(50), nullable=True)
    quality_rating = Column(String(50), nullable=True)

    # Coordinate data and external links
    structure_coordinates_text = Column(Text, nullable=True)
    structure_file_url = Column(String(500), nullable=True)
    cif_file_url = Column(String(500), nullable=True)
    pae_image_url = Column(String(500), nullable=True)
    pae_doc_url = Column(String(500), nullable=True)

    # Scientific disclaimer & full payloads
    disclaimer = Column(Text, nullable=False)
    metrics_json = Column(JSON().with_variant(JSONB, "postgresql"), nullable=True)
    validation_json = Column(JSON().with_variant(JSONB, "postgresql"), nullable=True)

    created_at = Column(DateTime(timezone=True), default=_utcnow, nullable=False)

    # Relationships
    protein = relationship("Protein", back_populates="structures")


class AMRRateLimitEvent(Base):
    """Shared database-backed sliding-window rate-limit log for multi-worker production deployments."""
    __tablename__ = "amr_rate_limit_events"

    id = Column(String(36), primary_key=True, default=_new_uuid)
    client_key = Column(String(128), nullable=False, index=True)
    created_at_epoch = Column(Float, nullable=False, index=True)






