"""
Canonical AMR Determinant Registry, Controlled Class Vocabulary, HSP Chaining,
and Resource-Specific Confidence Tier Classification.

Provides:
  1. Versioned canonical determinant mappings (aliases, roles, categories, SNP gates).
  2. Controlled antimicrobial vs. biocide vs. heavy-metal class normalization.
  3. Biologically collinear HSP chaining with interval-merged reference & query coverage.
  4. Resource-specific Tier A / Tier B / Tier C confidence and completeness classification.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, List, Optional, Set, Tuple


REGISTRY_VERSION = "2026.2.0"


class ConfidenceTier(str, Enum):
    TIER_A = "TIER_A"  # Strong computational evidence meeting database/gene-level acceptance criteria
    TIER_B = "TIER_B"  # Probable, incomplete, terminal, or unconfirmed SNP-dependent evidence
    TIER_C = "TIER_C"  # Partial fragment, weak similarity, or ambiguous conserved/flanking match


class CompletenessClassification(str, Enum):
    COMPLETE_GENE_MATCH = "COMPLETE_GENE_MATCH"
    PARTIAL_GENE_MATCH = "PARTIAL_GENE_MATCH"
    TERMINAL_FRAGMENT = "TERMINAL_FRAGMENT"
    DIVERGENT_FAMILY_MATCH = "DIVERGENT_FAMILY_MATCH"
    AMBIGUOUS_ALIGNMENT = "AMBIGUOUS_ALIGNMENT"
    UNRESOLVED_CANDIDATE = "UNRESOLVED_CANDIDATE"


class IdentificationLevel(str, Enum):
    EXACT_ALLELE = "EXACT_ALLELE"
    GENE_LEVEL = "GENE_LEVEL"
    GENE_FAMILY_SIMILARITY = "GENE_FAMILY_SIMILARITY"
    PARTIAL_SEQUENCE_SIMILARITY = "PARTIAL_SEQUENCE_SIMILARITY"


class BiologicalRole(str, Enum):
    ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE = "ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE"
    INTRINSIC_RESISTANCE_DETERMINANT = "INTRINSIC_RESISTANCE_DETERMINANT"
    TARGET_MODIFICATION_OR_MUTATION = "TARGET_MODIFICATION_OR_MUTATION"
    RESISTANCE_ASSOCIATED_REGULATOR = "RESISTANCE_ASSOCIATED_REGULATOR"
    EFFLUX_TRANSPORTER = "EFFLUX_TRANSPORTER"
    EFFLUX_REGULATOR = "EFFLUX_REGULATOR"
    BIOCIDE_RESISTANCE_DETERMINANT = "BIOCIDE_RESISTANCE_DETERMINANT"
    HEAVY_METAL_RESISTANCE_DETERMINANT = "HEAVY_METAL_RESISTANCE_DETERMINANT"
    SNP_DEPENDENT_DETERMINANT = "SNP_DEPENDENT_DETERMINANT"
    ACCESSORY_OR_CONTEXTUAL_GENE = "ACCESSORY_OR_CONTEXTUAL_GENE"
    VIRULENCE_FACTOR = "VIRULENCE_FACTOR"
    DISRUPTED_PSEUDOGENE = "DISRUPTED_PSEUDOGENE"
    UNCLASSIFIED_CANDIDATE = "UNCLASSIFIED_CANDIDATE"


class SNPConfirmationStatus(str, Enum):
    NOT_REQUIRED = "NOT_REQUIRED"
    SNP_CONFIRMATION_REQUIRED = "SNP_CONFIRMATION_REQUIRED"
    SNP_CONFIRMED = "SNP_CONFIRMED"
    SNP_NOT_DETECTED = "SNP_NOT_DETECTED"
    SNP_SCREEN_NOT_RUN = "SNP_SCREEN_NOT_RUN"
    SNP_SCREEN_UNAVAILABLE = "SNP_SCREEN_UNAVAILABLE"
    ORGANISM_REQUIRED = "ORGANISM_REQUIRED"


class ResistanceCategory(str, Enum):
    ANTIBIOTIC = "ANTIBIOTIC"
    BIOCIDE = "BIOCIDE"
    HEAVY_METAL = "HEAVY_METAL"
    VIRULENCE = "VIRULENCE"
    STRESS_OR_OTHER = "STRESS_OR_OTHER"


class MutationScreenStatus(str, Enum):
    COMPLETED_WITH_HITS = "COMPLETED_WITH_HITS"
    COMPLETED_NO_HITS = "COMPLETED_NO_HITS"
    NOT_RUN = "NOT_RUN"
    NOT_APPLICABLE = "NOT_APPLICABLE"
    ORGANISM_REQUIRED = "ORGANISM_REQUIRED"
    UNSUPPORTED_ORGANISM = "UNSUPPORTED_ORGANISM"
    UNAVAILABLE = "UNAVAILABLE"
    FAILED = "FAILED"
    PARTIAL = "PARTIAL"


class PreflightDiagnosticState(str, Enum):
    INSTALLED_AND_READY = "INSTALLED_AND_READY"
    INSTALLED_DB_UNAVAILABLE = "INSTALLED_DB_UNAVAILABLE"
    DB_INCOMPATIBLE = "DB_INCOMPATIBLE"
    DEPENDENCY_MISSING = "DEPENDENCY_MISSING"
    EXECUTION_FAILED = "EXECUTION_FAILED"
    TIMED_OUT = "TIMED_OUT"
    COMPLETED_SUCCESSFULLY = "COMPLETED_SUCCESSFULLY"


@dataclass
class CanonicalDeterminantEntry:
    canonical_gene: str
    gene_family: str
    approved_aliases: List[str]
    known_alleles: List[str] = field(default_factory=list)
    reference_accessions: List[str] = field(default_factory=list)
    organism_applicability: str = "broad_bacterial"
    resistance_category: ResistanceCategory = ResistanceCategory.ANTIBIOTIC
    canonical_class: str = "Unclassified"
    biological_role: BiologicalRole = BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE
    mechanism: str = "antibiotic_resistance"
    requires_snp_confirmation: bool = False
    is_family_only: bool = False
    min_identity_tier_a: float = 85.0
    min_ref_cov_tier_a: float = 80.0
    registry_version: str = REGISTRY_VERSION
    provenance: str = "NCBI_AMRFinderPlus/CARD_ARO/ResFinder/MEGARes_v3_curated"


# Curated canonical determinant entries
CANONICAL_DETERMINANT_REGISTRY: Dict[str, CanonicalDeterminantEntry] = {
    "sul1": CanonicalDeterminantEntry(
        canonical_gene="sul1",
        gene_family="Sulfonamide-resistant dihydropteroate synthase (Sul)",
        approved_aliases=["sul1", "SULI", "Sul1", "sulI"],
        known_alleles=["sul1"],
        resistance_category=ResistanceCategory.ANTIBIOTIC,
        canonical_class="Sulfonamide",
        biological_role=BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE,
        mechanism="sulfonamide-resistant dihydropteroate synthase (target replacement)",
    ),
    "sul2": CanonicalDeterminantEntry(
        canonical_gene="sul2",
        gene_family="Sulfonamide-resistant dihydropteroate synthase (Sul)",
        approved_aliases=["sul2", "SULII", "Sul2", "sulII"],
        known_alleles=["sul2"],
        resistance_category=ResistanceCategory.ANTIBIOTIC,
        canonical_class="Sulfonamide",
        biological_role=BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE,
        mechanism="sulfonamide-resistant dihydropteroate synthase (target replacement)",
    ),
    "folP": CanonicalDeterminantEntry(
        canonical_gene="folP",
        gene_family="Chromosomal dihydropteroate synthase (FolP)",
        approved_aliases=["folP", "FOLP"],
        known_alleles=[],
        resistance_category=ResistanceCategory.ANTIBIOTIC,
        canonical_class="Sulfonamide",
        biological_role=BiologicalRole.SNP_DEPENDENT_DETERMINANT,
        mechanism="chromosomal dihydropteroate synthase target (requires resistance mutation confirmation)",
        requires_snp_confirmation=True,
    ),
    "aadA1": CanonicalDeterminantEntry(
        canonical_gene="aadA1",
        gene_family="ANT(3'')-Ia family aminoglycoside nucleotidyltransferase",
        approved_aliases=["aadA1", "AadA1", "aadA", "ANT(3'')-Ia", "ANT3-DPRIME", "ant(3'')-Ia"],
        known_alleles=["aadA1", "aadA2"],
        resistance_category=ResistanceCategory.ANTIBIOTIC,
        canonical_class="Aminoglycoside",
        biological_role=BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE,
        mechanism="aminoglycoside O-nucleotidyltransferase (antibiotic inactivation)",
    ),
    "catA1": CanonicalDeterminantEntry(
        canonical_gene="catA1",
        gene_family="Type A chloramphenicol O-acetyltransferase (CatA)",
        approved_aliases=["catA1", "CATA", "CATA1", "catA", "type A-1 chloramphenicol O-acetyltransferase"],
        known_alleles=["catA1", "catA2", "catA3"],
        resistance_category=ResistanceCategory.ANTIBIOTIC,
        canonical_class="Phenicol",
        biological_role=BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE,
        mechanism="chloramphenicol O-acetyltransferase (antibiotic inactivation)",
    ),
    "tet(B)": CanonicalDeterminantEntry(
        canonical_gene="tet(B)",
        gene_family="Major facilitator superfamily (MFS) tetracycline efflux transporter",
        approved_aliases=["tet(B)", "TETB", "tetA(B)", "Tet(B)", "tetB"],
        known_alleles=["tet(B)"],
        resistance_category=ResistanceCategory.ANTIBIOTIC,
        canonical_class="Tetracycline",
        biological_role=BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE,
        mechanism="major facilitator superfamily (MFS) tetracycline efflux pump",
    ),
    "tet(C)": CanonicalDeterminantEntry(
        canonical_gene="tet(C)",
        gene_family="Major facilitator superfamily (MFS) tetracycline efflux transporter",
        approved_aliases=["tet(C)", "TETC", "tetA(C)", "Tet(C)", "tetC"],
        known_alleles=["tet(C)"],
        resistance_category=ResistanceCategory.ANTIBIOTIC,
        canonical_class="Tetracycline",
        biological_role=BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE,
        mechanism="major facilitator superfamily (MFS) tetracycline efflux pump",
    ),
    "tet(A)": CanonicalDeterminantEntry(
        canonical_gene="tet(A)",
        gene_family="Major facilitator superfamily (MFS) tetracycline efflux transporter",
        approved_aliases=["tet(A)", "TETA", "tetA(A)", "Tet(A)", "tetA"],
        known_alleles=["tet(A)"],
        resistance_category=ResistanceCategory.ANTIBIOTIC,
        canonical_class="Tetracycline",
        biological_role=BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE,
        mechanism="major facilitator superfamily (MFS) tetracycline efflux pump",
    ),
    "tetR": CanonicalDeterminantEntry(
        canonical_gene="tetR",
        gene_family="Tetracycline transcriptional regulator (TetR)",
        approved_aliases=["tetR", "TETRM", "tetR(B)", "tetR(C)", "TetR"],
        known_alleles=["tetR", "tetR(B)"],
        resistance_category=ResistanceCategory.ANTIBIOTIC,
        canonical_class="Tetracycline",
        biological_role=BiologicalRole.RESISTANCE_ASSOCIATED_REGULATOR,
        mechanism="tetracycline efflux transcriptional repressor",
    ),
    "blaTEM-1": CanonicalDeterminantEntry(
        canonical_gene="blaTEM-1",
        gene_family="Class A broad-spectrum beta-lactamase (TEM)",
        approved_aliases=["blaTEM-1", "TEM-1", "blaTEM-1A", "blaTEM-1B", "TEM"],
        known_alleles=["blaTEM-1", "blaTEM-1A", "blaTEM-1B"],
        resistance_category=ResistanceCategory.ANTIBIOTIC,
        canonical_class="Beta-lactam",
        biological_role=BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE,
        mechanism="class A beta-lactamase (antibiotic inactivation)",
    ),
    "blaOXA-1": CanonicalDeterminantEntry(
        canonical_gene="blaOXA-1",
        gene_family="Class D oxacillin-hydrolyzing beta-lactamase (OXA)",
        approved_aliases=["blaOXA-1", "OXA-1"],
        known_alleles=["blaOXA-1"],
        resistance_category=ResistanceCategory.ANTIBIOTIC,
        canonical_class="Beta-lactam",
        biological_role=BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE,
        mechanism="class D beta-lactamase (antibiotic inactivation)",
    ),
    "blaOXA_family": CanonicalDeterminantEntry(
        canonical_gene="OXA_family",
        gene_family="Class D oxacillin-hydrolyzing beta-lactamase (OXA)",
        approved_aliases=["OXA", "blaOXA"],
        known_alleles=["blaOXA-1", "blaOXA-48", "blaOXA-2", "blaOXA-10"],
        resistance_category=ResistanceCategory.ANTIBIOTIC,
        canonical_class="Beta-lactam",
        biological_role=BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE,
        mechanism="class D beta-lactamase family",
        is_family_only=True,
    ),
    "qacEdelta1": CanonicalDeterminantEntry(
        canonical_gene="qacEdelta1",
        gene_family="Quaternary ammonium compound SMR efflux transporter (QacE)",
        approved_aliases=["qacEdelta1", "QACEDELTA1", "QACE", "qacE", "QacE delta 1"],
        known_alleles=["qacEdelta1", "qacE"],
        resistance_category=ResistanceCategory.BIOCIDE,
        canonical_class="Quaternary Ammonium (Biocide)",
        biological_role=BiologicalRole.BIOCIDE_RESISTANCE_DETERMINANT,
        mechanism="small multidrug resistance (SMR) biocide efflux pump",
    ),
    "merA": CanonicalDeterminantEntry(
        canonical_gene="merA",
        gene_family="Mercury(II) reductase (MerA)",
        approved_aliases=["merA", "MERA", "MerA"],
        resistance_category=ResistanceCategory.HEAVY_METAL,
        canonical_class="Mercury (Heavy Metal)",
        biological_role=BiologicalRole.HEAVY_METAL_RESISTANCE_DETERMINANT,
        mechanism="mercuric ion reductase (heavy-metal detoxification)",
    ),
    "merC": CanonicalDeterminantEntry(
        canonical_gene="merC",
        gene_family="Organomercurial transporter (MerC)",
        approved_aliases=["merC", "MERC", "MerC"],
        resistance_category=ResistanceCategory.HEAVY_METAL,
        canonical_class="Mercury (Heavy Metal)",
        biological_role=BiologicalRole.HEAVY_METAL_RESISTANCE_DETERMINANT,
        mechanism="mercuric transport protein (heavy-metal resistance)",
    ),
    "merP": CanonicalDeterminantEntry(
        canonical_gene="merP",
        gene_family="Mercury resistance periplasmic binding protein (MerP)",
        approved_aliases=["merP", "MERP", "MerP"],
        resistance_category=ResistanceCategory.HEAVY_METAL,
        canonical_class="Mercury (Heavy Metal)",
        biological_role=BiologicalRole.HEAVY_METAL_RESISTANCE_DETERMINANT,
        mechanism="periplasmic mercuric ion binding protein",
    ),
    "merT": CanonicalDeterminantEntry(
        canonical_gene="merT",
        gene_family="Mercuric transport protein (MerT)",
        approved_aliases=["merT", "MERT", "MerT"],
        resistance_category=ResistanceCategory.HEAVY_METAL,
        canonical_class="Mercury (Heavy Metal)",
        biological_role=BiologicalRole.HEAVY_METAL_RESISTANCE_DETERMINANT,
        mechanism="inner-membrane mercuric ion transport protein",
    ),
    "merR1": CanonicalDeterminantEntry(
        canonical_gene="merR1",
        gene_family="Mercury resistance transcriptional regulator (MerR)",
        approved_aliases=["merR1", "MERR1", "merR", "MerR"],
        resistance_category=ResistanceCategory.HEAVY_METAL,
        canonical_class="Mercury (Heavy Metal)",
        biological_role=BiologicalRole.RESISTANCE_ASSOCIATED_REGULATOR,
        mechanism="mercury resistance operon transcriptional regulator",
    ),
    "merR2": CanonicalDeterminantEntry(
        canonical_gene="merR2",
        gene_family="Mercury resistance transcriptional regulator (MerR2)",
        approved_aliases=["merR2", "MERR2"],
        resistance_category=ResistanceCategory.HEAVY_METAL,
        canonical_class="Mercury (Heavy Metal)",
        biological_role=BiologicalRole.RESISTANCE_ASSOCIATED_REGULATOR,
        mechanism="mercury resistance operon transcriptional regulator (paralogue/variant 2)",
    ),
    "mrx(A)": CanonicalDeterminantEntry(
        canonical_gene="mrx(A)",
        gene_family="Macrolide resistance operon accessory protein (Mrx)",
        approved_aliases=["mrx(A)", "Mrx", "mrx", "MRXA"],
        resistance_category=ResistanceCategory.ANTIBIOTIC,
        canonical_class="Macrolide",
        biological_role=BiologicalRole.ACCESSORY_OR_CONTEXTUAL_GENE,
        mechanism="macrolide resistance operon accessory protein (mph(A)-mrx-mphR cluster)",
    ),
}

# Build fast normalized alias lookup table (case-folded, trimmed)
_ALIAS_LOOKUP: Dict[str, CanonicalDeterminantEntry] = {}
for _entry in CANONICAL_DETERMINANT_REGISTRY.values():
    for _al in _entry.approved_aliases:
        _ALIAS_LOOKUP[_al.strip().lower()] = _entry
        _al_compact = re.sub(r"[^a-z0-9]", "", _al.strip().lower())
        if _al_compact and _al_compact not in _ALIAS_LOOKUP:
            _ALIAS_LOOKUP[_al_compact] = _entry

# Broad beta-lactamase / enzyme family tokens in MEGARes that are family-only unless allele-resolved
BROAD_ENZYME_FAMILIES: Set[str] = {
    "ges", "imp", "vim", "carb", "ctx", "ctxm", "oxa", "shv", "kpc", "ndm",
    "aac3", "aac3prime", "aac6prime", "ant2dprime", "catb", "tetd", "arr", "qach",
}

# Controlled Antimicrobial Class Vocabulary
_CANONICAL_CLASS_MAP: Dict[str, Tuple[str, ResistanceCategory]] = {
    # Beta-lactams
    "beta-lactam": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "betalactams": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "betalactam": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "beta-lactams": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "penicillin beta-lactam": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "penicillin": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "cephalosporin": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "monobactam": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "carbapenem": ("Carbapenem", ResistanceCategory.ANTIBIOTIC),
    "cephem": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "amoxicillin": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "ampicillin": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "piperacillin": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "ticarcillin": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "cephalothin": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "ceftriaxone": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "cefotaxime": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "ceftazidime": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "meropenem": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    "imipenem": ("Beta-lactam", ResistanceCategory.ANTIBIOTIC),
    # Aminoglycosides
    "aminoglycoside": ("Aminoglycoside", ResistanceCategory.ANTIBIOTIC),
    "aminoglycosides": ("Aminoglycoside", ResistanceCategory.ANTIBIOTIC),
    "aminoglycoside antibiotic": ("Aminoglycoside", ResistanceCategory.ANTIBIOTIC),
    "streptomycin": ("Aminoglycoside", ResistanceCategory.ANTIBIOTIC),
    "spectinomycin": ("Aminoglycoside", ResistanceCategory.ANTIBIOTIC),
    "gentamicin": ("Aminoglycoside", ResistanceCategory.ANTIBIOTIC),
    "tobramycin": ("Aminoglycoside", ResistanceCategory.ANTIBIOTIC),
    "amikacin": ("Aminoglycoside", ResistanceCategory.ANTIBIOTIC),
    "kanamycin": ("Aminoglycoside", ResistanceCategory.ANTIBIOTIC),
    # Phenicols
    "phenicol": ("Phenicol", ResistanceCategory.ANTIBIOTIC),
    "phenicols": ("Phenicol", ResistanceCategory.ANTIBIOTIC),
    "phenicol antibiotic": ("Phenicol", ResistanceCategory.ANTIBIOTIC),
    "chloramphenicol": ("Phenicol", ResistanceCategory.ANTIBIOTIC),
    "florfenicol": ("Phenicol", ResistanceCategory.ANTIBIOTIC),
    # Sulfonamides
    "sulfonamide": ("Sulfonamide", ResistanceCategory.ANTIBIOTIC),
    "sulfonamides": ("Sulfonamide", ResistanceCategory.ANTIBIOTIC),
    "sulfonamide antibiotic": ("Sulfonamide", ResistanceCategory.ANTIBIOTIC),
    "sulfamethoxazole": ("Sulfonamide", ResistanceCategory.ANTIBIOTIC),
    "sulfisoxazole": ("Sulfonamide", ResistanceCategory.ANTIBIOTIC),
    # Tetracyclines
    "tetracycline": ("Tetracycline", ResistanceCategory.ANTIBIOTIC),
    "tetracyclines": ("Tetracycline", ResistanceCategory.ANTIBIOTIC),
    "tetracycline antibiotic": ("Tetracycline", ResistanceCategory.ANTIBIOTIC),
    "doxycycline": ("Tetracycline", ResistanceCategory.ANTIBIOTIC),
    "minocycline": ("Tetracycline", ResistanceCategory.ANTIBIOTIC),
    "tigecycline": ("Tetracycline", ResistanceCategory.ANTIBIOTIC),
    # Fluoroquinolones / Quinolones
    "fluoroquinolone": ("Fluoroquinolone", ResistanceCategory.ANTIBIOTIC),
    "fluoroquinolones": ("Fluoroquinolone", ResistanceCategory.ANTIBIOTIC),
    "fluoroquinolone antibiotic": ("Fluoroquinolone", ResistanceCategory.ANTIBIOTIC),
    "quinolone": ("Fluoroquinolone", ResistanceCategory.ANTIBIOTIC),
    "ciprofloxacin": ("Fluoroquinolone", ResistanceCategory.ANTIBIOTIC),
    "nalidixic acid": ("Fluoroquinolone", ResistanceCategory.ANTIBIOTIC),
    # Rifamycins
    "rifampin": ("Rifamycin", ResistanceCategory.ANTIBIOTIC),
    "rifamycin": ("Rifamycin", ResistanceCategory.ANTIBIOTIC),
    "rifampicin": ("Rifamycin", ResistanceCategory.ANTIBIOTIC),
    # Macrolides / MLS
    "macrolide": ("Macrolide-Lincosamide-Streptogramin", ResistanceCategory.ANTIBIOTIC),
    "macrolides": ("Macrolide-Lincosamide-Streptogramin", ResistanceCategory.ANTIBIOTIC),
    "lincosamide": ("Macrolide-Lincosamide-Streptogramin", ResistanceCategory.ANTIBIOTIC),
    "streptogramin": ("Macrolide-Lincosamide-Streptogramin", ResistanceCategory.ANTIBIOTIC),
    "mls": ("Macrolide-Lincosamide-Streptogramin", ResistanceCategory.ANTIBIOTIC),
    "erythromycin": ("Macrolide-Lincosamide-Streptogramin", ResistanceCategory.ANTIBIOTIC),
    "azithromycin": ("Macrolide-Lincosamide-Streptogramin", ResistanceCategory.ANTIBIOTIC),
    # Glycopeptides
    "glycopeptide": ("Glycopeptide", ResistanceCategory.ANTIBIOTIC),
    "glycopeptides": ("Glycopeptide", ResistanceCategory.ANTIBIOTIC),
    "vancomycin": ("Glycopeptide", ResistanceCategory.ANTIBIOTIC),
    # Polymyxins
    "polymyxin": ("Polymyxin", ResistanceCategory.ANTIBIOTIC),
    "colistin": ("Polymyxin", ResistanceCategory.ANTIBIOTIC),
    # Trimethoprim
    "trimethoprim": ("Trimethoprim", ResistanceCategory.ANTIBIOTIC),
    "diaminopyrimidine": ("Trimethoprim", ResistanceCategory.ANTIBIOTIC),
    # Biocides (Non-antibiotic)
    "quaternary ammonium": ("Quaternary Ammonium (Biocide)", ResistanceCategory.BIOCIDE),
    "quaternary ammonium (biocide)": ("Quaternary Ammonium (Biocide)", ResistanceCategory.BIOCIDE),
    "drug_and_biocide_resistance": ("Quaternary Ammonium (Biocide)", ResistanceCategory.BIOCIDE),
    "biocide": ("Quaternary Ammonium (Biocide)", ResistanceCategory.BIOCIDE),
    "biocides": ("Quaternary Ammonium (Biocide)", ResistanceCategory.BIOCIDE),
    "disinfectant": ("Quaternary Ammonium (Biocide)", ResistanceCategory.BIOCIDE),
    # Heavy metals (Non-antibiotic)
    "mercury": ("Mercury (Heavy Metal)", ResistanceCategory.HEAVY_METAL),
    "mercury_resistance": ("Mercury (Heavy Metal)", ResistanceCategory.HEAVY_METAL),
    "mercury (heavy metal)": ("Mercury (Heavy Metal)", ResistanceCategory.HEAVY_METAL),
    "heavy_metal": ("Heavy Metal", ResistanceCategory.HEAVY_METAL),
}


def normalize_class_label(raw_label: str) -> Tuple[str, ResistanceCategory]:
    """Map a raw class/compound label to (canonical_display_label, ResistanceCategory)."""
    cleaned = (raw_label or "").strip()
    if not cleaned or cleaned == "NOT_PROVIDED":
        return ("", ResistanceCategory.ANTIBIOTIC)
    low = cleaned.lower()
    if low in _CANONICAL_CLASS_MAP:
        return _CANONICAL_CLASS_MAP[low]
    if "mercury" in low or "mercuric" in low:
        return ("Mercury (Heavy Metal)", ResistanceCategory.HEAVY_METAL)
    if "quaternary ammonium" in low or "biocide" in low or "qac" in low:
        return ("Quaternary Ammonium (Biocide)", ResistanceCategory.BIOCIDE)
    if "metal" in low or "copper" in low or "silver" in low or "arsenic" in low:
        return ("Heavy Metal", ResistanceCategory.HEAVY_METAL)
    if (
        "beta-lactam" in low
        or "betalactam" in low
        or "penicillin" in low
        or "cephalosporin" in low
        or "amoxicillin" in low
        or "ampicillin" in low
        or "piperacillin" in low
        or "ticarcillin" in low
        or "oxacillin" in low
        or "clavulanic" in low
        or "tazobactam" in low
        or "sulbactam" in low
        or "cefepime" in low
        or "cefotaxime" in low
        or "ceftriaxone" in low
        or "ceftazidime" in low
        or "cephalothin" in low
        or "cefoxitin" in low
        or "aztreonam" in low
    ):
        return ("Beta-lactam", ResistanceCategory.ANTIBIOTIC)
    if "aminoglycoside" in low:
        return ("Aminoglycoside", ResistanceCategory.ANTIBIOTIC)
    if "tetracycline" in low:
        return ("Tetracycline", ResistanceCategory.ANTIBIOTIC)
    if "sulfonamide" in low:
        return ("Sulfonamide", ResistanceCategory.ANTIBIOTIC)
    if "phenicol" in low or "chloramphenicol" in low:
        return ("Phenicol", ResistanceCategory.ANTIBIOTIC)
    if "quinolone" in low:
        return ("Fluoroquinolone", ResistanceCategory.ANTIBIOTIC)
    if "rifamp" in low or "rifamyc" in low:
        return ("Rifamycin", ResistanceCategory.ANTIBIOTIC)
    return (cleaned, ResistanceCategory.ANTIBIOTIC)


def partition_normalized_classes(raw_labels: List[str]) -> Dict[str, List[str]]:
    """
    Deduplicates and partitions raw class strings into canonical:
      - antibiotic_classes (strictly antibiotic classes)
      - biocide_classes
      - heavy_metal_classes
      - all_canonical_classes
    """
    abx: Set[str] = set()
    biocide: Set[str] = set()
    metal: Set[str] = set()
    for lbl in raw_labels or []:
        for part in re.split(r"[;,/]", str(lbl)):
            p = part.strip()
            if not p or p == "NOT_PROVIDED":
                continue
            canon, cat = normalize_class_label(p)
            if not canon:
                continue
            if cat == ResistanceCategory.BIOCIDE:
                biocide.add(canon)
            elif cat == ResistanceCategory.HEAVY_METAL:
                metal.add(canon)
            else:
                abx.add(canon)
    return {
        "antibiotic_classes": sorted(abx),
        "biocide_classes": sorted(biocide),
        "heavy_metal_classes": sorted(metal),
        "all_canonical_classes": sorted(abx | biocide | metal),
    }


def lookup_canonical_entry(
    gene: str,
    family: Optional[str] = None,
    sseqid: Optional[str] = None,
) -> Optional[CanonicalDeterminantEntry]:
    """Look up a canonical determinant registry entry without indiscriminate merging."""
    for idx, candidate in enumerate((gene, family)):
        if not candidate or candidate == "NOT_PROVIDED":
            continue
        # Do not collapse a specific numbered allele (e.g. blaTEM-116) into a canonical family entry (e.g. TEM -> blaTEM-1)
        if idx == 1 and gene and gene != "NOT_PROVIDED" and re.search(r"-\d+", gene):
            continue
        low = candidate.strip().lower()
        if low in _ALIAS_LOOKUP:
            return _ALIAS_LOOKUP[low]
        compact = re.sub(r"[^a-z0-9]", "", low)
        if compact in _ALIAS_LOOKUP:
            return _ALIAS_LOOKUP[compact]
    return None


def infer_role_and_category(
    gene: str,
    family: Optional[str],
    mechanism: Optional[str],
    raw_classes: List[str],
    requires_snp: bool = False,
    is_point_mutation: bool = False,
    source_type: Optional[str] = None,
    source_subtype: Optional[str] = None,
    source_scope: Optional[str] = None,
    detection_method: Optional[str] = None,
    model_type: Optional[str] = None,
) -> Tuple[BiologicalRole, ResistanceCategory, str]:
    """
    Determines (BiologicalRole, ResistanceCategory, canonical_gene_symbol) for a detection.
    Guarantees:
      - FOLP is never merged with SULI/sul1 and gets SNP_DEPENDENT_DETERMINANT.
      - MERR1 and MERR2 remain distinct.
      - Generic OXA remains family-level unless resolved by allele evidence.
      - Mercury, biocide, virulence, stress, intrinsic housekeeping, and disrupted pseudogenes
        are categorized separately from acquired antibiotic resistance genes.
    """
    entry = lookup_canonical_entry(gene, family)
    canon_default = (gene if entry.is_family_only else entry.canonical_gene) if entry else gene

    st_low = (source_type or "").strip().lower()
    sub_low = (source_subtype or "").strip().lower()
    scope_low = (source_scope or "").strip().lower()
    method_up = (detection_method or "").strip().upper()
    model_low = (model_type or "").strip().lower()
    mech_low = (mechanism or "").lower()
    gene_low = (gene or "").lower()

    # 0. Explicit source-ontology classifications (AMRFinderPlus Type/Subtype/Scope/Method, MEGARes Type/Mechanism, CARD model_type)
    if st_low == "virulence" or sub_low == "virulence":
        return (BiologicalRole.VIRULENCE_FACTOR, ResistanceCategory.VIRULENCE, gene)

    if "INTERNAL_STOP" in method_up:
        return (BiologicalRole.DISRUPTED_PSEUDOGENE, ResistanceCategory.ANTIBIOTIC, canon_default)

    if st_low in ("metals", "metal") or sub_low == "metal":
        if "regulator" in mech_low or gene_low.startswith("merr"):
            return (BiologicalRole.RESISTANCE_ASSOCIATED_REGULATOR, ResistanceCategory.HEAVY_METAL, canon_default)
        return (BiologicalRole.HEAVY_METAL_RESISTANCE_DETERMINANT, ResistanceCategory.HEAVY_METAL, canon_default)

    if st_low in ("biocides", "biocide", "multi-compound") or sub_low == "biocide":
        return (BiologicalRole.BIOCIDE_RESISTANCE_DETERMINANT, ResistanceCategory.BIOCIDE, canon_default)

    if st_low == "stress":
        return (BiologicalRole.ACCESSORY_OR_CONTEXTUAL_GENE, ResistanceCategory.STRESS_OR_OTHER, gene)

    if requires_snp or (entry and entry.requires_snp_confirmation):
        canon_gene = entry.canonical_gene if entry else gene
        return (BiologicalRole.SNP_DEPENDENT_DETERMINANT, ResistanceCategory.ANTIBIOTIC, canon_gene)

    if is_point_mutation:
        return (BiologicalRole.TARGET_MODIFICATION_OR_MUTATION, ResistanceCategory.ANTIBIOTIC, gene)

    if "overexpression" in model_low:
        return (BiologicalRole.RESISTANCE_ASSOCIATED_REGULATOR, ResistanceCategory.ANTIBIOTIC, gene)

    # AMRFinderPlus --plus intrinsic species-core chromosomal genes (e.g. blaEC, acrF, mdtM)
    if scope_low == "plus" and st_low == "amr":
        return (BiologicalRole.INTRINSIC_RESISTANCE_DETERMINANT, ResistanceCategory.ANTIBIOTIC, gene)

    if entry:
        return (entry.biological_role, entry.resistance_category, canon_default)

    part = partition_normalized_classes(raw_classes)

    if part["heavy_metal_classes"] or gene_low.startswith("mer"):
        if "regulator" in mech_low or gene_low.startswith("merr"):
            return (BiologicalRole.RESISTANCE_ASSOCIATED_REGULATOR, ResistanceCategory.HEAVY_METAL, gene)
        return (BiologicalRole.HEAVY_METAL_RESISTANCE_DETERMINANT, ResistanceCategory.HEAVY_METAL, gene)

    if part["biocide_classes"] or gene_low.startswith("qac"):
        return (BiologicalRole.BIOCIDE_RESISTANCE_DETERMINANT, ResistanceCategory.BIOCIDE, gene)

    # MEGARes Drugs ontology mechanisms that represent intrinsic chromosomal housekeeping targets/efflux
    # (never mobile acquired determinants like mecA/mecC or mcr-*)
    if st_low == "drugs":
        if "penicillin_binding_protein" in mech_low and not re.match(r"^mec[a-z]", gene_low):
            return (BiologicalRole.INTRINSIC_RESISTANCE_DETERMINANT, ResistanceCategory.ANTIBIOTIC, gene)
        if any(
            tok in mech_low
            for tok in (
                "lipid_a_modification",
                "undecaprenyl_pyrophosphate_phosphatase",
                "multi-drug_abc_efflux",
                "multi-drug_rnd_efflux",
                "aminoglycoside_efflux",
            )
        ):
            return (BiologicalRole.INTRINSIC_RESISTANCE_DETERMINANT, ResistanceCategory.ANTIBIOTIC, gene)

    if "regulator" in mech_low or "repressor" in mech_low:
        return (BiologicalRole.RESISTANCE_ASSOCIATED_REGULATOR, ResistanceCategory.ANTIBIOTIC, gene)

    if "efflux" in mech_low:
        return (BiologicalRole.EFFLUX_TRANSPORTER, ResistanceCategory.ANTIBIOTIC, gene)

    return (BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE, ResistanceCategory.ANTIBIOTIC, gene)


def merge_intervals(intervals: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Merge overlapping 1-based inclusive coordinate intervals [(start, end), ...]."""
    valid = [(min(a, b), max(a, b)) for a, b in intervals if a is not None and b is not None]
    if not valid:
        return []
    valid.sort(key=lambda x: (x[0], x[1]))
    merged = [valid[0]]
    for cur_s, cur_e in valid[1:]:
        prev_s, prev_e = merged[-1]
        if cur_s <= prev_e + 1:
            merged[-1] = (prev_s, max(prev_e, cur_e))
        else:
            merged.append((cur_s, cur_e))
    return merged


def intervals_covered_bp(intervals: List[Tuple[int, int]]) -> int:
    """Return total non-duplicated base pairs covered by 1-based inclusive intervals."""
    return sum((e - s + 1) for s, e in merge_intervals(intervals))


def chain_reference_hsps(
    hsp_observations: List[Any],
    max_gap_bp: int = 150,
    max_overlap_bp: int = 50,
) -> List[List[Any]]:
    """
    Chains BLAST HSPs belonging to the SAME (qseqid, sseqid, strand) only when they are
    biologically collinear and within `max_gap_bp` in both query and reference coordinates.
    Disconnected flanking repeats (e.g. 5' and 3' integron flanks 1,800 bp apart) are NOT chained.
    """
    if len(hsp_observations) <= 1:
        return [hsp_observations] if hsp_observations else []

    def _coords(obs: Any) -> Tuple[int, int, int, int, str]:
        d = obs.raw_data
        qs = int(d.get("qstart") or 0)
        qe = int(d.get("qend") or 0)
        ss = int(d.get("sstart") or 0)
        se = int(d.get("send") or 0)
        strand = "-" if (se < ss or qe < qs) else "+"
        return (min(qs, qe), max(qs, qe), min(ss, se), max(ss, se), strand)

    sorted_obs = sorted(hsp_observations, key=lambda o: _coords(o)[0])
    chains: List[List[Any]] = []

    for obs in sorted_obs:
        q_min, q_max, s_min, s_max, strand = _coords(obs)
        placed = False
        for chain in chains:
            last_q_min, last_q_max, last_s_min, last_s_max, last_strand = _coords(chain[-1])
            if strand != last_strand:
                continue
            q_gap = q_min - last_q_max
            s_gap = (s_min - last_s_max) if strand == "+" else (last_s_min - s_max)
            if (-max_overlap_bp <= q_gap <= max_gap_bp) and (-max_overlap_bp <= s_gap <= max_gap_bp):
                chain.append(obs)
                placed = True
                break
        if not placed:
            chains.append([obs])

    return chains


def classify_evidence_confidence(
    source_resource: str,
    gene: str,
    identity: Optional[float],
    reference_coverage: Optional[float],
    query_coverage: Optional[float] = None,
    query_start: Optional[int] = None,
    query_end: Optional[int] = None,
    query_length: Optional[int] = None,
    requires_snp_confirmation: bool = False,
    snp_confirmed: bool = False,
    mutation_screen_status: MutationScreenStatus = MutationScreenStatus.NOT_RUN,
    method_or_cutoff: Optional[str] = None,
    tier_a_ref_cov_min: float = 80.0,
    tier_b_ref_cov_min: float = 50.0,
    min_identity_tier_a: float = 80.0,
) -> Dict[str, Any]:
    """
    Assigns machine-readable ConfidenceTier, CompletenessClassification, IdentificationLevel,
    SNPConfirmationStatus, and human-readable confidence_reason.
    """
    ident = identity if identity is not None else 0.0
    rcov = reference_coverage
    method_up = (method_or_cutoff or "").upper()
    gene_clean = re.sub(r"[^a-z0-9]", "", (gene or "").lower())
    is_broad_family = gene_clean in BROAD_ENZYME_FAMILIES and (gene or "").isupper()

    # 1. SNP-dependent gate (e.g. MEGARes FOLP|RequiresSNPConfirmation)
    snp_status = SNPConfirmationStatus.NOT_REQUIRED
    if requires_snp_confirmation:
        if snp_confirmed:
            snp_status = SNPConfirmationStatus.SNP_CONFIRMED
        elif mutation_screen_status == MutationScreenStatus.ORGANISM_REQUIRED:
            snp_status = SNPConfirmationStatus.ORGANISM_REQUIRED
        elif mutation_screen_status == MutationScreenStatus.COMPLETED_NO_HITS:
            snp_status = SNPConfirmationStatus.SNP_NOT_DETECTED
        elif mutation_screen_status == MutationScreenStatus.UNAVAILABLE:
            snp_status = SNPConfirmationStatus.SNP_SCREEN_UNAVAILABLE
        else:
            snp_status = SNPConfirmationStatus.SNP_CONFIRMATION_REQUIRED

        if not snp_confirmed:
            if rcov is not None and rcov < tier_b_ref_cov_min:
                return {
                    "confidence_tier": ConfidenceTier.TIER_C.value,
                    "completeness_state": CompletenessClassification.PARTIAL_GENE_MATCH.value,
                    "identification_level": IdentificationLevel.PARTIAL_SEQUENCE_SIMILARITY.value,
                    "snp_confirmation_status": snp_status.value,
                    "is_primary_resistance_determinant": False,
                    "confidence_reason": (
                        f"Short partial alignment ({rcov}% reference coverage < {tier_b_ref_cov_min}%) on "
                        f"SNP-dependent reference '{gene}' ({snp_status.value})."
                    ),
                }
            return {
                "confidence_tier": ConfidenceTier.TIER_B.value,
                "completeness_state": CompletenessClassification.UNRESOLVED_CANDIDATE.value,
                "identification_level": IdentificationLevel.GENE_LEVEL.value,
                "snp_confirmation_status": snp_status.value,
                "is_primary_resistance_determinant": False,
                "confidence_reason": (
                    f"Reference '{gene}' carries RequiresSNPConfirmation metadata; "
                    f"gene presence alone does not establish resistance ({snp_status.value})."
                ),
            }

    # Check contig-edge terminal fragment heuristic (within 30 bp of contig boundary)
    is_terminal_edge = False
    if query_length and query_start is not None and query_end is not None:
        if min(query_start, query_end) <= 30 or max(query_start, query_end) >= (query_length - 30):
            is_terminal_edge = True

    # 2. Resource-specific evaluation
    if source_resource == "amrfinderplus":
        if "INTERNAL_STOP" in method_up:
            return {
                "confidence_tier": ConfidenceTier.TIER_B.value,
                "completeness_state": CompletenessClassification.PARTIAL_GENE_MATCH.value,
                "identification_level": IdentificationLevel.GENE_LEVEL.value,
                "snp_confirmation_status": snp_status.value,
                "is_primary_resistance_determinant": False,
                "confidence_reason": f"AMRFinderPlus detected an internal premature stop codon ({method_up}); likely non-functional pseudogene.",
            }
        if "PARTIAL" in method_up or (rcov is not None and rcov < 90.0):
            if rcov is not None and rcov < 50.0:
                return {
                    "confidence_tier": ConfidenceTier.TIER_C.value,
                    "completeness_state": CompletenessClassification.PARTIAL_GENE_MATCH.value,
                    "identification_level": IdentificationLevel.PARTIAL_SEQUENCE_SIMILARITY.value,
                    "snp_confirmation_status": snp_status.value,
                    "is_primary_resistance_determinant": False,
                    "confidence_reason": f"AMRFinderPlus partial alignment below 50% reference coverage ({rcov}%).",
                }
            comp = CompletenessClassification.TERMINAL_FRAGMENT if ("CONTIG_END" in method_up or is_terminal_edge) else CompletenessClassification.PARTIAL_GENE_MATCH
            return {
                "confidence_tier": ConfidenceTier.TIER_B.value,
                "completeness_state": comp.value,
                "identification_level": IdentificationLevel.GENE_LEVEL.value,
                "snp_confirmation_status": snp_status.value,
                "is_primary_resistance_determinant": True,
                "confidence_reason": f"AMRFinderPlus partial/incomplete match ({method_up or 'PARTIAL'}, ref coverage {rcov}%).",
            }
        id_lvl = IdentificationLevel.EXACT_ALLELE if ("ALLELE" in method_up or "EXACT" in method_up or "-" in gene or "(" in gene) else IdentificationLevel.GENE_LEVEL
        return {
            "confidence_tier": ConfidenceTier.TIER_A.value,
            "completeness_state": CompletenessClassification.COMPLETE_GENE_MATCH.value,
            "identification_level": id_lvl.value,
            "snp_confirmation_status": snp_status.value,
            "is_primary_resistance_determinant": True,
            "confidence_reason": f"AMRFinderPlus curated detection ({method_up or 'BLASTX/HMM'}, identity {ident}%, ref coverage {rcov or 100.0}%).",
        }

    if source_resource == "card_rgi":
        if "LOOSE" in method_up or (rcov is not None and rcov < 50.0) or (identity is not None and ident < min_identity_tier_a):
            return {
                "confidence_tier": ConfidenceTier.TIER_C.value,
                "completeness_state": CompletenessClassification.AMBIGUOUS_ALIGNMENT.value,
                "identification_level": IdentificationLevel.PARTIAL_SEQUENCE_SIMILARITY.value,
                "snp_confirmation_status": snp_status.value,
                "is_primary_resistance_determinant": False,
                "confidence_reason": f"CARD/RGI Loose, low-identity (<{min_identity_tier_a}%), or low-coverage alignment (cutoff={method_or_cutoff}, identity={ident}%, ref coverage={rcov}%).",
            }
        if rcov is not None and rcov < 80.0:
            return {
                "confidence_tier": ConfidenceTier.TIER_B.value,
                "completeness_state": CompletenessClassification.PARTIAL_GENE_MATCH.value,
                "identification_level": IdentificationLevel.GENE_LEVEL.value,
                "snp_confirmation_status": snp_status.value,
                "is_primary_resistance_determinant": True,
                "confidence_reason": f"CARD/RGI partial homolog match (cutoff={method_or_cutoff}, ref coverage={rcov}%).",
            }
        return {
            "confidence_tier": ConfidenceTier.TIER_A.value,
            "completeness_state": CompletenessClassification.COMPLETE_GENE_MATCH.value,
            "identification_level": IdentificationLevel.EXACT_ALLELE.value if "PERFECT" in method_up else IdentificationLevel.GENE_LEVEL.value,
            "snp_confirmation_status": snp_status.value,
            "is_primary_resistance_determinant": True,
            "confidence_reason": f"CARD/RGI curated {method_or_cutoff or 'Strict/Perfect'} match (identity {ident}%, ref coverage {rcov or 100.0}%).",
        }

    if source_resource == "resfinder":
        if rcov is not None and rcov < 60.0:
            return {
                "confidence_tier": ConfidenceTier.TIER_C.value,
                "completeness_state": CompletenessClassification.PARTIAL_GENE_MATCH.value,
                "identification_level": IdentificationLevel.PARTIAL_SEQUENCE_SIMILARITY.value,
                "snp_confirmation_status": snp_status.value,
                "is_primary_resistance_determinant": False,
                "confidence_reason": f"ResFinder alignment below 60% reference coverage threshold ({rcov}%).",
            }
        if (rcov is not None and rcov < 90.0) or ident < 90.0:
            return {
                "confidence_tier": ConfidenceTier.TIER_B.value,
                "completeness_state": CompletenessClassification.PARTIAL_GENE_MATCH.value,
                "identification_level": IdentificationLevel.GENE_LEVEL.value,
                "snp_confirmation_status": snp_status.value,
                "is_primary_resistance_determinant": True,
                "confidence_reason": f"ResFinder probable/incomplete match (identity {ident}%, ref coverage {rcov}%).",
            }
        return {
            "confidence_tier": ConfidenceTier.TIER_A.value,
            "completeness_state": CompletenessClassification.COMPLETE_GENE_MATCH.value,
            "identification_level": IdentificationLevel.EXACT_ALLELE.value,
            "snp_confirmation_status": snp_status.value,
            "is_primary_resistance_determinant": True,
            "confidence_reason": f"ResFinder complete match meeting >=90% identity and >=90% coverage (id={ident}%, cov={rcov}%).",
        }

    # 3. MEGARes / BLASTN & generic sequence alignment evaluation
    if rcov is None:
        return {
            "confidence_tier": ConfidenceTier.TIER_B.value,
            "completeness_state": CompletenessClassification.UNRESOLVED_CANDIDATE.value,
            "identification_level": IdentificationLevel.GENE_FAMILY_SIMILARITY.value,
            "snp_confirmation_status": snp_status.value,
            "is_primary_resistance_determinant": True,
            "confidence_reason": "Reference sequence length unavailable to verify full-length coverage.",
        }

    if rcov < tier_b_ref_cov_min or ident < min_identity_tier_a:
        align_bp = (abs(query_end - query_start) + 1) if (query_start is not None and query_end is not None) else 0
        if is_terminal_edge and rcov >= 35.0 and align_bp >= 300 and ident >= 90.0 and not is_broad_family:
            return {
                "confidence_tier": ConfidenceTier.TIER_B.value,
                "completeness_state": CompletenessClassification.TERMINAL_FRAGMENT.value,
                "identification_level": IdentificationLevel.GENE_LEVEL.value,
                "snp_confirmation_status": snp_status.value,
                "is_primary_resistance_determinant": True,
                "confidence_reason": (
                    f"Contig-boundary terminal gene truncation ({rcov}% reference coverage, "
                    f"{align_bp} bp, {ident}% identity at contig boundary)."
                ),
            }
        return {
            "confidence_tier": ConfidenceTier.TIER_C.value,
            "completeness_state": CompletenessClassification.AMBIGUOUS_ALIGNMENT.value if rcov < 35.0 else CompletenessClassification.PARTIAL_GENE_MATCH.value,
            "identification_level": IdentificationLevel.PARTIAL_SEQUENCE_SIMILARITY.value,
            "snp_confirmation_status": snp_status.value,
            "is_primary_resistance_determinant": False,
            "confidence_reason": (
                f"Low-identity or partial alignment (identity {ident}% vs >={min_identity_tier_a}%, "
                f"ref coverage {rcov}% vs >={tier_b_ref_cov_min}%) on reference '{gene}'."
            ),
        }

    if rcov < tier_a_ref_cov_min or ident < min_identity_tier_a:
        comp = CompletenessClassification.TERMINAL_FRAGMENT if is_terminal_edge else (
            CompletenessClassification.DIVERGENT_FAMILY_MATCH if ident < min_identity_tier_a else CompletenessClassification.PARTIAL_GENE_MATCH
        )
        return {
            "confidence_tier": ConfidenceTier.TIER_B.value,
            "completeness_state": comp.value,
            "identification_level": IdentificationLevel.GENE_FAMILY_SIMILARITY.value if is_broad_family else IdentificationLevel.GENE_LEVEL.value,
            "snp_confirmation_status": snp_status.value,
            "is_primary_resistance_determinant": not is_broad_family,
            "confidence_reason": (
                f"Incomplete or divergent alignment (identity {ident}%, reference coverage {rcov}%, "
                f"below Tier A thresholds of >={min_identity_tier_a}% identity and >={tier_a_ref_cov_min}% coverage)."
            ),
        }

    comp_a = CompletenessClassification.COMPLETE_GENE_MATCH if rcov >= 90.0 else CompletenessClassification.PARTIAL_GENE_MATCH
    id_lvl_a = IdentificationLevel.GENE_FAMILY_SIMILARITY if is_broad_family else IdentificationLevel.GENE_LEVEL
    return {
        "confidence_tier": ConfidenceTier.TIER_A.value,
        "completeness_state": comp_a.value,
        "identification_level": id_lvl_a.value,
        "snp_confirmation_status": snp_status.value,
        "is_primary_resistance_determinant": True,
        "confidence_reason": (
            f"High-quality alignment meeting Tier A criteria (identity {ident}%, reference coverage {rcov}%)."
        ),
    }


# ==========================================
# Official Organism / Species Allowlists (AMRFinderPlus & PointFinder)
# ==========================================

AMRFINDER_SUPPORTED_ORGANISMS: Dict[str, str] = {
    "acinetobacter_baumannii": "Acinetobacter_baumannii",
    "acinetobacter baumannii": "Acinetobacter_baumannii",
    "bordetella_pertussis": "Bordetella_pertussis",
    "bordetella pertussis": "Bordetella_pertussis",
    "burkholderia_cepacia": "Burkholderia_cepacia",
    "burkholderia cepacia": "Burkholderia_cepacia",
    "burkholderia_mallei": "Burkholderia_mallei",
    "burkholderia mallei": "Burkholderia_mallei",
    "burkholderia_pseudomallei": "Burkholderia_pseudomallei",
    "burkholderia pseudomallei": "Burkholderia_pseudomallei",
    "campylobacter": "Campylobacter",
    "campylobacter jejuni": "Campylobacter",
    "campylobacter coli": "Campylobacter",
    "citrobacter_freundii": "Citrobacter_freundii",
    "citrobacter freundii": "Citrobacter_freundii",
    "clostridioides_difficile": "Clostridioides_difficile",
    "clostridioides difficile": "Clostridioides_difficile",
    "corynebacterium_diphtheriae": "Corynebacterium_diphtheriae",
    "corynebacterium diphtheriae": "Corynebacterium_diphtheriae",
    "enterobacter_asburiae": "Enterobacter_asburiae",
    "enterobacter asburiae": "Enterobacter_asburiae",
    "enterobacter_cloacae": "Enterobacter_cloacae",
    "enterobacter cloacae": "Enterobacter_cloacae",
    "enterococcus_faecalis": "Enterococcus_faecalis",
    "enterococcus faecalis": "Enterococcus_faecalis",
    "enterococcus_faecium": "Enterococcus_faecium",
    "enterococcus faecium": "Enterococcus_faecium",
    "escherichia": "Escherichia",
    "escherichia coli": "Escherichia",
    "escherichia_coli": "Escherichia",
    "e. coli": "Escherichia",
    "haemophilus_influenzae": "Haemophilus_influenzae",
    "haemophilus influenzae": "Haemophilus_influenzae",
    "helicobacter_pylori": "Helicobacter_pylori",
    "helicobacter pylori": "Helicobacter_pylori",
    "klebsiella_oxytoca": "Klebsiella_oxytoca",
    "klebsiella oxytoca": "Klebsiella_oxytoca",
    "klebsiella_pneumoniae": "Klebsiella_pneumoniae",
    "klebsiella pneumoniae": "Klebsiella_pneumoniae",
    "klebsiella": "Klebsiella_pneumoniae",
    "neisseria_gonorrhoeae": "Neisseria_gonorrhoeae",
    "neisseria gonorrhoeae": "Neisseria_gonorrhoeae",
    "neisseria_meningitidis": "Neisseria_meningitidis",
    "neisseria meningitidis": "Neisseria_meningitidis",
    "pseudomonas_aeruginosa": "Pseudomonas_aeruginosa",
    "pseudomonas aeruginosa": "Pseudomonas_aeruginosa",
    "salmonella": "Salmonella",
    "salmonella enterica": "Salmonella",
    "salmonella_enterica": "Salmonella",
    "serratia_marcescens": "Serratia_marcescens",
    "serratia marcescens": "Serratia_marcescens",
    "staphylococcus_aureus": "Staphylococcus_aureus",
    "staphylococcus aureus": "Staphylococcus_aureus",
    "staphylococcus_pseudintermedius": "Staphylococcus_pseudintermedius",
    "staphylococcus pseudintermedius": "Staphylococcus_pseudintermedius",
    "streptococcus_agalactiae": "Streptococcus_agalactiae",
    "streptococcus agalactiae": "Streptococcus_agalactiae",
    "streptococcus_pneumoniae": "Streptococcus_pneumoniae",
    "streptococcus pneumoniae": "Streptococcus_pneumoniae",
    "streptococcus_pyogenes": "Streptococcus_pyogenes",
    "streptococcus pyogenes": "Streptococcus_pyogenes",
    "vibrio_cholerae": "Vibrio_cholerae",
    "vibrio cholerae": "Vibrio_cholerae",
    "vibrio_parahaemolyticus": "Vibrio_parahaemolyticus",
    "vibrio parahaemolyticus": "Vibrio_parahaemolyticus",
    "vibrio_vulnificus": "Vibrio_vulnificus",
    "vibrio vulnificus": "Vibrio_vulnificus",
}

POINTFINDER_SUPPORTED_SPECIES: Dict[str, str] = {
    "campylobacter": "Campylobacter",
    "campylobacter jejuni": "Campylobacter jejuni",
    "campylobacter coli": "Campylobacter coli",
    "enterococcus_faecalis": "Enterococcus faecalis",
    "enterococcus faecalis": "Enterococcus faecalis",
    "enterococcus_faecium": "Enterococcus faecium",
    "enterococcus faecium": "Enterococcus faecium",
    "escherichia": "Escherichia coli",
    "escherichia coli": "Escherichia coli",
    "escherichia_coli": "Escherichia coli",
    "e. coli": "Escherichia coli",
    "helicobacter_pylori": "Helicobacter pylori",
    "helicobacter pylori": "Helicobacter pylori",
    "klebsiella": "Klebsiella",
    "klebsiella pneumoniae": "Klebsiella",
    "klebsiella_pneumoniae": "Klebsiella",
    "klebsiella oxytoca": "Klebsiella",
    "klebsiella_oxytoca": "Klebsiella",
    "mycobacterium_tuberculosis": "Mycobacterium tuberculosis",
    "mycobacterium tuberculosis": "Mycobacterium tuberculosis",
    "neisseria_gonorrhoeae": "Neisseria gonorrhoeae",
    "neisseria gonorrhoeae": "Neisseria gonorrhoeae",
    "plasmodium_falciparum": "Plasmodium falciparum",
    "plasmodium falciparum": "Plasmodium falciparum",
    "salmonella": "Salmonella",
    "salmonella enterica": "Salmonella",
    "salmonella_enterica": "Salmonella",
    "staphylococcus_aureus": "Staphylococcus aureus",
    "staphylococcus aureus": "Staphylococcus aureus",
}


def normalize_organism_for_tools(raw_organism: Optional[str]) -> Dict[str, Any]:
    """
    Normalize a user-supplied organism/species string against the installed
    AMRFinderPlus and PointFinder organism catalogues.
    Returns explicit support flags so unsupported organisms are never silently
    reported as 'COMPLETED_NO_HITS' or passed unvalidated to CLI binaries.
    """
    cleaned = (raw_organism or "").strip()
    if not cleaned:
        return {
            "raw_organism": None,
            "amrfinder_organism": None,
            "pointfinder_species": None,
            "amrfinder_supported": False,
            "pointfinder_supported": False,
            "any_supported": False,
        }
    key = re.sub(r"\s+", " ", cleaned.lower().replace("-", " "))
    key_us = key.replace(" ", "_")
    amrf = AMRFINDER_SUPPORTED_ORGANISMS.get(key) or AMRFINDER_SUPPORTED_ORGANISMS.get(key_us)
    pf = POINTFINDER_SUPPORTED_SPECIES.get(key) or POINTFINDER_SUPPORTED_SPECIES.get(key_us)
    return {
        "raw_organism": cleaned,
        "amrfinder_organism": amrf,
        "pointfinder_species": pf,
        "amrfinder_supported": bool(amrf),
        "pointfinder_supported": bool(pf),
        "any_supported": bool(amrf or pf),
    }
