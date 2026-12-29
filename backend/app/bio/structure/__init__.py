"""
Structural Bioinformatics Module (Phase 3A).

Provides external structural resource querying (RCSB PDB, AlphaFold DB, SWISS-MODEL Repository),
PDB & mmCIF validation, and on-demand homology modeling according to the 5-Tier Structural Evidence Hierarchy.
"""

from app.bio.structure.models import (
    StructuralEvidenceTier,
    StructureSearchStatus,
    StructureResource,
    ModellingLifecycleStatus,
    StructureQualityMetrics,
    StructureHit,
    StructureSearchResult,
    HomologyTemplateCandidate,
    HomologyModelJobRequest,
    HomologyModelJobResponse,
    StructureValidationResult,
    DISCLAIMER_EXPERIMENTAL,
    DISCLAIMER_ALPHAFOLD,
    DISCLAIMER_HOMOLOGY_REPOSITORY,
    DISCLAIMER_HOMOLOGY_ON_DEMAND,
)
from app.bio.structure.adapters import (
    RCSBAdapter,
    AlphaFoldAdapter,
    SwissModelAdapter,
)
from app.bio.structure.validation import (
    validate_pdb_structure,
    validate_cif_structure,
    validate_structure_content,
)
from app.bio.structure.homology import (
    evaluate_homology_template,
    BaseModellingEngine,
    LocalHomologyEngine,
    ModellerEngine,
    HomologyJobManager,
    global_homology_manager,
)
from app.bio.structure.search import (
    search_structures_across_tiers,
)

__all__ = [
    "StructuralEvidenceTier",
    "StructureSearchStatus",
    "StructureResource",
    "ModellingLifecycleStatus",
    "StructureQualityMetrics",
    "StructureHit",
    "StructureSearchResult",
    "HomologyTemplateCandidate",
    "HomologyModelJobRequest",
    "HomologyModelJobResponse",
    "StructureValidationResult",
    "DISCLAIMER_EXPERIMENTAL",
    "DISCLAIMER_ALPHAFOLD",
    "DISCLAIMER_HOMOLOGY_REPOSITORY",
    "DISCLAIMER_HOMOLOGY_ON_DEMAND",
    "RCSBAdapter",
    "AlphaFoldAdapter",
    "SwissModelAdapter",
    "validate_pdb_structure",
    "validate_cif_structure",
    "validate_structure_content",
    "evaluate_homology_template",
    "BaseModellingEngine",
    "LocalHomologyEngine",
    "ModellerEngine",
    "HomologyJobManager",
    "global_homology_manager",
    "search_structures_across_tiers",
]
