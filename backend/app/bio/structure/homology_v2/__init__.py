"""
Homology Modeller V2 package for The Reading Frame V2.

Exposes the ProMod3 WSL2 adapter, template retrieval and alignment evaluation,
independent Biopython/geometric quality assessment, end-to-end modelling pipeline,
non-blocking job manager, and V2 Pydantic schemas.
"""

from app.bio.structure.homology import (
    validate_and_configure_aligner,
    SUPPORTED_SUBSTITUTION_MATRICES,
    SUPPORTED_ALIGNMENT_MODES,
    SUPPORTED_TERMINAL_GAP_POLICIES,
)
from app.bio.structure.homology_v2.promod3_engine import ProMod3Engine
from app.bio.structure.homology_v2.schemas import (
    AlignmentGapSegment,
    TemplatePreparationResult,
    TemplateAlignmentEvaluation,
    EvaluatedTemplateCandidateSummary,
    StructuralQualityAssessment,
    ResidueQualityAndAccuracyPoint,
    QMEANAssessmentReport,
    MolProbityAndStereochemistryReport,
    IndependentModelQualityReport,
    StructuralAccuracyBenchmarkReport,
    HomologyV2BenchmarkRequest,
    HomologyV2JobSubmitRequest,
    HomologyV2JobSummaryResponse,
    HomologyV2JobStatusResponse,
    HomologyV2ModellingReport,
)
from app.bio.structure.homology_v2.accuracy_benchmark import (
    extract_ligands_from_structure_text,
    analyze_dihedrals_and_cbeta,
    run_molprobity_and_stereochemistry_assessment,
    run_qmean_web_assessment,
    run_openstructure_accuracy_benchmark,
    evaluate_model_quality_and_benchmark,
)
from app.bio.structure.homology_v2.template_selection import (
    TemplatePreparationError,
    InvalidPDBIdentifierError,
    TemplateNotFoundError,
    TemplateChainNotFoundError,
    IncompatibleAlignmentError,
    validate_pdb_id,
    validate_chain_id,
    prepare_template_structure,
    evaluate_template_alignment,
    build_evaluated_candidate_summary,
    select_best_template_from_rcsb,
)
from app.bio.structure.homology_v2.quality_assessment import (
    assess_generated_model,
)
from app.bio.structure.homology_v2.modelling_pipeline import (
    HomologyModellingPipelineV2,
    resolve_storage_root,
    get_safe_job_storage_dir,
    save_job_artifacts,
)
from app.bio.structure.homology_v2.job_manager import (
    HomologyJobManagerV2,
    global_homology_manager_v2,
)

__all__ = [
    "ProMod3Engine",
    "AlignmentGapSegment",
    "TemplatePreparationResult",
    "TemplateAlignmentEvaluation",
    "EvaluatedTemplateCandidateSummary",
    "StructuralQualityAssessment",
    "ResidueQualityAndAccuracyPoint",
    "QMEANAssessmentReport",
    "MolProbityAndStereochemistryReport",
    "IndependentModelQualityReport",
    "StructuralAccuracyBenchmarkReport",
    "HomologyV2BenchmarkRequest",
    "HomologyV2JobSubmitRequest",
    "HomologyV2JobSummaryResponse",
    "HomologyV2JobStatusResponse",
    "HomologyV2ModellingReport",
    "extract_ligands_from_structure_text",
    "analyze_dihedrals_and_cbeta",
    "run_molprobity_and_stereochemistry_assessment",
    "run_qmean_web_assessment",
    "run_openstructure_accuracy_benchmark",
    "evaluate_model_quality_and_benchmark",
    "TemplatePreparationError",
    "InvalidPDBIdentifierError",
    "TemplateNotFoundError",
    "TemplateChainNotFoundError",
    "IncompatibleAlignmentError",
    "validate_pdb_id",
    "validate_chain_id",
    "prepare_template_structure",
    "evaluate_template_alignment",
    "build_evaluated_candidate_summary",
    "select_best_template_from_rcsb",
    "validate_and_configure_aligner",
    "SUPPORTED_SUBSTITUTION_MATRICES",
    "SUPPORTED_ALIGNMENT_MODES",
    "SUPPORTED_TERMINAL_GAP_POLICIES",
    "assess_generated_model",
    "HomologyModellingPipelineV2",
    "resolve_storage_root",
    "get_safe_job_storage_dir",
    "save_job_artifacts",
    "HomologyJobManagerV2",
    "global_homology_manager_v2",
]

