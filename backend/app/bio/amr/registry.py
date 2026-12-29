"""
AMR Resource Registry & Environmental Discovery.
Maintains resource capability definitions and dynamically probes local binaries,
database paths, and verified remote API endpoints.
"""

from __future__ import annotations

import logging
import os
import shutil
import sys
from typing import Dict, List, Any, Optional
import httpx

from app.config import get_settings
from app.models_amr import (
    ResourceRole,
    ResourceState,
    ResourceCapabilitySchema,
    AMRStatusResponse,
    _utcnow,
)

logger = logging.getLogger(__name__)


class ResourceCapability:
    """
    Metadata and dynamic state definition for an AMR analytical engine,
    reference database, or structural mapping resource.
    """

    def __init__(
        self,
        resource_id: str,
        display_name: str,
        role: ResourceRole,
        supported_input_types: List[str],
        description: str = "",
        official_doc_url: str = "",
        binary_setting_key: Optional[str] = None,
        api_url_setting_key: Optional[str] = None,
        capabilities: Optional[List[str]] = None,
    ):
        self.resource_id = resource_id
        self.display_name = display_name
        self.role = role
        self.supported_input_types = supported_input_types
        self.description = description
        self.official_doc_url = official_doc_url
        self.binary_setting_key = binary_setting_key
        self.api_url_setting_key = api_url_setting_key
        self.capabilities = capabilities or []

        # Dynamic state fields
        self.state: ResourceState = ResourceState.UNAVAILABLE
        self.version_engine: str = "UNAVAILABLE"
        self.version_database: str = "UNAVAILABLE"
        self.is_live_verified: bool = False

    def to_schema(self) -> ResourceCapabilitySchema:
        return ResourceCapabilitySchema(
            resource_id=self.resource_id,
            display_name=self.display_name,
            role=self.role,
            supported_input_types=self.supported_input_types,
            state=self.state,
            version_engine=self.version_engine,
            version_database=self.version_database,
            capabilities=self.capabilities,
            description=self.description,
            is_live_verified=self.is_live_verified,
        )


class Registry:
    """
    Central registry for AMR resources with asynchronous environmental detection.
    """

    def __init__(self):
        self._capabilities: Dict[str, ResourceCapability] = {}

    def register(self, cap: ResourceCapability) -> None:
        self._capabilities[cap.resource_id] = cap

    def get_capability(self, resource_id: str) -> Optional[ResourceCapability]:
        return self._capabilities.get(resource_id)

    def list_all(self) -> List[ResourceCapability]:
        return list(self._capabilities.values())

    def get_applicable_resources(self, input_type: str) -> List[ResourceCapability]:
        return [
            c
            for c in self._capabilities.values()
            if input_type in c.supported_input_types
        ]

    async def detect_system_capabilities(self) -> AMRStatusResponse:
        """
        Dynamically probe local CLI adapters and configured remote REST API endpoints
        concurrently with TTL caching (DEF-011) and without mutating shared capability
        state across concurrent requests (DEF-012).
        """
        import asyncio
        from app.bio.amr.adapters.amrfinder import AMRFinderPlusAdapter
        from app.bio.amr.adapters.base import BaseAMREngineAdapter, ResourcePreflightResult
        from app.bio.amr.adapters.card_rgi import CARDRGIAdapter
        from app.bio.amr.adapters.resfinder import ResFinderAdapter
        from app.bio.amr.adapters.megares import MEGAResAdapter

        adapters = {
            "amrfinderplus": AMRFinderPlusAdapter(),
            "card_rgi": CARDRGIAdapter(),
            "resfinder": ResFinderAdapter(),
            "megares": MEGAResAdapter(),
        }

        settings = get_settings()

        async def _probe_single(cap: ResourceCapability, client: httpx.AsyncClient) -> ResourceCapabilitySchema:
            if cap.resource_id in adapters:
                adapter = adapters[cap.resource_id]
                try:
                    avail = await adapter.check_availability()
                    is_live = (avail == ResourceState.AVAILABLE)
                    if avail == ResourceState.AVAILABLE:
                        ver_info = await adapter.get_version_info()
                        ver_eng = ver_info.get("engine_version", "AVAILABLE")
                        ver_db = ver_info.get("database_version", "AVAILABLE")
                    else:
                        ver_eng = "UNAVAILABLE"
                        ver_db = "UNAVAILABLE"
                except Exception:
                    logger.exception("Adapter probe failed for resource '%s'", cap.resource_id)
                    avail = ResourceState.UNAVAILABLE
                    is_live = False
                    ver_eng = "UNAVAILABLE"
                    ver_db = "UNAVAILABLE"
                return ResourceCapabilitySchema(
                    resource_id=cap.resource_id,
                    display_name=cap.display_name,
                    role=cap.role,
                    supported_input_types=list(cap.supported_input_types),
                    state=avail,
                    version_engine=ver_eng,
                    version_database=ver_db,
                    capabilities=list(cap.capabilities),
                    description=cap.description,
                    is_live_verified=is_live,
                )

            # Remote structural / auxiliary resources with TTL preflight caching and short timeout
            api_url = getattr(settings, cap.api_url_setting_key, None) if cap.api_url_setting_key else None
            bin_setting = getattr(settings, cap.binary_setting_key, None) if cap.binary_setting_key else None
            cached = BaseAMREngineAdapter.get_cached_preflight(cap.resource_id, bin_setting, api_url)
            if cached is not None:
                return ResourceCapabilitySchema(
                    resource_id=cap.resource_id,
                    display_name=cap.display_name,
                    role=cap.role,
                    supported_input_types=list(cap.supported_input_types),
                    state=cached.state,
                    version_engine=cached.engine_version,
                    version_database=cached.database_version,
                    capabilities=list(cap.capabilities),
                    description=cap.description,
                    is_live_verified=(cached.state == ResourceState.AVAILABLE),
                )

            is_available = False
            is_live_verified = False

            if bin_setting:
                found_path = shutil.which(bin_setting)
                if found_path and os.path.exists(found_path):
                    is_available = True
                    is_live_verified = True

            if api_url:
                try:
                    resp = await client.get(api_url)
                    if resp.status_code < 500:
                        is_available = True
                        is_live_verified = True
                except Exception:
                    pass

            if not cap.binary_setting_key and not cap.api_url_setting_key:
                is_available = True
                is_live_verified = False

            final_state = ResourceState.AVAILABLE if is_available else ResourceState.UNAVAILABLE
            BaseAMREngineAdapter.set_cached_preflight(
                cap.resource_id,
                bin_setting,
                api_url,
                ResourcePreflightResult(
                    resource_id=cap.resource_id,
                    state=final_state,
                    diagnostic_state="INSTALLED_AND_READY" if is_available else "UNAVAILABLE",
                    reason="Remote resource reachable." if is_available else "Remote resource unreachable or timed out.",
                ),
            )
            return ResourceCapabilitySchema(
                resource_id=cap.resource_id,
                display_name=cap.display_name,
                role=cap.role,
                supported_input_types=list(cap.supported_input_types),
                state=final_state,
                version_engine="UNAVAILABLE",
                version_database="UNAVAILABLE",
                capabilities=list(cap.capabilities),
                description=cap.description,
                is_live_verified=is_live_verified if is_available else False,
            )

        async with httpx.AsyncClient(timeout=2.0, follow_redirects=True) as client:
            snapshots = await asyncio.gather(
                *[_probe_single(cap, client) for cap in self._capabilities.values()]
            )

        env_info = {
            "python_version": sys.version.split()[0],
            "platform": sys.platform,
            "database_configured": bool(settings.DATABASE_URL),
            "app_env": settings.APP_ENV,
        }

        return AMRStatusResponse(
            capabilities=list(snapshots),
            environment=env_info,
            timestamp=_utcnow(),
        )


# Global registry instance
amr_registry = Registry()

# ==========================================
# Register Official AMR Resources
# ==========================================

# 1. NCBI AMRFinderPlus
amr_registry.register(
    ResourceCapability(
        resource_id="amrfinderplus",
        display_name="NCBI AMRFinderPlus",
        role=ResourceRole.ANALYSIS_ENGINE,
        supported_input_types=["nucleotide_fasta", "protein_fasta", "gff_fasta"],
        description="NCBI bacterial AMR, virulence, and stress response gene identification engine.",
        official_doc_url="https://github.com/ncbi/amr",
        binary_setting_key="AMRFINDER_BIN_PATH",
        capabilities=[
            "acquired_resistance",
            "point_mutations",
            "stress_response",
            "virulence_factors",
            "genomic_context",
        ],
    )
)

# 2. CARD / RGI
amr_registry.register(
    ResourceCapability(
        resource_id="card_rgi",
        display_name="CARD / RGI",
        role=ResourceRole.ANALYSIS_ENGINE,
        supported_input_types=["nucleotide_fasta", "protein_fasta", "assembly"],
        description="Comprehensive Antibiotic Resistance Database & Resistance Gene Identifier.",
        official_doc_url="https://card.mcmaster.ca/",
        binary_setting_key="RGI_BIN_PATH",
        api_url_setting_key="CARD_API_URL",
        capabilities=[
            "aro_ontology",
            "homology_models",
            "strict_perfect_loose",
            "efflux_complexes",
            "point_mutations",
        ],
    )
)

# 3. ResFinder (CGE)
amr_registry.register(
    ResourceCapability(
        resource_id="resfinder",
        display_name="ResFinder / PointFinder (CGE)",
        role=ResourceRole.ANALYSIS_ENGINE,
        supported_input_types=["nucleotide_fasta", "fastq"],
        description="Center for Genomic Epidemiology acquired antimicrobial resistance and chromosomal mutation detector.",
        official_doc_url="https://cge.food.dtu.dk/services/ResFinder/",
        binary_setting_key="RESFINDER_BIN_PATH",
        api_url_setting_key="CGE_API_URL",
        capabilities=[
            "acquired_resistance",
            "point_mutations",
            "species_specific_panels",
            "disruption_detection",
        ],
    )
)

# 4. MEGARes
amr_registry.register(
    ResourceCapability(
        resource_id="megares",
        display_name="MEGARes Database",
        role=ResourceRole.REFERENCE_DATABASE,
        supported_input_types=["aligned_fasta", "nucleotide_fasta"],
        description="Hand-curated AMR database with hierarchical acyclic classification structure.",
        official_doc_url="https://megares.meglab.org/",
        capabilities=[
            "hierarchical_classification",
            "class_mechanism_group_gene",
            "high_throughput_profiling",
        ],
    )
)

# 5. RCSB PDB (Structural Tier 1)
amr_registry.register(
    ResourceCapability(
        resource_id="rcsb_pdb",
        display_name="RCSB Protein Data Bank",
        role=ResourceRole.STRUCTURAL_RESOURCE,
        supported_input_types=["protein_fasta", "sequence_id"],
        description="Tier 1 Experimental Structure Repository for high-resolution 3D macromolecular structures.",
        official_doc_url="https://www.rcsb.org/",
        api_url_setting_key="PDB_API_URL",
        capabilities=[
            "experimental_xray_cryoem",
            "ligand_binding_sites",
            "catalytic_residue_mapping",
        ],
    )
)

# 6. AlphaFold DB (Structural Tier 2)
amr_registry.register(
    ResourceCapability(
        resource_id="alphafold_db",
        display_name="AlphaFold Protein Structure Database",
        role=ResourceRole.STRUCTURAL_RESOURCE,
        supported_input_types=["protein_fasta", "uniprot_accession"],
        description="Tier 2 Computed Structure Repository offering highly accurate deep-learning structural models.",
        official_doc_url="https://alphafold.ebi.ac.uk/",
        api_url_setting_key="ALPHAFOLD_API_URL",
        capabilities=[
            "deep_learning_structure_models",
            "plddt_confidence_scores",
            "full_proteome_coverage",
        ],
    )
)

# 7. SWISS-MODEL Repository (Structural Tier 3)
amr_registry.register(
    ResourceCapability(
        resource_id="swiss_model",
        display_name="SWISS-MODEL Repository",
        role=ResourceRole.STRUCTURAL_RESOURCE,
        supported_input_types=["protein_fasta", "uniprot_accession"],
        description="Tier 3 Homology Modeling Repository for annotated 3D protein comparative models.",
        official_doc_url="https://swissmodel.expasy.org/repository",
        api_url_setting_key="SWISSMODEL_API_URL",
        capabilities=[
            "homology_models",
            "gmean_qmean_quality_estimates",
            "template_alignment_metrics",
        ],
    )
)
