"""
Application configuration using pydantic-settings.
All environment-specific values are configurable, not hard-coded.
"""

from __future__ import annotations
from functools import lru_cache
from typing import Any
from pydantic import field_validator
from pydantic_settings import BaseSettings, SettingsConfigDict


class Settings(BaseSettings):
    model_config = SettingsConfigDict(env_file=".env", env_file_encoding="utf-8", extra="ignore")

    # Application
    APP_NAME: str = "The Reading Frame"
    APP_VERSION: str = "2.0.0"
    APP_ENV: str = "development"
    DEBUG: bool = True

    @field_validator("DEBUG", mode="before")
    @classmethod
    def _parse_debug_flag(cls, v: Any) -> Any:
        if isinstance(v, str):
            low = v.strip().lower()
            if low in ("release", "prod", "production", "false", "0", "no", "off"):
                return False
            if low in ("debug", "dev", "development", "true", "1", "yes", "on"):
                return True
        return v

    # API
    API_PREFIX: str = "/api/v1"
    CORS_ORIGINS: list[str] = [
        "http://localhost:3000",
        "http://127.0.0.1:3000",
        "http://localhost:1234",
        "http://127.0.0.1:1234",
    ]
    AMR_EXTRA_CORS_ORIGINS: str = ""
    CORS_ORIGIN_REGEX: str | None = r"^https?://(localhost|127\.0\.0\.1)(:\d+)?$"

    @field_validator("CORS_ORIGINS", mode="before")
    @classmethod
    def _parse_cors_origins(cls, v: Any) -> list[str]:
        if isinstance(v, str):
            return [o.strip() for o in v.split(",") if o.strip() and o.strip() != "*"]
        if isinstance(v, list):
            return [str(o).strip() for o in v if str(o).strip() and str(o).strip() != "*"]
        return []

    def resolved_cors_origins(self) -> list[str]:
        """Return deduplicated allowed origins combining CORS_ORIGINS and AMR_EXTRA_CORS_ORIGINS (never '*')."""
        origins = [o for o in (self.CORS_ORIGINS or []) if o and o != "*"]
        if self.AMR_EXTRA_CORS_ORIGINS:
            for item in self.AMR_EXTRA_CORS_ORIGINS.split(","):
                o = item.strip()
                if o and o != "*" and o not in origins:
                    origins.append(o)
        return origins

    # Database
    DATABASE_URL: str = "postgresql+asyncpg://postgres:postgres@localhost:5432/reading_frame"

    # WSL Configuration (Windows Subsystem for Linux)
    WSL_DISTRO_NAME: str = "Ubuntu-24.04"

    # AMR Engine Binary Paths & API Endpoints (override via .env or container environment)
    AMRFINDER_BIN_PATH: str = "amrfinder"
    AMRFINDER_DB_PATH: str | None = None
    RGI_BIN_PATH: str = "rgi"
    CARD_DB_PATH: str | None = None
    RESFINDER_BIN_PATH: str = "python3"
    RESFINDER_DB_PATH: str | None = None
    POINTFINDER_DB_PATH: str | None = None
    BLASTN_BIN_PATH: str = "blastn"
    MEGARES_DB_PATH: str | None = None
    CARD_API_URL: str = "https://card.mcmaster.ca/api"
    CGE_API_URL: str = "https://cge.food.dtu.dk/services/ResFinder"
    PDB_API_URL: str = "https://data.rcsb.org/rest/v1/core/entry"
    ALPHAFOLD_API_URL: str = "https://alphafold.ebi.ac.uk/api/prediction"
    SWISSMODEL_API_URL: str = "https://swissmodel.expasy.org/repository/uniprot"
    NCBI_EMAIL: str = "thereadingframe@bioinformatics.local"

    # AMR Configurable Software Defaults (Genomic Context & Reconciliation)
    AMR_NEIGHBORHOOD_WINDOW_BP: int = 5000
    AMR_MAX_FLANKING_FEATURES: int = 3
    AMR_CO_LOCALIZATION_THRESHOLD_BP: int = 10000
    AMR_SPATIAL_CLUSTERING_WINDOW_BP: int = 100
    AMR_FULL_COVERAGE_HEURISTIC_PERCENT: float = 90.0
    AMR_TIER_A_REF_COVERAGE_PERCENT: float = 80.0
    AMR_TIER_B_REF_COVERAGE_PERCENT: float = 50.0
    AMR_MIN_IDENTITY_PERCENT: float = 80.0
    AMR_MEGARES_EVALUE_MAX: float = 1e-5
    AMR_HSP_MAX_GAP_BP: int = 150
    AMR_HSP_MAX_OVERLAP_BP: int = 50

    # AMR Preflight Caching, Timeouts, Concurrency & Production Security
    AMR_PREFLIGHT_CACHE_TTL_SECONDS: int = 300
    AMR_STARTUP_TIMEOUT_SECONDS: float = 30.0
    AMR_EXECUTION_TIMEOUT_SECONDS: float = 120.0
    AMR_MAX_CONCURRENT_SUBPROCESSES: int = 4
    AMR_MAX_CONCURRENT_ANALYSES_PER_CLIENT: int = 3
    AMR_RATE_LIMIT_PER_MINUTE: int = 60
    AMR_API_KEY: str | None = None
    AMR_REQUIRE_AUTH_IN_PRODUCTION: bool = True
    AMR_TRUSTED_PROXIES: list[str] = ["127.0.0.1", "::1"]
    AMR_MAX_CONTIGS: int = 500
    AMR_COMPARE_MAX_SEQUENCES: int = 20
    AMR_COMPARE_MAX_ANALYSIS_IDS: int = 50
    AMR_MEGARES_OFFICIAL_VERSION: str = "MEGARes_v3.00"

    # Sequence limits (configurable)
    MAX_SEQUENCE_LENGTH: int = 1_000_000       # 1 Mbp max input
    MAX_UPLOAD_SIZE_BYTES: int = 10 * 1024 * 1024  # 10 MB

    # Advanced Sequence Analysis Settings
    DEFAULT_SLIDING_WINDOW_SIZE: int = 100
    DEFAULT_SLIDING_STEP_SIZE: int = 20
    MIN_SLIDING_WINDOW_SIZE: int = 5
    DEFAULT_SALT_NA_MM: float = 50.0
    DEFAULT_PRIMER_CONC_NM: float = 250.0

    # Pairwise Alignment Lab Settings
    ALIGNMENT_MAX_CELLS: int = 50_000_000
    ALIGNMENT_MAX_SEQUENCE_LENGTH: int = 25_000
    DEFAULT_MATCH_SCORE: float = 2.0
    DEFAULT_MISMATCH_PENALTY: float = -1.0
    DEFAULT_GAP_OPEN_PENALTY: float = -5.0
    DEFAULT_GAP_EXTEND_PENALTY: float = -1.0

    # Translation settings
    DEFAULT_GENETIC_CODE: int = 1
    DEFAULT_MIN_ORF_LENGTH_AA: int = 30
    DEFAULT_MIN_ORF_LENGTH_NT: int = 90
    MAX_MIN_ORF_LENGTH_AA: int = 10_000
    TRANSLATION_MAX_COMPARE_CODES: int = 10

    # Protein settings
    DEFAULT_HYDROPHOBICITY_WINDOW: int = 9
    MAX_PROTEIN_LENGTH: int = 50_000
    PROTEIN_BATCH_MAX_SEQUENCES: int = 50
    PROTEIN_BATCH_MAX_TOTAL_CHARS: int = 100_000
    PROTEIN_BATCH_MAX_SEQUENCE_LENGTH: int = 10_000

    # Homology Modeller V2 (ProMod3 Linux/WSL2 & Durable Storage)
    PROMOD3_CONDA_ENV_PATH: str = "/opt/rf_tools/env"
    HOMOLOGY_V2_STORAGE_DIR: str = "storage/homology_v2"
    HOMOLOGY_V2_MAX_CONCURRENT_JOBS: int = 2
    HOMOLOGY_V2_JOB_TIMEOUT_SECONDS: float = 300.0
    HOMOLOGY_V2_RETENTION_DAYS: float = 14.0
    HOMOLOGY_V2_CLEANUP_TEMP_MAX_AGE_HOURS: float = 6.0

    # History
    MAX_HISTORY_RESULTS: int = 100


@lru_cache()
def get_settings() -> Settings:
    return Settings()
