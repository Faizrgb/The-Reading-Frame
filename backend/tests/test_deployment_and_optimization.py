"""
Regression tests for deployment readiness, native Linux portability,
Neon PostgreSQL URL normalization, and zero hardcoded developer defaults.
"""
from __future__ import annotations

import os
from unittest.mock import patch

import pytest

from app.config import Settings
from app.database import normalize_async_database_url
from app.bio.amr.adapters.base import BaseAMREngineAdapter
from app.bio.structure.homology_v2.promod3_engine import ProMod3Engine


def test_normalize_async_database_url_neon_and_sqlite():
    # SQLite passes through with timeout
    u, ca = normalize_async_database_url("sqlite+aiosqlite:///./reading_frame.db")
    assert u == "sqlite+aiosqlite:///./reading_frame.db"
    assert ca == {"timeout": 30}

    # Standard Neon Postgres URL with sslmode=require & channel_binding=require
    neon_raw = "postgresql://user:pass@ep-cool-123.us-east-2.aws.neon.tech/neondb?sslmode=require&channel_binding=require"
    u, ca = normalize_async_database_url(neon_raw)
    assert u == "postgresql+asyncpg://user:pass@ep-cool-123.us-east-2.aws.neon.tech/neondb"
    assert ca == {"ssl": True}
    assert "sslmode" not in u
    assert "channel_binding" not in u

    # Legacy postgres:// scheme with sslmode=disable and custom param preserved
    u2, ca2 = normalize_async_database_url("postgres://u:p@db:5432/app?sslmode=disable&application_name=trf")
    assert u2.startswith("postgresql+asyncpg://u:p@db:5432/app")
    assert "application_name=trf" in u2
    assert ca2 == {"ssl": False}


def test_config_defaults_have_no_personal_developer_paths():
    s = Settings(_env_file=None)
    for field_name in (
        "AMRFINDER_BIN_PATH",
        "AMRFINDER_DB_PATH",
        "RGI_BIN_PATH",
        "CARD_DB_PATH",
        "RESFINDER_BIN_PATH",
        "RESFINDER_DB_PATH",
        "POINTFINDER_DB_PATH",
        "BLASTN_BIN_PATH",
        "MEGARES_DB_PATH",
        "PROMOD3_CONDA_ENV_PATH",
    ):
        val = str(getattr(s, field_name) or "")
        assert "faiz" not in val.lower(), f"Hardcoded username found in Settings.{field_name}: {val}"
        assert "/mnt/c/" not in val.lower(), f"Hardcoded Windows mount found in Settings.{field_name}: {val}"


def test_promod3_engine_native_linux_command_has_no_wsl():
    with patch("app.bio.structure.homology_v2.promod3_engine.sys.platform", "linux"):
        eng = ProMod3Engine(conda_env_path="/opt/rf_tools/env")
        assert eng._use_wsl is False
        avail_cmd = eng._build_availability_command()
        assert avail_cmd == ["/opt/rf_tools/env/bin/pm", "help"]
        assert "wsl.exe" not in avail_cmd
        model_cmd = eng._build_model_command("/tmp/aln.fasta", "/tmp/tpl.pdb", "/tmp/out.pdb")
        assert model_cmd[0] == "/opt/rf_tools/env/bin/pm"
        assert "wsl.exe" not in model_cmd
        assert eng.to_exec_path("/tmp/model.pdb").endswith("model.pdb")


def test_amr_linux_conda_env_prepends_bin_dir():
    env = BaseAMREngineAdapter.build_linux_conda_env(
        "/opt/conda/envs/rgi/bin/rgi",
        extra={"GIT_PYTHON_REFRESH": "quiet"},
    )
    assert env["GIT_PYTHON_REFRESH"] == "quiet"
    assert env["PATH"].startswith("/opt/conda/envs/rgi/bin" + os.pathsep)
