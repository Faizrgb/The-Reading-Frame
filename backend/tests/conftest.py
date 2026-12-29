"""pytest configuration and shared fixtures — enforces isolated temporary database for all tests."""

from __future__ import annotations

import atexit
import os
import shutil
import tempfile

# Create an isolated temporary SQLite database before any app module imports app.database.
_TEST_DB_DIR = tempfile.mkdtemp(prefix="trf_pytest_db_")
_TEST_DB_PATH = os.path.join(_TEST_DB_DIR, "test_reading_frame.db").replace("\\", "/")
os.environ["DATABASE_URL"] = f"sqlite+aiosqlite:///{_TEST_DB_PATH}"


def _cleanup_test_db_dir() -> None:
    shutil.rmtree(_TEST_DB_DIR, ignore_errors=True)


atexit.register(_cleanup_test_db_dir)

# pytest-asyncio mode
pytest_plugins = ("pytest_asyncio",)
