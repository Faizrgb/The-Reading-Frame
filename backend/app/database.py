"""
Async database session management.
"""

from __future__ import annotations
from typing import AsyncGenerator
from urllib.parse import parse_qsl, urlencode, urlsplit, urlunsplit

from sqlalchemy.ext.asyncio import create_async_engine, async_sessionmaker, AsyncSession

from app.config import get_settings
from app.models import Base

settings = get_settings()


def normalize_async_database_url(raw_url: str) -> tuple[str, dict]:
    """
    Normalize SQLite or PostgreSQL (including Neon) connection URLs for SQLAlchemy async engines.
    - Converts `postgres://` or `postgresql://` to `postgresql+asyncpg://`.
    - Translates libpq query parameters (`sslmode`, `channel_binding`) that asyncpg rejects into
      `connect_args={'ssl': True}` when SSL is required.
    """
    url = raw_url.strip()
    if url.startswith("sqlite"):
        return url, {"timeout": 30}

    if url.startswith("postgres://"):
        url = "postgresql+asyncpg://" + url[len("postgres://"):]
    elif url.startswith("postgresql://"):
        url = "postgresql+asyncpg://" + url[len("postgresql://"):]

    parts = urlsplit(url)
    query_pairs = parse_qsl(parts.query, keep_blank_values=True)
    filtered_pairs: list[tuple[str, str]] = []
    connect_args: dict = {}

    for k, v in query_pairs:
        kl = k.lower()
        if kl == "sslmode":
            if v.lower() in ("require", "verify-ca", "verify-full", "prefer"):
                connect_args["ssl"] = True
            elif v.lower() == "disable":
                connect_args["ssl"] = False
        elif kl == "channel_binding":
            # asyncpg does not accept libpq's channel_binding parameter in DSN
            continue
        else:
            filtered_pairs.append((k, v))

    normalized = urlunsplit((parts.scheme, parts.netloc, parts.path, urlencode(filtered_pairs), parts.fragment))
    return normalized, connect_args


_db_url, _connect_args = normalize_async_database_url(settings.DATABASE_URL)
_is_sqlite = _db_url.startswith("sqlite")
_engine_kwargs: dict = {
    "echo": settings.DEBUG,
    "future": True,
}
if _connect_args:
    _engine_kwargs["connect_args"] = _connect_args
if not _is_sqlite:
    _engine_kwargs["pool_pre_ping"] = True
    _engine_kwargs["pool_recycle"] = 300
    _engine_kwargs["pool_size"] = 5
    _engine_kwargs["max_overflow"] = 10

engine = create_async_engine(_db_url, **_engine_kwargs)

AsyncSessionLocal = async_sessionmaker(
    bind=engine,
    class_=AsyncSession,
    expire_on_commit=False,
)


async def init_db() -> None:
    """Create all tables on startup and apply non-destructive idempotent column migrations."""
    from sqlalchemy import text
    async with engine.begin() as conn:
        await conn.run_sync(Base.metadata.create_all)
        if not _is_sqlite:
            await conn.execute(text("ALTER TABLE amr_analyses ADD COLUMN IF NOT EXISTS original_fasta TEXT"))
            await conn.execute(text("ALTER TABLE amr_analyses ADD COLUMN IF NOT EXISTS contig_metadata JSONB"))
            await conn.execute(text("ALTER TABLE amr_analyses ADD COLUMN IF NOT EXISTS is_legacy BOOLEAN NOT NULL DEFAULT FALSE"))
            await conn.execute(text("UPDATE amr_analyses SET is_legacy = TRUE WHERE original_fasta IS NULL AND is_legacy = FALSE"))
        else:
            for col_sql in (
                "ALTER TABLE amr_analyses ADD COLUMN original_fasta TEXT",
                "ALTER TABLE amr_analyses ADD COLUMN contig_metadata JSON",
                "ALTER TABLE amr_analyses ADD COLUMN is_legacy BOOLEAN NOT NULL DEFAULT 0",
            ):
                try:
                    await conn.execute(text(col_sql))
                except Exception:
                    pass
            try:
                await conn.execute(text("UPDATE amr_analyses SET is_legacy = 1 WHERE original_fasta IS NULL AND is_legacy = 0"))
            except Exception:
                pass


async def close_db() -> None:
    """Dispose of database connection pool on shutdown."""
    await engine.dispose()


async def get_db() -> AsyncGenerator[AsyncSession, None]:
    """FastAPI dependency: yields a database session."""
    async with AsyncSessionLocal() as session:
        try:
            yield session
            await session.commit()
        except Exception:
            await session.rollback()
            raise
