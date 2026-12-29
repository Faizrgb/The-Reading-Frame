"""
Shared async HTTP client and bounded in-memory TTL cache for external bioinformatics APIs.

Reuses TCP/TLS connections across RCSB, AlphaFold DB, SWISS-MODEL, and NCBI calls,
and caches immutable/slow-changing RCSB entry metadata and coordinate downloads.
"""

from __future__ import annotations

import asyncio
import time
from collections import OrderedDict
from threading import Lock
from typing import Any, Generic, Optional, Tuple, TypeVar

import httpx

T = TypeVar("T")

_SHARED_CLIENT: Optional[httpx.AsyncClient] = None
_CLIENT_LOCK = asyncio.Lock()


async def get_shared_http_client() -> httpx.AsyncClient:
    """Return a shared, pooled httpx.AsyncClient instance for the current event loop."""
    global _SHARED_CLIENT
    if _SHARED_CLIENT is not None and not _SHARED_CLIENT.is_closed:
        return _SHARED_CLIENT
    async with _CLIENT_LOCK:
        if _SHARED_CLIENT is None or _SHARED_CLIENT.is_closed:
            _SHARED_CLIENT = httpx.AsyncClient(
                timeout=httpx.Timeout(20.0, connect=10.0),
                limits=httpx.Limits(max_connections=40, max_keepalive_connections=15),
                follow_redirects=True,
            )
        return _SHARED_CLIENT


async def close_shared_http_client() -> None:
    """Gracefully close the shared httpx.AsyncClient during application shutdown."""
    global _SHARED_CLIENT
    if _SHARED_CLIENT is not None and not _SHARED_CLIENT.is_closed:
        await _SHARED_CLIENT.aclose()
    _SHARED_CLIENT = None


class TTLCache(Generic[T]):
    """Thread-safe bounded LRU cache with per-entry TTL expiration."""

    def __init__(self, maxsize: int = 128, ttl_seconds: float = 3600.0) -> None:
        self.maxsize = max(1, maxsize)
        self.ttl_seconds = max(1.0, ttl_seconds)
        self._data: OrderedDict[Any, Tuple[float, T]] = OrderedDict()
        self._lock = Lock()

    def get(self, key: Any) -> Optional[T]:
        now = time.monotonic()
        with self._lock:
            entry = self._data.get(key)
            if entry is None:
                return None
            expires_at, value = entry
            if now >= expires_at:
                del self._data[key]
                return None
            self._data.move_to_end(key)
            return value

    def set(self, key: Any, value: T) -> None:
        expires_at = time.monotonic() + self.ttl_seconds
        with self._lock:
            if key in self._data:
                self._data.move_to_end(key)
            self._data[key] = (expires_at, value)
            while len(self._data) > self.maxsize:
                self._data.popitem(last=False)

    def clear(self) -> None:
        with self._lock:
            self._data.clear()

    def __len__(self) -> int:
        with self._lock:
            return len(self._data)


# Shared caches for RCSB entry metadata and raw PDB coordinate downloads
rcsb_entry_cache: TTLCache[Any] = TTLCache(maxsize=256, ttl_seconds=3600.0)
rcsb_pdb_cache: TTLCache[str] = TTLCache(maxsize=64, ttl_seconds=3600.0)

