"""Tests for shared HTTP client pooling, TTLCache, and Settings DEBUG parsing."""

from __future__ import annotations

import time
import pytest

from app.config import Settings
from app.http_client import TTLCache, close_shared_http_client, get_shared_http_client


def test_settings_debug_parses_release_and_prod_strings():
    assert Settings(DEBUG="release").DEBUG is False
    assert Settings(DEBUG="production").DEBUG is False
    assert Settings(DEBUG="false").DEBUG is False
    assert Settings(DEBUG="development").DEBUG is True
    assert Settings(DEBUG="true").DEBUG is True


def test_ttl_cache_eviction_and_expiration():
    cache: TTLCache[str] = TTLCache(maxsize=2, ttl_seconds=60.0)
    cache.set("a", "1")
    cache.set("b", "2")
    assert cache.get("a") == "1"  # 'a' is now MRU
    cache.set("c", "3")  # evicts 'b'
    assert cache.get("b") is None
    assert cache.get("a") == "1"
    assert cache.get("c") == "3"

    short_cache: TTLCache[str] = TTLCache(maxsize=2, ttl_seconds=1.0)
    short_cache.set("x", "val")
    # Force expiration by adjusting entry timestamp
    k = "x"
    _, v = short_cache._data[k]
    short_cache._data[k] = (time.monotonic() - 1.0, v)
    assert short_cache.get("x") is None


@pytest.mark.asyncio
async def test_shared_http_client_lifecycle():
    c1 = await get_shared_http_client()
    c2 = await get_shared_http_client()
    assert c1 is c2
    assert not c1.is_closed
    await close_shared_http_client()
    assert c1.is_closed

