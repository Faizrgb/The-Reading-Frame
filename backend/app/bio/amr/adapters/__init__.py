"""
AMR Engine Adapters package.
Exports all verified external engine adapters and base classes.
"""

from app.bio.amr.adapters.base import BaseAMREngineAdapter, CommandResult
from app.bio.amr.adapters.amrfinder import AMRFinderPlusAdapter
from app.bio.amr.adapters.card_rgi import CARDRGIAdapter
from app.bio.amr.adapters.resfinder import ResFinderAdapter
from app.bio.amr.adapters.megares import MEGAResAdapter

__all__ = [
    "BaseAMREngineAdapter",
    "CommandResult",
    "AMRFinderPlusAdapter",
    "CARDRGIAdapter",
    "ResFinderAdapter",
    "MEGAResAdapter",
]
