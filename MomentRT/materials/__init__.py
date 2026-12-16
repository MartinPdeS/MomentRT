"""Premade material configurations for illustrative tissue models."""

from __future__ import annotations
import MomentRT.materials.liquids as liquids  # noqa: F401 -- public submodule
import MomentRT.materials.skin as skin  # noqa: F401 -- public submodule
from MomentRT.materials.liquids import Intralipid, Water
from MomentRT.materials.perfusion import PerfusedDermis
from MomentRT.materials.skin import Dermis, Epidermis
from MomentRT.materials.tissue import SpectralTissue

__all__ = ["SpectralTissue", "liquids", "skin", "Water", "Intralipid", "Epidermis", "Dermis", "PerfusedDermis"]
