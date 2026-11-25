#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================

"""Frameworks: the set of strategies that gives voids their properties."""

# =============================================================================
# IMPORTS
# =============================================================================

from .framework import Framework
from .strategy_abc import StrategyABC
from .strategies.denv import DeltaEnvCalculator, EntropyDenv
from .strategies.from_extra import FromExtra
from .strategies.geometry import SphereGeometry, VoronoiHullGeometry
from .strategies.not_available import NotAvailable
from .strategies.radius import IntegratedDeltaRadius
from .strategies.tracers import TracersWithinRadius
from .strategies.velocity import MeanVelocityInShell

# =============================================================================
# ALL
# =============================================================================

__all__ = [
    "DeltaEnvCalculator",
    "EntropyDenv",
    "Framework",
    "FromExtra",
    "IntegratedDeltaRadius",
    "MeanVelocityInShell",
    "NotAvailable",
    "SphereGeometry",
    "StrategyABC",
    "TracersWithinRadius",
    "VoronoiHullGeometry",
]
