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

"""Frameworks: the set of strategies that gives voids their properties.

Users apply a framework with ``voids.to_framework(...)``, naming one
strategy per property (see :data:`STRATEGIES`).
"""

# =============================================================================
# IMPORTS
# =============================================================================

from ._framework import STRATEGIES, framework

# =============================================================================
# ALL
# =============================================================================

__all__ = [
    "STRATEGIES",
    "framework",
]
