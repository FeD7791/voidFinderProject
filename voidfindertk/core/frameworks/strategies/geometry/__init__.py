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

"""Strategies for the geometry of the voids."""

# =============================================================================
# IMPORTS
# =============================================================================

from ._sphere import sphere, sphere_geometry
from ._voronoi_hull import voronoi_hull

# =============================================================================
# ALL
# =============================================================================

__all__ = [
    "sphere",
    "sphere_geometry",
    "voronoi_hull",
]
