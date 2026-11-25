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

from .sphere import SPHERE_POINTS, SphereGeometry, sphere_geometry
from .voronoi_hull import VoronoiHullGeometry, voronoi_hull_geometry

# =============================================================================
# ALL
# =============================================================================

__all__ = [
    "SPHERE_POINTS",
    "SphereGeometry",
    "VoronoiHullGeometry",
    "sphere_geometry",
    "voronoi_hull_geometry",
]
