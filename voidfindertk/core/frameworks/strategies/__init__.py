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

"""Strategies that compute the properties of the voids.

A strategy is a function ``strategy(voids, batches=1, **kwargs)`` that
returns one property; settings it does not use are ignored. Each
property has its own subpackage, one module per strategy:

* radius: how the radius of each void is found;
* denv: how the environment density contrast is found;
* tracers: which tracers belong to each void;
* velocity: how the velocity of each void is found;
* geometry: which shape each void is given.

``not_available`` and ``from_extra`` work for every property.
"""

# =============================================================================
# IMPORTS
# =============================================================================

from ._from_extra import from_extra
from ._not_available import not_available
from .denv import entropy
from .geometry import sphere, voronoi_hull
from .radius import integrated_delta
from .tracers import radius_tracers
from .velocity import shell_velocity

# =============================================================================
# ALL
# =============================================================================

__all__ = [
    "entropy",
    "from_extra",
    "integrated_delta",
    "not_available",
    "radius_tracers",
    "shell_velocity",
    "sphere",
    "voronoi_hull",
]
