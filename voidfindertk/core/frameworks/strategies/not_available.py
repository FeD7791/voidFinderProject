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

"""NotAvailable strategy: the property is not given by the framework."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np


from ..strategy_abc import StrategyABC
from ...voids.properties import DeltaEnv, Radius, Tracers, Velocity
from ...voids.properties.geometry import empty_geometry


# =============================================================================
# STRATEGY
# =============================================================================


@attrs.define
class NotAvailable(StrategyABC):
    """The property is "not available": NaN (a NaN row per void for
    velocity), an empty index array per void (tracers) or empty arrays
    (geometry).

    Parameters
    ----------
    property_name : str
        ``"radius"``, ``"denv"``, ``"tracers"``, ``"velocity"`` or
        ``"geometry"``.
    """

    property_name: str = attrs.field()

    def compute(self, voids, batches):
        return not_available(self.property_name, len(voids))


# =============================================================================
# UTILS
# =============================================================================


def not_available(name, n_voids):
    """The "not available" value of property ``name`` for ``n_voids``."""
    builders = {
        "radius": lambda n: Radius(radius=np.full(n, np.nan)),
        "denv": lambda n: DeltaEnv(denv=np.full(n, np.nan)),
        "tracers": lambda n: Tracers(
            tracers=[np.empty(0, dtype=np.int64) for _ in range(n)]
        ),
        "velocity": lambda n: Velocity(velocity=np.full((n, 3), np.nan)),
        "geometry": empty_geometry,
    }
    return builders[name](n_voids)
