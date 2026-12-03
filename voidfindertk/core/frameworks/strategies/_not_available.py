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

"""Not available: the property is not given by the framework.

The strategy is :func:`not_available`, with the signature shared by
every strategy: ``not_available(voids, batches=1, **kwargs)``;
settings it does not use are accepted in ``kwargs`` and ignored.

Usage::

    from voidfindertk.core.frameworks.strategies import _not_available

    velocity = _not_available.not_available(
        voids, property_name="velocity"
    )
"""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np


from ...voids.properties import DeltaEnv, Radius, Tracers, Velocity
from ...voids.properties.geometry import empty_geometry

# =============================================================================
# STRATEGY
# =============================================================================


def not_available(voids, batches=1, *, property_name, **kwargs):
    """The property is "not available".

    The property is "not available": NaN (a NaN row per void for velocity), an
    empty index array per void (tracers) or empty arrays (geometry).

    Parameters
    ----------
    voids : VoidsABC
        ``VoidsSingle`` or ``VoidsEnsemble``.
    batches : int, default 1
        Not used; kept for the common signature.
    property_name : str
        ``"radius"``, ``"denv"``, ``"tracers"``, ``"velocity"`` or
        ``"geometry"``.
    **kwargs
        Other settings, not used by this strategy: they are accepted and
        ignored, so every strategy can be called with the same settings.
    """
    return empty_property(property_name, len(voids))


# =============================================================================
# METHODS
# =============================================================================


def empty_property(name, n_voids):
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
