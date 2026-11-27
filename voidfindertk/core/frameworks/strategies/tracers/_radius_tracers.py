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

"""Tracers within the radius of each void.

The strategy is :func:`radius_tracers`, with the signature shared by
every strategy: ``radius_tracers(voids, batches=1, **kwargs)``;
settings it does not use are accepted in ``kwargs`` and ignored.

Usage::

    from voidfindertk.core.frameworks.strategies.tracers import (
        _radius_tracers,
    )

    tracers = _radius_tracers.radius_tracers(voids, batches=5)
"""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np


from ....voids.properties import Tracers


# =============================================================================
# STRATEGY
# =============================================================================


def radius_tracers(voids, batches=1, **kwargs):
    """Tracers within the radius of each void (none if the radius is NaN).

    Uses ``voids.properties_.radius``.

    Parameters
    ----------
    voids : VoidsABC
        ``VoidsSingle`` or ``VoidsEnsemble``.
    batches : int, default 1
        Number of batches for the pair search (per catalogue, for an
        ensemble).
    **kwargs
        Other settings, not used by this strategy: they are accepted and
        ignored, so every strategy can be called with the same settings.

    Returns
    -------
    Tracers
    """
    index = np.where(np.asarray(voids.properties_.radius) > 0)[0]

    found = tracers_within_radius(voids.filter_by_index(index), batches)

    tracers = [np.empty(0, dtype=np.int64) for _ in range(len(voids))]
    for i, idx in enumerate(index):
        tracers[idx] = found[i]
    return Tracers(tracers=tracers)


# =============================================================================
# METHODS
# =============================================================================


def tracers_within_radius(voids, batches):
    """Indices (in the box) of the tracers within the radius of each void.

    All the voids must have a valid radius.
    """
    tracers_idx = []
    for batch in voids.batches(batches):
        counts = batch.nn_search(
            r_min=0.0,
            r_max=1.0,  # scaled: 1 * R of each void
            search_type="scaled_radius",
            nn_search_method="grispy_bubble",
        )
        tracers_idx = tracers_idx + counts.index
    return tracers_idx
