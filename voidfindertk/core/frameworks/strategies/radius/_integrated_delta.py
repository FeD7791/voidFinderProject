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

"""Radius by integrated density contrast.

The radius of a void is the largest distance at which its integrated
density contrast is still below ``delta``, searched up to ``r_max``.

The strategy is :func:`integrated_delta`, with the signature shared by
every strategy: ``integrated_delta(voids, batches=1, **kwargs)``;
settings it does not use are accepted in ``kwargs`` and ignored.

Usage::

    from voidfindertk.core.frameworks.strategies.radius import (
        _integrated_delta,
    )

    radius = _integrated_delta.integrated_delta(voids, batches=5, r_max=200)
"""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np


from ....voids.properties import Radius

# =============================================================================
# STRATEGY
# =============================================================================


def integrated_delta(voids, batches=1, *, r_max, delta=-0.8, **kwargs):
    """Radius where the integrated density contrast reaches ``delta``.

    Radius: largest distance at which the integrated density contrast of the
    void is still below ``delta``, searched up to ``r_max`` (NaN if it never
    is).

    Parameters
    ----------
    voids : VoidsABC
        ``VoidsSingle`` or ``VoidsEnsemble``.
    batches : int, default 1
        Number of batches for the pair search (per catalogue, for an
        ensemble).
    r_max : float
        Extent of the search (box units); must reach beyond the largest
        expected radius.
    delta : float, default -0.8
        Integrated density contrast that defines the radius.
    **kwargs
        Other settings, not used by this strategy: they are accepted and
        ignored, so every strategy can be called with the same settings.

    Returns
    -------
    Radius
    """
    mean_density = float(voids.mean_density)
    radius = []
    for batch, counts in voids.search_batches(
        batches,
        r_min=0.0,
        r_max=float(r_max),
        search_type="fixed_scale",
        nn_search_method="kdtree_tree_bubble",
    ):
        radius.append(
            integrated_delta_radius(counts.dist, float(delta), mean_density)
        )
        del batch, counts
    return Radius(radius=np.concatenate(radius))


# =============================================================================
# METHODS
# =============================================================================


def integrated_delta_radius(distances, delta_threshold, mean_dens):
    """Radius of each void from the distances to its tracers.

    Parameters
    ----------
    distances : list of numpy.ndarray
        Distances from each center to its neighbours (``counts.dist``).
    delta_threshold : float
        Integrated density contrast that defines the radius.
    mean_dens : float
        Mean tracer density.

    Returns
    -------
    numpy.ndarray, shape (n_voids,)
        NaN for the voids whose contrast never goes below the threshold.
    """
    radius = []
    for dist in distances:
        n_tracers = np.arange(len(dist)) + 1.0
        sorted_dist = np.sort(dist)
        dist_ = (sorted_dist[1:] + sorted_dist[:-1]) / 2
        vol = (4 / 3) * np.pi * dist_**3
        delta = (n_tracers[:-1] / vol) / mean_dens - 1
        below = delta < delta_threshold
        radius.append(dist_[below][-1] if np.any(below) else np.nan)
    return np.array(radius)
