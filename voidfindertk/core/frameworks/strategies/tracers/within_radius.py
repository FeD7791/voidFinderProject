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

"""Tracers inside each void."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

# =============================================================================
# METHODS
# =============================================================================


def tracers_within_radius(counts, radius):
    """Tracers of each void within its radius, from counts already made.

    For frameworks that share one pair search (see ``SharedCounts``): it
    filters the neighbours found by that search, which must reach beyond
    every radius.

    Parameters
    ----------
    counts : CountsWrapper
        Neighbours of each void (``counts.index``, ``counts.dist``).
    radius : array_like, shape (n_voids,)
        Radius of each void. NaN gives an empty array.

    Returns
    -------
    list of numpy.ndarray
        One int64 array of tracer indices per void.
    """
    return [
        np.asarray(index, dtype=np.int64)[np.asarray(dist) <= r]
        for index, dist, r in zip(counts.index, counts.dist, radius)
    ]


def find_tracers(voids, batches=1):
    """Indices of the tracers within the radius of each void, own search.

    For frameworks without a shared search: it runs one search per batch
    using ``properties_.radius``.

    Parameters
    ----------
    voids : VoidsABC
        Must have ``properties_.radius``.
    batches : int, default 1
        Number of batches (per catalogue, for an ensemble).

    Returns
    -------
    list of numpy.ndarray
        One int64 array per void (in the order of ``voids``), with indices
        into the box of that void's catalogue. Voids without a valid radius
        (NaN or <= 0) get an empty array.
    """
    tracers = []
    for batch in voids.batches(batches):
        radius = np.asarray(batch.properties_.radius, dtype=float)
        valid = np.flatnonzero(np.isfinite(radius) & (radius > 0))
        rows = [np.empty(0, dtype=np.int64) for _ in range(len(batch))]
        if valid.size:
            counts = batch.filter_by_index(valid).nn_search(
                r_min=0.0,
                r_max=1.0,
                search_type="scaled_radius",
                nn_search_method="grispy_bubble",
            )
            for i, index in zip(valid, counts.index):
                rows[i] = np.asarray(index, dtype=np.int64)
            del counts
        tracers.extend(rows)
        del batch
    return tracers
