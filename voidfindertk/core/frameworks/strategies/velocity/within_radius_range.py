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

"""Void velocity: mean velocity of the tracers in a shell around the void.

The shell is given in units of the void radius, ``(k_min, k_max)``: a
tracer at distance ``d`` from the center belongs to it when
``k_min * R < d <= k_max * R``.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

# =============================================================================
# METHODS
# =============================================================================


def check_radius_range(radius_range):
    """Validate a shell ``(k_min, k_max)`` in units of the void radius.

    Returns
    -------
    tuple of float
        ``(k_min, k_max)`` with ``0 <= k_min < k_max``.
    """
    k_min, k_max = (float(k) for k in radius_range)
    if not 0 <= k_min < k_max:
        raise ValueError(
            f"radius_range must satisfy 0 <= k_min < k_max, "
            f"got ({k_min}, {k_max})."
        )
    return k_min, k_max


def mean_velocity_within_radius_range(
    v_xyz, index, dist, radius, radius_range
):
    """Mean velocity of the tracers in ``(k_min * R, k_max * R]`` of each void.

    The neighbours given (``index``, ``dist``) must reach ``k_max * R`` for
    every void; this function does not search.

    Parameters
    ----------
    v_xyz : numpy.ndarray, shape (n_tracers, 3)
        Velocities of the tracers of the box.
    index : sequence of numpy.ndarray
        Indices (into ``v_xyz``) of the neighbours of each void.
    dist : sequence of numpy.ndarray
        Distance of each of those neighbours to the void center.
    radius : array_like, shape (n_voids,)
        Radius of each void.
    radius_range : tuple of float
        ``(k_min, k_max)``, the shell in units of the radius.

    Returns
    -------
    numpy.ndarray, shape (n_voids, 3)
        Mean velocity of each void. NaN when the radius is NaN or the shell
        has no tracers.
    """
    k_min, k_max = radius_range
    radius = np.asarray(radius, dtype=float)
    velocity = np.full((len(radius), 3), np.nan)
    for i, (idx, d, r) in enumerate(zip(index, dist, radius)):
        d = np.asarray(d)
        in_shell = (d > k_min * r) & (d <= k_max * r)
        if in_shell.any():
            velocity[i] = v_xyz[np.asarray(idx)[in_shell]].mean(axis=0)
    return velocity
