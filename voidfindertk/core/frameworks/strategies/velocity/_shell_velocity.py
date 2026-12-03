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

The strategy is :func:`shell_velocity`, with the signature shared by
every strategy: ``shell_velocity(voids, batches=1, **kwargs)``;
settings it does not use are accepted in ``kwargs`` and ignored.

Usage::

    from voidfindertk.core.frameworks.strategies.velocity import (
        _shell_velocity,
    )

    velocity = _shell_velocity.shell_velocity(
        voids, batches=5, radius_range=(0.8, 1.2)
    )
"""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np


from ....voids.properties import Velocity

# =============================================================================
# STRATEGY
# =============================================================================


def shell_velocity(voids, batches=1, *, radius_range=(0.8, 1.2), **kwargs):
    """Velocity: mean velocity of the tracers in a shell around each void.

    Velocity: mean velocity of the tracers in the shell ``(k_min * R, k_max *
    R]`` around each void (NaN if the radius is NaN or the shell is empty).
    Uses ``voids.properties_.radius``; needs tracer velocities in the boxes.

    Parameters
    ----------
    voids : VoidsABC
        ``VoidsSingle`` or ``VoidsEnsemble``.
    batches : int, default 1
        Number of batches for the pair search (per catalogue, for an
        ensemble).
    radius_range : tuple of float, default (0.8, 1.2)
        ``(k_min, k_max)``, the shell in units of the radius.
    **kwargs
        Other settings, not used by this strategy: they are accepted and
        ignored, so every strategy can be called with the same settings.

    Returns
    -------
    Velocity
    """
    index = np.where(np.asarray(voids.properties_.radius) > 0)[0]

    found = mean_shell_velocity(
        voids.filter_by_index(index),
        batches,
        r_min=radius_range[0],
        r_max=radius_range[1],
    )
    velocity = np.full((len(voids), 3), np.nan)
    velocity[index] = np.vstack(found)
    return Velocity(velocity=velocity)


# =============================================================================
# METHODS
# =============================================================================


def mean_shell_velocity(voids, batches, r_min, r_max):
    """Mean velocity of the tracers in the shell of each void.

    Mean velocity of the tracers in the shell ``(r_min R, r_max R]`` of each
    void, one ``(3,)`` array per void.

    All the voids must have a valid radius.
    """
    velocity = []
    for batch in voids.batches(batches):
        counts = batch.nn_search(
            r_min=r_min,
            r_max=r_max,
            search_type="scaled_radius",
            nn_search_method="grispy_shell",
        )
        v_xyz = batch.box.v_xyz_
        velocity = velocity + [
            np.mean(v_xyz[idx], axis=0) for idx in counts.index
        ]
    return velocity
