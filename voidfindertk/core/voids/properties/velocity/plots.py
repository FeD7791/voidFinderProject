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

"""Plots of the velocity of the voids."""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib.pyplot as plt

import numpy as np


from ..plot import voids_in_slab
from .....utils import plot_utils

# =============================================================================
# PLOTS
# =============================================================================


@plot_utils.paper_style()
@plot_utils.slab_axes
def slice(velocity, centers, min, max, ax=None, direction="z", **quiver_kws):
    """Velocities of the voids in a slab, projected on its plane.

    One arrow per void whose center lies in the slab (the same voids as
    the other slab plots), from its center, with the components of its
    velocity along the axes of the plane. Voids without a velocity (NaN)
    are left out.

    Parameters
    ----------
    velocity : Velocity
        Velocities of the voids (``voids.properties_.velocity``).
    centers : array_like, shape (n_voids, 3)
        Centers of the voids (``voids.centers_``).
    min, max : float
        The slab, ``min <= p . n < max``, with ``n`` the unit vector of
        ``direction`` (for ``"z"``, ``min <= z < max``).
    ax : matplotlib.axes.Axes, optional
        Default: the current axes.
    direction : {"x", "y", "z"} or array_like, shape (3,), default "z"
        Normal of the slab. The plot axes are the other two coordinates
        (``"z"`` -> x, y; ``"x"`` -> y, z; ``"y"`` -> z, x) or, for any
        other vector, the axes of ``plot_utils.slab_frame``.
    **quiver_kws
        Passed to ``ax.quiver`` (default: ``angles="xy"``). The velocities
        and the positions have different units: use ``scale`` (and
        ``scale_units``) to set the length of the arrows.

    Returns
    -------
    matplotlib.axes.Axes
    """
    ax = plt.gca() if ax is None else ax
    quiver_kws.setdefault("angles", "xy")
    frame = plot_utils.slab_frame(direction)
    xy, uv = slab_velocities(velocity, centers, min, max, frame)
    ax.quiver(xy[:, 0], xy[:, 1], uv[:, 0], uv[:, 1], **quiver_kws)
    return ax


# =============================================================================
# UTILS
# =============================================================================


def slab_velocities(velocity, centers, min, max, frame):
    """Centers and projected velocities of the voids in the slab.

    Centers and projected velocities of the voids in the slab (with a
    velocity), in the axes ``(u, w)`` of ``frame``: two (n, 2) arrays.
    """
    index = voids_in_slab(centers, min, max, frame)
    xy = np.asarray(centers)[index] @ frame[:2].T
    uv = np.asarray(velocity.velocity)[index] @ frame[:2].T
    available = np.all(np.isfinite(uv), axis=1)
    return xy[available], uv[available]
