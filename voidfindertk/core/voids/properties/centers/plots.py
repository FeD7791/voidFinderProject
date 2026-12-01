#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.
# =============================================================================
# =============================================================================
# DOCS
# =============================================================================

"""Plots of the centers of the voids."""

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
def slice(centers, min, max, ax=None, direction="z", **scatter_kws):
    """Centers of the voids in a slab, in the axes of its plane.

    Only the centers in the slab are drawn (the same voids as the other
    slab plots).

    Parameters
    ----------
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
    **scatter_kws
        Passed to ``ax.scatter`` (default marker: ``"x"``).

    Returns
    -------
    matplotlib.axes.Axes
    """
    ax = plt.gca() if ax is None else ax
    scatter_kws.setdefault("marker", "x")
    xy = slab_centers(centers, min, max, plot_utils.slab_frame(direction))
    ax.scatter(xy[:, 0], xy[:, 1], **scatter_kws)
    return ax


# =============================================================================
# UTILS
# =============================================================================


def slab_centers(centers, min, max, frame):
    """Centers in the slab, in the axes ``(u, w)`` of ``frame``,
    shape (n, 2)."""
    centers = np.asarray(centers)
    return centers[voids_in_slab(centers, min, max, frame)] @ frame[:2].T
