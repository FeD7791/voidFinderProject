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

"""Plots of the tracers of the voids."""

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
def slice(
    tracers, centers, box, min, max, ax=None, direction="z", **scatter_kws
):
    """Tracers of the voids in a slab, in the axes of its plane.

    Only the tracers of the voids whose center lies in the slab are
    drawn (the same voids as the other slab plots), and of those only
    the tracers in the slab.

    Parameters
    ----------
    tracers : Tracers
        Tracers of the voids (``voids.properties_.tracers``).
    centers : array_like, shape (n_voids, 3)
        Centers of the voids (``voids.centers_``).
    box : Box
        Box the tracer indices refer to (``voids.box``).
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
        Passed to ``ax.scatter`` (default: ``s=1``).

    Returns
    -------
    matplotlib.axes.Axes
    """
    ax = plt.gca() if ax is None else ax
    scatter_kws.setdefault("s", 1)
    frame = plot_utils.slab_frame(direction)
    xy = slab_tracers(tracers, centers, box.xyz_, min, max, frame)
    ax.scatter(xy[:, 0], xy[:, 1], **scatter_kws)
    return ax


# =============================================================================
# UTILS
# =============================================================================


def slab_tracers(tracers, centers, xyz, min, max, frame):
    """Tracers of the voids in the slab, in the ``(u, w)`` axes of ``frame``.

    Tracers of the voids in the slab that lie in it, in the axes ``(u, w)`` of
    ``frame``.

    Parameters
    ----------
    tracers : Tracers
        Index arrays, one per void, into ``xyz``.
    centers : array_like, shape (n_voids, 3)
    xyz : numpy.ndarray, shape (n_tracers, 3)
        Positions of the tracers of the box.
    min, max : float
    frame : numpy.ndarray, shape (3, 3)
        ``plot_utils.slab_frame(direction)``.

    Returns
    -------
    numpy.ndarray, shape (n, 2)
    """
    in_slab = voids_in_slab(centers, min, max, frame)
    rows = [tracers.tracers[i] for i in in_slab]
    index = np.concatenate(rows).astype(np.intp) if rows else []
    points = xyz[index]
    return points[plot_utils.in_slab(points, min, max, frame)] @ frame[:2].T
