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

import attrs

import matplotlib.pyplot as plt

import numpy as np


from ..plot import voids_in_slab
from .....utils import format_outputs


# =============================================================================
# PLOTTER
# =============================================================================


@attrs.define
class TracersPlotter:
    """Plots of a ``Tracers`` property (``tracers.plot``)."""

    _tracers: object = attrs.field()

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def slice(self, centers, box, z_range, ax=None, **scatter_kws):
        """Tracers of the voids in the slab ``z_range``, in (x, y).

        Only the tracers of the voids whose center lies in the slab are
        drawn (the same voids as the other slab plots), and of those only
        the tracers with ``z_range[0] <= z < z_range[1]``.

        Parameters
        ----------
        centers : array_like, shape (n_voids, 3)
            Centers of the voids (``voids.centers_``).
        box : Box
            Box the tracer indices refer to (``voids.box``).
        z_range : tuple of float
            The slab, e.g. ``(100, 110)``.
        ax : matplotlib.axes.Axes, optional
            Default: the current axes.
        **scatter_kws
            Passed to ``ax.scatter`` (default: ``s=1``).

        Returns
        -------
        matplotlib.axes.Axes
        """
        ax = plt.gca() if ax is None else ax
        scatter_kws.setdefault("s", 1)
        xy = slab_tracers(self._tracers, centers, box.xyz_, z_range)
        ax.scatter(xy[:, 0], xy[:, 1], **scatter_kws)
        return ax


# =============================================================================
# UTILS
# =============================================================================


def slab_tracers(tracers, centers, xyz, z_range):
    """(x, y) of the tracers of the voids in the slab that lie in it.

    Parameters
    ----------
    tracers : Tracers
        Index arrays, one per void, into ``xyz``.
    centers : array_like, shape (n_voids, 3)
    xyz : numpy.ndarray, shape (n_tracers, 3)
        Positions of the tracers of the box.
    z_range : tuple of float

    Returns
    -------
    numpy.ndarray, shape (n, 2)
    """
    rows = [tracers.tracers[i] for i in voids_in_slab(centers, z_range)]
    index = np.concatenate(rows).astype(np.intp) if rows else []
    points = xyz[index]
    in_slab = (points[:, 2] >= z_range[0]) & (points[:, 2] < z_range[1])
    return points[in_slab, :2]
