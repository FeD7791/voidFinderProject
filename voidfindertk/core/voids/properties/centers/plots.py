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

import attrs

import matplotlib.pyplot as plt

import numpy as np


from ..plot import voids_in_slab
from .....utils import format_outputs


# =============================================================================
# PLOTTER
# =============================================================================


@attrs.define
class CentersPlotter:
    """Plots of a ``Centers`` property (``centers.plot``)."""

    _centers: object = attrs.field()

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def slice(self, z_range, ax=None, **scatter_kws):
        """Centers of the voids in the slab ``z_range``, in (x, y).

        Only the centers with ``z_range[0] <= z < z_range[1]`` are drawn
        (the same voids as the other slab plots).

        Parameters
        ----------
        z_range : tuple of float
            The slab, e.g. ``(100, 110)``.
        ax : matplotlib.axes.Axes, optional
            Default: the current axes.
        **scatter_kws
            Passed to ``ax.scatter`` (default marker: ``"x"``).

        Returns
        -------
        matplotlib.axes.Axes
        """
        ax = plt.gca() if ax is None else ax
        scatter_kws.setdefault("marker", "x")
        xy = slab_centers(self._centers, z_range)
        ax.scatter(xy[:, 0], xy[:, 1], **scatter_kws)
        return ax


# =============================================================================
# UTILS
# =============================================================================


def slab_centers(centers, z_range):
    """(x, y) of the centers in the slab, shape (n, 2)."""
    centers = np.asarray(centers)
    return centers[voids_in_slab(centers, z_range), :2]
