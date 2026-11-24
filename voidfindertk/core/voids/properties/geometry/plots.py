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

"""Plots of the geometry of the voids."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

import numpy as np


from . import mesh
from ..plot import voids_in_slab
from .....utils import format_outputs


# =============================================================================
# PLOTTER
# =============================================================================


@attrs.define
class GeometryPlotter:
    """Plots of a ``Geometry`` (``geometry.plot``)."""

    _geometry: object = attrs.field()

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def slice(self, centers, z_range, box_size, ax=None, **polygon_kws):
        """Section of the voids by the plane in the middle of a slab.

        The plane is ``z = (z_range[0] + z_range[1]) / 2`` and spans the
        whole box in x and y. Only the voids whose center lies in the slab
        ``z_range[0] <= z < z_range[1]`` are drawn. Sections that cross the
        edge of the (periodic) box are drawn on both sides; the axes are
        limited to the box.

        Parameters
        ----------
        centers : numpy.ndarray, shape (n_voids, 3)
            Centers of the voids (``voids.centers_``).
        z_range : tuple of float
            The slab, e.g. ``(100, 110)``.
        box_size : float
            Side of the box (``voids.box.size``).
        ax : matplotlib.axes.Axes, optional
            Default: the current axes.
        **polygon_kws
            Passed to ``matplotlib.patches.Polygon`` (default: filled,
            ``alpha=0.2``).

        Returns
        -------
        matplotlib.axes.Axes
        """
        ax = plt.gca() if ax is None else ax
        polygon_kws.setdefault("fill", True)
        polygon_kws.setdefault("alpha", 0.2)
        for section in slab_sections(self._geometry, centers, z_range):
            for image in periodic_images(section, box_size):
                ax.add_patch(Polygon(image, closed=True, **polygon_kws))
        ax.set_xlim(0, box_size)
        ax.set_ylim(0, box_size)
        return ax


# =============================================================================
# SECTIONS
# =============================================================================


def slab_sections(geometry, centers, z_range):
    """Sections, in box coordinates, of the voids in the slab by its middle
    plane (one ``(k, 2)`` polygon per void that the plane cuts)."""
    z_plane = (z_range[0] + z_range[1]) / 2
    sections = []
    for i in voids_in_slab(centers, z_range):
        center = np.asarray(centers[i], dtype=float)
        section = mesh.mesh_slice(
            geometry.vertices[i], geometry.faces[i], z_plane - center[2]
        )
        if len(section):
            sections.append(section + center[:2])
    return sections


def periodic_images(polygon, box_size):
    """The polygon and its copies shifted by the box size on the sides
    where it leaves ``[0, box_size)`` (up to 4 polygons)."""
    shifts_x = _shifts(polygon[:, 0], box_size)
    shifts_y = _shifts(polygon[:, 1], box_size)
    return [polygon + [dx, dy] for dx in shifts_x for dy in shifts_y]


def _shifts(values, box_size):
    """0, plus the shift that brings back the part outside the box."""
    shifts = [0.0]
    if values.min() < 0:
        shifts.append(box_size)
    if values.max() >= box_size:
        shifts.append(-box_size)
    return shifts
