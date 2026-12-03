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

import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

import numpy as np


from . import mesh
from ..plot import voids_in_slab
from .....utils import plot_utils

# =============================================================================
# PLOTS
# =============================================================================


@plot_utils.paper_style()
@plot_utils.slab_axes
def slice(
    geometry,
    centers,
    min,
    max,
    ax=None,
    direction="z",
    box_size=None,
    **polygon_kws,
):
    """Sections of the voids by the plane in the middle of a slab.

    The plane is ``p . n = (min + max) / 2``. Only the voids whose center
    lies in the slab are drawn. With ``box_size`` and a coordinate axis as
    ``direction``, the sections that cross the edge of the (periodic) box
    are drawn on both sides and the axes are limited to the box.

    Parameters
    ----------
    geometry : Geometry
        Shapes of the voids (``voids.properties_.geometry``).
    centers : numpy.ndarray, shape (n_voids, 3)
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
    box_size : float, optional
        Side of the box (``voids.box.size``).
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
    frame = plot_utils.slab_frame(direction)
    periodic = box_size is not None and plot_utils.is_axis_frame(frame)
    for section in slab_sections(geometry, centers, min, max, frame):
        images = periodic_images(section, box_size) if periodic else [section]
        for image in images:
            ax.add_patch(Polygon(image, closed=True, **polygon_kws))
    if periodic:
        ax.set_xlim(0, box_size)
        ax.set_ylim(0, box_size)
    else:
        ax.autoscale_view()
    return ax


# =============================================================================
# SECTIONS
# =============================================================================


def slab_sections(geometry, centers, min, max, frame):
    """Sections of the voids in the slab by its middle plane.

    Sections, in the axes ``(u, w)`` of ``frame`` (box coordinates), of the
    voids in the slab by its middle plane (one ``(k, 2)`` polygon per void that
    the plane cuts).
    """
    s_plane = (min + max) / 2
    sections = []
    for i in voids_in_slab(centers, min, max, frame):
        center = np.asarray(centers[i], dtype=float)
        # rotate the mesh so that the normal of the slab is its z axis
        section = mesh.mesh_slice(
            np.asarray(geometry.vertices[i]) @ frame.T,
            geometry.faces[i],
            s_plane - center @ frame[2],
        )
        if len(section):
            sections.append(section + center @ frame[:2].T)
    return sections


def periodic_images(polygon, box_size):
    """The polygon and its periodic copies inside the box.

    The polygon and its copies shifted by the box size on the sides where it
    leaves ``[0, box_size)`` (up to 4 polygons).
    """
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
