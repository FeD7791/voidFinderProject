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

"""Voronoi geometry: each void as the convex hull of the Voronoi cells of
its tracers.

The Voronoi tessellation is computed per void, not for the whole box: on
the void tracers plus their neighbours up to the farthest void tracer and a
margin (``buffer_separations`` mean tracer separations), with positions
relative to the center (minimum image). The margin keeps the void tracers
inside that local set, so their cells close as in the full tessellation; a
void with an open cell (margin too small) gets no geometry and a warning.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import warnings

import attrs

import numpy as np

from scipy.spatial import Voronoi


from ...strategy_abc import StrategyABC
from ....voids.counters import counters
from ....voids.properties import Geometry
from ....voids.properties.geometry.mesh import convex_hull_mesh

# =============================================================================
# METHODS
# =============================================================================


def voronoi_hull_geometry(voids, batches=1, buffer_separations=3):
    """Vertices and faces of the Voronoi hull of each void.

    Parameters
    ----------
    voids : VoidsABC
        Sample with a ``tracers`` property (one index array per void).
    batches : int, default 1
        Number of batches (per catalogue, for an ensemble).
    buffer_separations : float, default 3
        Margin beyond the farthest void tracer, in mean tracer separations
        ``voids.mean_density ** (-1/3)``.

    Returns
    -------
    vertices, faces : list of numpy.ndarray
        One ``(k, 3)`` float32 and one ``(m, 3)`` int32 array per void,
        relative to its center; empty for voids without tracers or with an
        open cell.
    """
    buffer = buffer_separations * voids.mean_density ** (-1 / 3)
    vertices, faces = [], []
    for batch in voids.batches(batches):
        for mesh in _batch_hulls(batch, buffer):
            vertices.append(mesh[0])
            faces.append(mesh[1])
        del batch
    _warn_open_cells(sum(len(f) == 0 for f in faces), len(faces))
    return vertices, faces


def _batch_hulls(batch, buffer):
    """(vertices, faces) of every void of one batch."""
    members = batch.properties_.tracers.tracers
    reach = _farthest_member(batch, members) + buffer
    counts = _local_neighbours(batch, reach)
    return [
        void_hull(m, index, xyz)
        for m, index, xyz in zip(members, counts.index, counts.xyz)
    ]


def _farthest_member(batch, members):
    """Distance from each center to its farthest tracer (0 if none)."""
    xyz = batch.box.xyz_
    size = batch.box.size
    centers = np.asarray(batch.centers_)
    farthest = np.zeros(len(members))
    for i, (m, center) in enumerate(zip(members, centers)):
        if len(m):
            delta = xyz[np.asarray(m, dtype=np.intp)] - center
            delta -= size * np.round(delta / size)
            farthest[i] = np.linalg.norm(delta, axis=1).max()
    return farthest


def _local_neighbours(batch, reach):
    """Tracers within ``reach`` (one distance per void) of each center,
    with positions relative to the center (minimum image)."""
    counter = counters.select_counter("kdtree_point_bubble")(
        tracers=batch.box, centers=np.asarray(batch.centers_)
    )
    return counter.get_counts(
        max_rad=reach, min_image_conv=True, radial=True, filter_unique=True
    )


def void_hull(members, index, xyz):
    """Convex hull of the Voronoi cells of the void tracers.

    Parameters
    ----------
    members : array_like
        Indices (in the box) of the void tracers.
    index : numpy.ndarray
        Indices (in the box) of the local tracers, which include them.
    xyz : numpy.ndarray, shape (n, 3)
        Positions of the local tracers relative to the center.

    Returns
    -------
    vertices, faces : numpy.ndarray
        Empty ``(0, 3)`` arrays when there are no void tracers or one of
        their cells is open.
    """
    cells = _member_cells(np.asarray(members), index, xyz)
    if cells is None:
        return np.empty((0, 3), np.float32), np.empty((0, 3), np.int32)
    vertices, faces = convex_hull_mesh(np.vstack(cells))
    return vertices.astype(np.float32), faces.astype(np.int32)


def _member_cells(members, index, xyz):
    """Vertices of the Voronoi cell of each void tracer, or None if there
    are no void tracers or a cell is open."""
    if len(members) == 0:
        return None
    rows = np.flatnonzero(np.isin(index, members))
    tessellation = Voronoi(xyz)
    regions = [
        tessellation.regions[tessellation.point_region[r]] for r in rows
    ]
    if any(len(region) == 0 or -1 in region for region in regions):
        return None
    return [tessellation.vertices[region] for region in regions]


def _warn_open_cells(n_without, n_voids):
    """Warn about the voids left without a geometry."""
    if n_without:
        warnings.warn(
            f"{n_without} of {n_voids} voids have no Voronoi geometry (no "
            "tracers, or an open cell: increase buffer_separations).",
            stacklevel=3,
        )


# =============================================================================
# STRATEGY
# =============================================================================


@attrs.define
class VoronoiHullGeometry(StrategyABC):
    """Geometry: convex hull of the Voronoi cells of the tracers of each
    void. Uses ``voids.properties_.tracers``.

    Parameters
    ----------
    buffer_separations : float, default 3
        Margin beyond the farthest void tracer, in mean tracer separations.
    """

    buffer_separations: float = attrs.field(default=3.0, converter=float)

    def compute(self, voids, batches):
        vertices, faces = voronoi_hull_geometry(
            voids, batches, self.buffer_separations
        )
        return Geometry(vertices=vertices, faces=faces)
