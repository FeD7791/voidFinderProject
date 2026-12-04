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

"""Geometry property: the shape of each void as a closed triangle mesh."""

# =============================================================================
# IMPORTS
# =============================================================================

from functools import partial

import attrs

import numpy as np


from . import mesh
from ..properties_abc import PropertiesABC

# =============================================================================
# GEOMETRY
# =============================================================================


@attrs.define
class Geometry(PropertiesABC):
    """Shape of each void: a closed triangle mesh, relative to its center.

    Any shape is given by points on its surface: a sphere, for instance, by
    points spread over it (an approximation, finer with more points; see the
    framework strategies). The derived quantities below assume the mesh is
    convex (e.g. a convex hull).

    Parameters
    ----------
    vertices : list of numpy.ndarray
        One ``(k, 3)`` array per void: points of the surface.
    faces : list of numpy.ndarray
        One ``(m, 3)`` int array per void: triangles indexing its vertices,
        oriented outwards.

    A void without a geometry ("not available") has empty ``(0, 3)``
    arrays; its derived quantities are NaN (empty for lists).

    Plots: ``voids.plot.geometry.slice(min, max)``.
    """

    _property: list = attrs.field(alias="vertices", converter=list)
    faces: list = attrs.field(converter=list)

    @property
    def vertices(self):
        """Surface points of each void, one ``(k, 3)`` array per void."""
        return self._property

    def __repr__(self) -> str:
        """Return the string representation."""
        return super().__repr__()

    # ---- filtering (vertices and faces together) --------------------------
    def filter_by_index(self, index):
        """Return a ``Geometry`` with the vertices and faces at ``index``."""
        return Geometry(
            vertices=_take(self._property, index),
            faces=_take(self.faces, index),
        )

    def update(self, new_property):
        """Append the vertices and faces of another ``Geometry``."""
        self._property = self._property + new_property.vertices
        self.faces = self.faces + new_property.faces

    # ---- derived quantities -----------------------------------------------
    def volume(self):
        """Volume of each void, shape (n_voids,)."""
        return np.array(_per_void(mesh.mesh_volume, self, np.nan))

    def effective_radius(self):
        """Radius of the sphere with the same volume, shape (n_voids,)."""
        return np.cbrt(3 * self.volume() / (4 * np.pi))

    def axes(self):
        """Semi-axes of each void (largest first), shape (n_voids, 3).

        They are the axes of the ellipsoid with the same shape tensor
        (second moments) as the solid enclosed by the mesh, computed
        exactly (a Monte Carlo estimate with :meth:`random` converges to
        them).

        Any ellipticity is a function of the semi-axes ``a >= b >= c``
        (the size cancels out)::

            a, b, c = geometry.axes().T

            1 - c / a                                  # axis ratio
            1 - ((b**2 + c**2) / (a**2 + b**2))**0.25  # VIDE (inertia tensor)
            (a - c) / (2 * (a + b + c))                # BBKS ellipticity e
            (a - 2 * b + c) / (2 * (a + b + c))        # BBKS prolateness p

        VIDE's definition uses the eigenvalues of the inertia tensor,
        ``1 - (J_min / J_max)**(1/4)``, written here with the semi-axes. BBKS
        ``e`` and ``p`` (``p < 0`` prolate, ``p > 0`` oblate) describe the
        full shape with two numbers.
        """
        return np.array(_per_void(_axes_lengths, self, np.full(3, np.nan)))

    def axes_directions(self):
        """Unit vector of each axis, shape (n_voids, 3, 3) (one per row)."""
        return np.array(
            _per_void(_axes_directions, self, np.full((3, 3), np.nan))
        )

    def contains(self, points):
        """Which points are inside each void.

        ``points`` is one ``(n, 3)`` array per void, relative to its center
        (e.g. ``counts.xyz``). Returns one boolean array per void.
        """
        return _contains(self, points)

    def random(self, n, seed=None):
        """``n`` uniform random points inside each void.

        ``n`` uniform random points inside each void (relative to its center):
        one ``(n, 3)`` array per void.
        """
        sample = partial(
            mesh.random_points, n=n, rng=np.random.default_rng(seed)
        )
        return _per_void(sample, self, np.empty((0, 3)))


# =============================================================================
# UTILS
# =============================================================================


def empty_geometry(n_voids):
    """Geometry "not available" for ``n_voids`` voids."""
    return Geometry(
        vertices=[np.empty((0, 3), np.float32) for _ in range(n_voids)],
        faces=[np.empty((0, 3), np.int32) for _ in range(n_voids)],
    )


def _take(rows, index):
    """Rows of a per-void list at ``index`` (int or array of ints)."""
    if isinstance(index, (int, np.integer)):
        return [rows[index]]
    return [rows[i] for i in index]


def _per_void(func, geometry, empty):
    """``func(vertices, faces)`` for every void.

    ``empty`` for the voids without a geometry.
    """
    return [
        empty if len(faces) == 0 else func(vertices, faces)
        for vertices, faces in zip(geometry.vertices, geometry.faces)
    ]


def _contains(geometry, points):
    """``mesh.convex_contains`` with the points of each void.

    ``mesh.convex_contains`` with the points of each void (none are inside a
    void without a geometry).
    """
    return [
        (
            np.zeros(len(p), bool)
            if len(faces) == 0
            else mesh.convex_contains(vertices, faces, p)
        )
        for vertices, faces, p in zip(
            geometry.vertices, geometry.faces, points
        )
    ]


def _axes_lengths(vertices, faces):
    return mesh.principal_axes(vertices, faces)[0]


def _axes_directions(vertices, faces):
    return mesh.principal_axes(vertices, faces)[1]
