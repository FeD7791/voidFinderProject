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

"""Spherical geometry: each void as a sphere of its radius.

The sphere is given, like any geometry, by points on its surface: a convex
polyhedron with ``n_points`` vertices inscribed in it. It is an
approximation that improves with more points; its volume is smaller than
the sphere's (about 97 % with the default 200 points, 99.4 % with 1000).

The strategy is :func:`sphere`, with the signature shared by
every strategy: ``sphere(voids, batches=1, **kwargs)``;
settings it does not use are accepted in ``kwargs`` and ignored.

Usage::

    from voidfindertk.core.frameworks.strategies.geometry import _sphere

    geometry = _sphere.sphere(voids, n_points=500)
"""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np


from ....voids.properties import Geometry
from ....voids.properties.geometry.mesh import convex_hull_mesh

# =============================================================================
# STRATEGY
# =============================================================================


def sphere(voids, batches=1, *, n_points=200, **kwargs):
    """Geometry: the sphere of the radius of each void.

    Geometry: the sphere of the radius of each void, given by ``n_points`` on
    its surface (an approximation: about 97 % of the volume with 200 points).
    Uses ``voids.properties_.radius``.

    Parameters
    ----------
    voids : VoidsABC
        ``VoidsSingle`` or ``VoidsEnsemble``.
    batches : int, default 1
        Not used (no pair search); kept for the common signature.
    n_points : int, default 200
        Points on the surface of each sphere.
    **kwargs
        Other settings, not used by this strategy: they are accepted and
        ignored, so every strategy can be called with the same settings.

    Returns
    -------
    Geometry
    """
    vertices, faces = sphere_geometry(voids.properties_.radius, n_points)
    return Geometry(vertices=vertices, faces=faces)


# =============================================================================
# METHODS
# =============================================================================


def fibonacci_sphere(n_points):
    """``n_points`` nearly evenly spread points on the unit sphere."""
    i = np.arange(n_points) + 0.5
    polar = np.arccos(1 - 2 * i / n_points)
    azimuth = np.pi * (1 + np.sqrt(5)) * i
    return np.column_stack(
        [
            np.cos(azimuth) * np.sin(polar),
            np.sin(azimuth) * np.sin(polar),
            np.cos(polar),
        ]
    )


def sphere_geometry(radius, n_points=200):
    """Vertices and faces of the sphere of each radius.

    Parameters
    ----------
    radius : array_like, shape (n_voids,)
        Radius of each void. NaN gives no geometry (empty arrays).
    n_points : int, default 200
        Points on the surface of each sphere.

    Returns
    -------
    vertices, faces : list of numpy.ndarray
        One ``(n_points, 3)`` float32 and one ``(m, 3)`` int32 array
        per void. Every sphere shares the same faces (one array in memory).
    """
    unit, faces = convex_hull_mesh(fibonacci_sphere(n_points))
    unit, faces = unit.astype(np.float32), faces.astype(np.int32)
    no_vertices = np.empty((0, 3), np.float32)
    no_faces = np.empty((0, 3), np.int32)
    vertices = [
        unit * np.float32(r) if np.isfinite(r) else no_vertices for r in radius
    ]
    face_rows = [faces if np.isfinite(r) else no_faces for r in radius]
    return vertices, face_rows
