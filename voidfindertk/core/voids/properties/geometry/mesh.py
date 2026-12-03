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

"""Computations on the closed triangle mesh of one void.

A mesh is ``(vertices, faces)``: ``vertices`` of shape ``(k, 3)`` and
``faces`` of shape ``(m, 3)``, each row the indices of a triangle oriented
outwards (counter-clockwise seen from outside). Volume and principal axes
hold for any closed mesh; ``contains`` and ``random_points`` assume it is
convex.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

from scipy.spatial import ConvexHull

# =============================================================================
# BUILD
# =============================================================================


def convex_hull_mesh(points):
    """Mesh of the convex hull of ``points`` (at least 4, not coplanar).

    Returns
    -------
    vertices : numpy.ndarray, shape (k, 3)
        The points on the hull.
    faces : numpy.ndarray of int, shape (m, 3)
        Triangles indexing ``vertices``, oriented outwards.
    """
    points = np.asarray(points)
    hull = ConvexHull(points)
    new_index = np.full(len(points), -1)
    new_index[hull.vertices] = np.arange(len(hull.vertices))
    vertices = points[hull.vertices]
    faces = new_index[hull.simplices]
    return vertices, orient_outwards(vertices, faces)


def orient_outwards(vertices, faces):
    """Faces of a convex mesh reordered so their normals point outwards."""
    a, b, c = (vertices[faces[:, i]] for i in range(3))
    normals = np.cross(b - a, c - a)
    inwards = np.einsum("ij,ij->i", normals, a - vertices.mean(axis=0)) < 0
    faces = faces.copy()
    faces[inwards] = faces[inwards][:, [0, 2, 1]]
    return faces


# =============================================================================
# MEASURES
# =============================================================================


def tetrahedra(vertices, faces, apex=None):
    """Tetrahedra from ``apex`` (default: the origin) to every face.

    Returns
    -------
    a, b, c : numpy.ndarray, shape (m, 3)
        Face corners, relative to the apex.
    volumes : numpy.ndarray, shape (m,)
        Signed volume of each tetrahedron; they add up to the mesh volume.
    """
    apex = np.zeros(3) if apex is None else apex
    a, b, c = (vertices[faces[:, i]].astype(float) - apex for i in range(3))
    volumes = np.einsum("ij,ij->i", a, np.cross(b, c)) / 6
    return a, b, c, volumes


def mesh_volume(vertices, faces):
    """Volume enclosed by the mesh."""
    return tetrahedra(vertices, faces)[3].sum()


def principal_axes(vertices, faces):
    """Semi-axes and directions of the equivalent ellipsoid of the mesh.

    Semi-axes and directions of the ellipsoid with the same second moments as
    the solid enclosed by the mesh (exact, no sampling).

    Returns
    -------
    lengths : numpy.ndarray, shape (3,)
        Semi-axes, largest first.
    directions : numpy.ndarray, shape (3, 3)
        Unit vector of each axis, one per row.
    """
    a, b, c, volumes = tetrahedra(vertices, faces)
    total = a + b + c
    volume = volumes.sum()
    centroid = (volumes[:, None] * total).sum(axis=0) / (4 * volume)
    # Second moment of a tetrahedron (0, a, b, c):
    # V / 20 * (a a^T + b b^T + c c^T + s s^T), with s = a + b + c.
    outer = sum(
        np.einsum("i,ij,ik->jk", volumes, p, p) for p in (a, b, c, total)
    )
    covariance = outer / (20 * volume) - np.outer(centroid, centroid)
    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    order = np.argsort(eigenvalues)[::-1]
    # A uniform ellipsoid of semi-axis L has variance L^2 / 5 along it.
    return np.sqrt(5 * eigenvalues[order]), eigenvectors[:, order].T


# =============================================================================
# CONVEX MESHES
# =============================================================================


def face_planes(vertices, faces):
    """Outward unit normal and offset of each face: inside is n . x <= d."""
    a, b, c = (vertices[faces[:, i]].astype(float) for i in range(3))
    normals = np.cross(b - a, c - a)
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    return normals, np.einsum("ij,ij->i", normals, a)


def convex_contains(vertices, faces, points, tolerance=1e-9):
    """Whether each point is inside the convex mesh, shape (n,).

    Builds an (n_points, n_faces) matrix: fine for the points around one
    void, chunk the points for very large sets.
    """
    normals, offsets = face_planes(vertices, faces)
    inside = np.asarray(points) @ normals.T <= offsets + tolerance
    return np.all(inside, axis=1)


def random_points(vertices, faces, n, rng):
    """``n`` points uniformly distributed inside the convex mesh.

    The mesh is split in tetrahedra from its centroid; a tetrahedron is
    chosen with probability proportional to its volume and a point is drawn
    uniformly inside it (no rejection).
    """
    apex = vertices.mean(axis=0)
    a, b, c, volumes = tetrahedra(vertices, faces, apex=apex)
    chosen = rng.choice(len(volumes), size=n, p=volumes / volumes.sum())
    weights = rng.dirichlet(np.ones(4), size=n)[:, 1:]  # weight of a, b, c
    corners = np.stack([a[chosen], b[chosen], c[chosen]], axis=1)
    return apex + np.einsum("nk,nkj->nj", weights, corners)


def mesh_slice(vertices, faces, height):
    """Section of the convex mesh by the plane ``z = height``.

    Returns
    -------
    numpy.ndarray, shape (k, 2)
        ``(x, y)`` corners of the section polygon, in order around it;
        ``(0, 2)`` when the plane does not cut the mesh.
    """
    crossings = _edge_crossings(vertices, _unique_edges(faces), height)
    if len(crossings) < 3:
        return np.empty((0, 2))
    return _order_around_centroid(crossings)


def _unique_edges(faces):
    """Edges of the triangles, each once, shape (n_edges, 2)."""
    edges = np.concatenate(
        [faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]
    )
    return np.unique(np.sort(edges, axis=1), axis=0)


def _edge_crossings(vertices, edges, height):
    """``(x, y)`` points where the edges cross the plane ``z = height``."""
    start = vertices[edges[:, 0]].astype(float)
    end = vertices[edges[:, 1]].astype(float)
    below = start[:, 2] - height
    above = end[:, 2] - height
    crosses = (below * above <= 0) & (below != above)
    t = below[crosses] / (below[crosses] - above[crosses])
    points = start[crosses] + t[:, None] * (end[crosses] - start[crosses])
    return np.unique(np.round(points[:, :2], 10), axis=0)


def _order_around_centroid(points):
    """Points of a convex polygon ordered by angle around their centroid."""
    center = points.mean(axis=0)
    angles = np.arctan2(points[:, 1] - center[1], points[:, 0] - center[0])
    return points[np.argsort(angles)]
