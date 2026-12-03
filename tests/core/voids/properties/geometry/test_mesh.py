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

"""Tests for voidfindertk.core.voids.properties.geometry.mesh."""

# =============================================================================
# IMPORTS
# =============================================================================

import itertools

import numpy as np

import pytest

from voidfindertk.core.voids.properties.geometry import mesh

# =============================================================================
# HELPERS
# =============================================================================


def box_points(half=(1.0, 1.0, 1.0)):
    return np.array(list(itertools.product(*[(-h, h) for h in half])))


@pytest.fixture
def cube():
    return mesh.convex_hull_mesh(box_points())


def polygon_area(poly):
    x, y = poly.T
    return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def outward(vertices, faces):
    a, b, c = (vertices[faces[:, i]] for i in range(3))
    normals = np.cross(b - a, c - a)
    centroid = vertices.mean(axis=0)
    return np.einsum("ij,ij->i", normals, a - centroid) > 0


# =============================================================================
# BUILD
# =============================================================================


def test_convex_hull_mesh_drops_interior_points():
    rng = np.random.default_rng(0)
    points = np.concatenate([box_points(), rng.uniform(-0.5, 0.5, (20, 3))])
    vertices, faces = mesh.convex_hull_mesh(points)
    assert vertices.shape == (8, 3)
    assert faces.shape == (12, 3)
    assert faces.min() == 0 and faces.max() == 7
    assert outward(vertices, faces).all()
    assert {tuple(v) for v in vertices} == {tuple(p) for p in box_points()}


def test_orient_outwards_fixes_flipped_faces(cube):
    vertices, faces = cube
    flipped = faces.copy()
    flipped[::2] = flipped[::2][:, [0, 2, 1]]
    assert not outward(vertices, flipped).all()
    fixed = mesh.orient_outwards(vertices, flipped)
    assert outward(vertices, fixed).all()
    # the input is not modified
    assert not outward(vertices, flipped).all()


# =============================================================================
# MEASURES
# =============================================================================


def test_tetrahedra_and_volume(cube):
    vertices, faces = cube
    a, b, c, volumes = mesh.tetrahedra(vertices, faces)
    assert a.shape == b.shape == c.shape == (12, 3)
    assert volumes.shape == (12,)
    np.testing.assert_allclose(volumes.sum(), 8.0)
    np.testing.assert_allclose(mesh.mesh_volume(vertices, faces), 8.0)


def test_volume_does_not_depend_on_apex(cube):
    vertices, faces = cube
    apex = np.array([5.0, -3.0, 2.0])
    a, _, _, volumes = mesh.tetrahedra(vertices, faces, apex=apex)
    np.testing.assert_allclose(volumes.sum(), 8.0)
    np.testing.assert_allclose(a, vertices[faces[:, 0]] - apex)


def test_volume_of_a_shifted_box():
    vertices, faces = mesh.convex_hull_mesh(box_points((3.0, 2.0, 1.0)) + 7)
    np.testing.assert_allclose(mesh.mesh_volume(vertices, faces), 48.0)


def test_principal_axes_of_a_box():
    half = np.array([3.0, 1.0, 2.0])
    vertices, faces = mesh.convex_hull_mesh(box_points(half) + [1, 2, 3])
    lengths, directions = mesh.principal_axes(vertices, faces)
    # variance of a uniform box along an axis is h^2 / 3, L = sqrt(5 var)
    np.testing.assert_allclose(lengths, np.sqrt(5 / 3) * np.array([3, 2, 1]))
    np.testing.assert_allclose(
        np.abs(directions), np.eye(3)[[0, 2, 1]], atol=1e-12
    )


def test_principal_axes_of_a_rotated_box():
    theta = np.pi / 6
    rot = np.array(
        [
            [np.cos(theta), -np.sin(theta), 0.0],
            [np.sin(theta), np.cos(theta), 0.0],
            [0.0, 0.0, 1.0],
        ]
    )
    points = box_points((4.0, 2.0, 1.0)) @ rot.T
    lengths, directions = mesh.principal_axes(*mesh.convex_hull_mesh(points))
    np.testing.assert_allclose(lengths, np.sqrt(5 / 3) * np.array([4, 2, 1]))
    np.testing.assert_allclose(
        np.abs(directions[0]), np.abs(rot[:, 0]), atol=1e-12
    )
    np.testing.assert_allclose(np.linalg.norm(directions, axis=1), 1.0)


# =============================================================================
# CONVEX MESHES
# =============================================================================


def test_face_planes(cube):
    normals, offsets = mesh.face_planes(*cube)
    np.testing.assert_allclose(np.linalg.norm(normals, axis=1), 1.0)
    np.testing.assert_allclose(offsets, 1.0)
    # every normal is a coordinate axis
    np.testing.assert_allclose(np.sort(np.abs(normals), axis=1)[:, -1], 1.0)


def test_convex_contains(cube):
    points = np.array(
        [
            [0.0, 0.0, 0.0],
            [0.99, -0.99, 0.5],
            [1.0, 1.0, 1.0],  # on the surface: within tolerance
            [1.01, 0.0, 0.0],
            [0.0, 0.0, -3.0],
        ]
    )
    out = mesh.convex_contains(*cube, points)
    np.testing.assert_array_equal(out, [True, True, True, False, False])
    strict = mesh.convex_contains(*cube, points, tolerance=-1e-6)
    assert not strict[2]


def test_random_points(cube):
    vertices, faces = cube
    pts = mesh.random_points(vertices, faces, 2000, np.random.default_rng(1))
    assert pts.shape == (2000, 3)
    assert mesh.convex_contains(vertices, faces, pts).all()
    np.testing.assert_allclose(pts.mean(axis=0), 0.0, atol=0.06)
    # uniform in the cube: variance 1/3 along each axis
    np.testing.assert_allclose(pts.var(axis=0), 1 / 3, rtol=0.1)


def test_random_points_is_deterministic(cube):
    a = mesh.random_points(*cube, 10, np.random.default_rng(5))
    b = mesh.random_points(*cube, 10, np.random.default_rng(5))
    np.testing.assert_array_equal(a, b)


def test_mesh_slice_of_a_cube(cube):
    section = mesh.mesh_slice(*cube, 0.3)
    assert section.shape[1] == 2
    np.testing.assert_allclose(np.abs(section).max(axis=1), 1.0)
    np.testing.assert_allclose(polygon_area(section), 4.0)


def test_mesh_slice_of_a_tetrahedron():
    vertices = np.array(
        [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]]
    )
    vertices, faces = mesh.convex_hull_mesh(vertices)
    section = mesh.mesh_slice(vertices, faces, 1.0)
    assert section.shape == (3, 2)
    np.testing.assert_allclose(polygon_area(section), 0.5)


def test_mesh_slice_outside(cube):
    assert mesh.mesh_slice(*cube, 5.0).shape == (0, 2)
    # touching a single vertex is not a polygon
    vertices = np.array(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0], [1, 1, 1.5]]
    )
    assert mesh.mesh_slice(*mesh.convex_hull_mesh(vertices), 0.0).shape == (
        0,
        2,
    )


def test_unique_edges(cube):
    edges = mesh._unique_edges(cube[1])
    # 12 triangles of a closed mesh: 18 edges (12 + 6 diagonals)
    assert edges.shape == (18, 2)
    assert (edges[:, 0] < edges[:, 1]).all()
    assert len({tuple(e) for e in edges}) == 18


def test_edge_crossings():
    vertices = np.array([[0.0, 0.0, -1.0], [2.0, 0.0, 1.0], [0, 0, 3.0]])
    edges = np.array([[0, 1], [1, 2], [0, 2]])
    out = mesh._edge_crossings(vertices, edges, 0.0)
    np.testing.assert_allclose(out, [[0.0, 0.0], [1.0, 0.0]])


def test_order_around_centroid():
    square = np.array([[1.0, 1.0], [-1.0, -1.0], [1.0, -1.0], [-1.0, 1.0]])
    out = mesh._order_around_centroid(square)
    angles = np.arctan2(out[:, 1], out[:, 0])
    assert (np.diff(angles) > 0).all()
    np.testing.assert_allclose(polygon_area(out), 4.0)
