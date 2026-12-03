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

"""Tests for voidfindertk.core.voids.properties.geometry.geometry."""

# =============================================================================
# IMPORTS
# =============================================================================

import itertools

import numpy as np

import pytest

from voidfindertk.core.voids.properties.geometry import geometry as gmod
from voidfindertk.core.voids.properties.geometry import mesh
from voidfindertk.core.voids.properties.geometry.geometry import (
    Geometry,
    empty_geometry,
)

# =============================================================================
# FIXTURES
# =============================================================================


def box_mesh(half):
    points = np.array(list(itertools.product(*[(-h, h) for h in half])))
    return mesh.convex_hull_mesh(points)


@pytest.fixture
def geometry():
    """Void 0: cube of side 2; void 1: no geometry; void 2: 3x2x1 box."""
    v0, f0 = box_mesh((1.0, 1.0, 1.0))
    v2, f2 = box_mesh((3.0, 2.0, 1.0))
    return Geometry(
        vertices=(v0, np.empty((0, 3)), v2),
        faces=(f0, np.empty((0, 3), int), f2),
    )


# =============================================================================
# CONTAINER
# =============================================================================


def test_converts_to_lists(geometry):
    assert isinstance(geometry.vertices, list)
    assert isinstance(geometry.faces, list)
    assert geometry.vertices is geometry.property
    assert len(geometry) == 3


def test_repr(geometry):
    text = repr(geometry)
    assert text.startswith("<Geometry")
    assert "volume" in text


def test_filter_by_index_keeps_vertices_and_faces_together(geometry):
    sub = geometry.filter_by_index([2, 0])
    assert isinstance(sub, Geometry)
    assert sub.vertices[0] is geometry.vertices[2]
    assert sub.faces[1] is geometry.faces[0]
    one = geometry.filter_by_index(np.int64(1))
    assert len(one) == 1
    assert len(one.faces[0]) == 0


def test_update_concatenates(geometry):
    other = geometry.filter_by_index([0])
    geometry.update(other)
    assert len(geometry) == 4
    assert len(geometry.faces) == 4
    assert geometry.faces[3] is other.faces[0]


def test_empty_geometry():
    geo = empty_geometry(4)
    assert len(geo) == 4
    assert all(v.shape == (0, 3) for v in geo.vertices)
    assert all(f.dtype == np.int32 for f in geo.faces)
    assert np.isnan(geo.volume()).all()
    assert geo.axes().shape == (4, 3)
    assert [p.shape for p in geo.random(3)] == [(0, 3)] * 4
    assert [len(c) for c in geo.contains([np.zeros((2, 3))] * 4)] == [2] * 4


# =============================================================================
# DERIVED QUANTITIES
# =============================================================================


def test_volume_and_effective_radius(geometry):
    vol = geometry.volume()
    np.testing.assert_allclose(vol[[0, 2]], [8.0, 48.0])
    assert np.isnan(vol[1])
    radius = geometry.effective_radius()
    np.testing.assert_allclose(radius[0], np.cbrt(6.0 / np.pi))
    assert np.isnan(radius[1])


def test_axes(geometry):
    axes = geometry.axes()
    assert axes.shape == (3, 3)
    np.testing.assert_allclose(axes[0], np.sqrt(5 / 3) * np.ones(3))
    np.testing.assert_allclose(axes[2], np.sqrt(5 / 3) * np.array([3, 2, 1]))
    assert np.isnan(axes[1]).all()


def test_axes_directions(geometry):
    dirs = geometry.axes_directions()
    assert dirs.shape == (3, 3, 3)
    np.testing.assert_allclose(np.abs(dirs[2]), np.eye(3), atol=1e-12)
    assert np.isnan(dirs[1]).all()


def test_contains(geometry):
    points = [
        np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]]),
        np.array([[0.0, 0.0, 0.0]]),
        np.array([[2.5, 1.5, 0.5], [0.0, 0.0, 1.5], [0.0, 0.0, 0.0]]),
    ]
    out = geometry.contains(points)
    assert len(out) == 3
    np.testing.assert_array_equal(out[0], [True, False])
    np.testing.assert_array_equal(out[1], [False])
    assert out[1].dtype == bool
    np.testing.assert_array_equal(out[2], [True, False, True])


def test_random(geometry):
    pts = geometry.random(500, seed=3)
    assert [p.shape for p in pts] == [(500, 3), (0, 3), (500, 3)]
    inside = geometry.contains(pts)
    assert inside[0].all() and inside[2].all()
    again = geometry.random(500, seed=3)
    np.testing.assert_array_equal(pts[2], again[2])


# =============================================================================
# HELPERS
# =============================================================================


def test_take():
    rows = ["a", "b", "c"]
    assert gmod._take(rows, 1) == ["b"]
    assert gmod._take(rows, np.int32(2)) == ["c"]
    assert gmod._take(rows, np.array([2, 0])) == ["c", "a"]


def test_per_void(geometry):
    out = gmod._per_void(lambda v, f: len(f), geometry, -1)
    assert out == [12, -1, 12]


def test_axes_helpers(geometry):
    v, f = geometry.vertices[2], geometry.faces[2]
    lengths, directions = mesh.principal_axes(v, f)
    np.testing.assert_array_equal(gmod._axes_lengths(v, f), lengths)
    np.testing.assert_array_equal(gmod._axes_directions(v, f), directions)
