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

"""Tests for voidfindertk.core.frameworks.strategies.geometry._voronoi_hull."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

import pytest

from scipy.spatial import ConvexHull

from voidfindertk.core.frameworks.strategies import geometry
from voidfindertk.core.frameworks.strategies.geometry import _voronoi_hull
from voidfindertk.core.frameworks.strategies.radius import integrated_delta
from voidfindertk.core.frameworks.strategies.tracers import radius_tracers
from voidfindertk.core.voids.properties import (
    GlobalProperties,
    Radius,
    Tracers,
)
from voidfindertk.core.voids.properties.geometry import Geometry

# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture(scope="module")
def sample(small_voids):
    """Small sample with integrated-delta radius and its tracers."""
    props = GlobalProperties()
    props.radius = Radius(
        radius=np.asarray(integrated_delta(small_voids, r_max=24))
    )
    out = attrs.evolve(small_voids, properties_=props)
    props.tracers = radius_tracers(out)
    return out


def _grid(n=5):
    """Regular cubic grid of n^3 points with spacing 1, centred on 0."""
    axis = np.arange(n) - (n - 1) / 2
    return np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), -1).reshape(
        -1, 3
    )


# =============================================================================
# METHODS
# =============================================================================


def test_exported():
    assert geometry.voronoi_hull is _voronoi_hull.voronoi_hull


def test_member_cells_of_a_grid_are_unit_cubes():
    xyz = _grid(5)
    index = np.arange(len(xyz)) + 100
    center = np.flatnonzero(np.all(xyz == 0, axis=1))
    cells = _voronoi_hull._member_cells(index[center], index, xyz)
    assert len(cells) == 1
    np.testing.assert_allclose(np.abs(cells[0]), 0.5)
    assert len(cells[0]) == 8


def test_member_cells_open_or_empty():
    xyz = _grid(3)
    index = np.arange(len(xyz))
    corner = np.array([0])  # a corner of the grid: unbounded cell
    assert _voronoi_hull._member_cells(corner, index, xyz) is None
    assert _voronoi_hull._member_cells(np.array([]), index, xyz) is None


def test_void_hull_of_a_cube_of_cells():
    xyz = _grid(5)
    index = np.arange(len(xyz))
    inner = np.flatnonzero(np.all(np.abs(xyz) <= 1, axis=1))  # 3x3x3
    vertices, faces = _voronoi_hull.void_hull(inner, index, xyz)
    assert vertices.dtype == np.float32 and faces.dtype == np.int32
    # hull of 27 unit cells: a cube of side 3
    np.testing.assert_allclose(ConvexHull(vertices).volume, 27.0)
    np.testing.assert_allclose(np.abs(vertices).max(), 1.5)


def test_void_hull_without_members_is_empty():
    vertices, faces = _voronoi_hull.void_hull([], np.arange(8), _grid(2))
    assert vertices.shape == (0, 3) and vertices.dtype == np.float32
    assert faces.shape == (0, 3) and faces.dtype == np.int32


def test_farthest_member(sample, periodic_dist):
    members = sample.properties_.tracers.tracers
    got = _voronoi_hull._farthest_member(sample, members)
    xyz = sample.box.xyz_
    for i, (m, c) in enumerate(zip(members, sample.centers_)):
        np.testing.assert_allclose(got[i], periodic_dist(xyz[m], c).max())
    no_members = [np.empty(0, np.int64)] * len(sample)
    np.testing.assert_array_equal(
        _voronoi_hull._farthest_member(sample, no_members), 0.0
    )


def test_local_neighbours(sample, periodic_dist):
    reach = np.full(len(sample), 5.0)
    counts = _voronoi_hull._local_neighbours(sample, reach)
    xyz = sample.box.xyz_
    for i, c in enumerate(sample.centers_):
        expected = np.flatnonzero(periodic_dist(xyz, c) <= 5.0)
        np.testing.assert_array_equal(np.sort(counts.index[i]), expected)
        # positions relative to the center
        assert np.all(np.linalg.norm(counts.xyz[i], axis=1) <= 5.0 + 1e-9)


def test_warn_open_cells():
    with pytest.warns(UserWarning, match="2 of 5 voids have no Voronoi"):
        _voronoi_hull._warn_open_cells(2, 5)


def test_no_warning_without_open_cells(recwarn):
    _voronoi_hull._warn_open_cells(0, 5)
    assert len(recwarn) == 0


# =============================================================================
# STRATEGY
# =============================================================================


def test_voronoi_hull_geometry(sample):
    geom = _voronoi_hull.voronoi_hull(sample, batches=1)
    assert isinstance(geom, Geometry)
    assert len(geom) == len(sample)
    volume = geom.volume()
    radius = np.asarray(sample.properties_.radius)
    assert np.isfinite(volume).all()
    # the hull covers at least the sphere of the members, not far more
    sphere = 4 / 3 * np.pi * radius**3
    assert np.all(volume > 0.7 * sphere) and np.all(volume < 2 * sphere)


def test_voronoi_hull_independent_of_batches(sample):
    one = _voronoi_hull.voronoi_hull(sample, batches=1)
    three = _voronoi_hull.voronoi_hull(sample, batches=3, unknown=1)
    for a, b in zip(one.vertices, three.vertices):
        np.testing.assert_array_equal(a, b)


def test_voronoi_hull_open_cells_warn(sample):
    with pytest.warns(UserWarning, match="6 of 6 voids"):
        geom = _voronoi_hull.voronoi_hull(sample, buffer_separations=0.0)
    assert np.isnan(geom.volume()).all()


def test_voronoi_hull_without_tracers_warns(sample):
    props = GlobalProperties()
    props.radius = sample.properties_.radius
    props.tracers = Tracers(
        tracers=[np.empty(0, np.int64) for _ in range(len(sample))]
    )
    empty = attrs.evolve(sample, properties_=props)
    with pytest.warns(UserWarning, match="no Voronoi geometry"):
        geom = _voronoi_hull.voronoi_hull(empty)
    assert all(len(v) == 0 for v in geom.vertices)
