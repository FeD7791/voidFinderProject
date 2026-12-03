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

"""Tests for voidfindertk.core.frameworks.strategies.geometry._sphere."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.frameworks.strategies import geometry
from voidfindertk.core.frameworks.strategies.geometry import _sphere
from voidfindertk.core.voids.properties.geometry import Geometry

# =============================================================================
# TESTS
# =============================================================================


def test_exported():
    assert geometry.sphere is _sphere.sphere


@pytest.mark.parametrize("n_points", [4, 50, 200])
def test_fibonacci_sphere_points_on_unit_sphere(n_points):
    points = _sphere.fibonacci_sphere(n_points)
    assert points.shape == (n_points, 3)
    np.testing.assert_allclose(np.linalg.norm(points, axis=1), 1.0)
    # z = cos(polar) evenly spread in (-1, 1)
    expected_z = 1 - 2 * (np.arange(n_points) + 0.5) / n_points
    np.testing.assert_allclose(points[:, 2], expected_z)


def test_fibonacci_sphere_is_balanced():
    points = _sphere.fibonacci_sphere(1000)
    np.testing.assert_allclose(points.mean(axis=0), 0.0, atol=1e-2)


def test_sphere_geometry_shapes_and_types():
    radius = np.array([1.0, np.nan, 3.0])
    vertices, faces = _sphere.sphere_geometry(radius, n_points=60)
    assert len(vertices) == len(faces) == 3
    assert vertices[0].shape == (60, 3) and vertices[0].dtype == np.float32
    assert faces[0].dtype == np.int32 and faces[0].shape[1] == 3
    # no geometry for a NaN radius
    assert vertices[1].shape == (0, 3) and faces[1].shape == (0, 3)
    # every sphere shares the faces array
    assert faces[0] is faces[2]
    np.testing.assert_allclose(np.linalg.norm(vertices[2], axis=1), 3.0)
    np.testing.assert_allclose(vertices[2], 3 * vertices[0], rtol=1e-6)


def test_sphere_geometry_euler_characteristic():
    vertices, faces = _sphere.sphere_geometry([2.0], n_points=100)
    # a closed triangulated convex polyhedron: F = 2 V - 4
    assert len(faces[0]) == 2 * len(vertices[0]) - 4


@pytest.mark.parametrize("n_points, fraction", [(200, 0.9704), (1000, 0.994)])
def test_sphere_volume_fraction(small_voids_carved_radius, n_points, fraction):
    radius = np.asarray(small_voids_carved_radius.properties_.radius)
    geom = _sphere.sphere(small_voids_carved_radius, n_points=n_points)
    assert isinstance(geom, Geometry)
    np.testing.assert_allclose(
        geom.volume(), fraction * 4 / 3 * np.pi * radius**3, rtol=2e-3
    )


def test_sphere_nan_radius(small_voids, with_radius):
    radius = np.asarray(small_voids.extra_.radius).copy()
    radius[[1, 4]] = np.nan
    geom = _sphere.sphere(with_radius(small_voids, radius), batches=3)
    volume = geom.volume()
    assert np.isnan(volume[[1, 4]]).all()
    assert np.isfinite(np.delete(volume, [1, 4])).all()


def test_sphere_ignores_other_settings(small_voids_carved_radius):
    a = _sphere.sphere(small_voids_carved_radius, n_points=30, r_max=4)
    b = _sphere.sphere(small_voids_carved_radius, n_points=30)
    for x, y in zip(a.vertices, b.vertices):
        np.testing.assert_array_equal(x, y)
