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

"""Tests for voidfindertk.core.voids.properties.geometry.plots."""

# =============================================================================
# IMPORTS
# =============================================================================

import itertools

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.voids.properties.geometry import mesh, plots
from voidfindertk.core.voids.properties.geometry.geometry import Geometry
from voidfindertk.utils.plot_utils import slab_frame

# =============================================================================
# HELPERS
# =============================================================================


def cube_mesh(half=1.0):
    points = np.array(list(itertools.product((-half, half), repeat=3)))
    return mesh.convex_hull_mesh(points)


def polygon_area(poly):
    x, y = poly.T
    return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


@pytest.fixture
def geometry():
    v, f = cube_mesh(1.0)
    return Geometry(vertices=[v, v, v], faces=[f, f, f])


@pytest.fixture
def centers():
    # void 0 near the corner of a box of side 10, void 1 inside, void 2 far
    return np.array([[0.5, 9.5, 5.0], [5.0, 5.0, 5.5], [5.0, 5.0, 50.0]])


# =============================================================================
# _shifts / periodic_images
# =============================================================================


@pytest.mark.parametrize(
    "values, expected",
    [
        ([1.0, 2.0], [0.0]),
        ([-0.5, 2.0], [0.0, 10.0]),
        ([9.0, 10.0], [0.0, -10.0]),
        ([-1.0, 11.0], [0.0, 10.0, -10.0]),
    ],
)
def test_shifts(values, expected):
    assert plots._shifts(np.array(values), 10.0) == expected


def test_periodic_images():
    square = np.array([[-0.5, 9.0], [0.5, 9.0], [0.5, 10.5], [-0.5, 10.5]])
    images = plots.periodic_images(square, 10.0)
    assert len(images) == 4
    shifts = {tuple(np.round(img[0] - square[0], 6)) for img in images}
    assert shifts == {(0, 0), (0, -10), (10, 0), (10, -10)}
    inside = np.array([[1.0, 1.0], [2.0, 1.0], [2.0, 2.0]])
    (only,) = plots.periodic_images(inside, 10.0)
    np.testing.assert_array_equal(only, inside)


# =============================================================================
# slab_sections
# =============================================================================


def test_slab_sections(geometry, centers):
    sections = plots.slab_sections(
        geometry, centers, 4.0, 6.0, slab_frame("z")
    )
    assert len(sections) == 2
    for section, center in zip(sections, centers[:2]):
        np.testing.assert_allclose(polygon_area(section), 4.0)
        np.testing.assert_allclose(section.mean(axis=0), center[:2])


def test_slab_sections_plane_misses_the_void(geometry, centers):
    # middle plane z = 7.5 does not cut void 1 (z in [4.5, 6.5])
    sections = plots.slab_sections(
        geometry, centers, 5.0, 10.0, slab_frame("z")
    )
    assert sections == []


def test_slab_sections_other_direction(geometry, centers):
    sections = plots.slab_sections(
        geometry, centers, 4.0, 6.0, slab_frame("x")
    )
    # voids 1 and 2 have 4 <= x < 6; plot axes (y, z)
    assert len(sections) == 2
    np.testing.assert_allclose(sections[0].mean(axis=0), [5.0, 5.5])
    np.testing.assert_allclose(sections[1].mean(axis=0), [5.0, 50.0])


def test_slab_sections_oblique(geometry):
    centers = np.array([[0.0, 0.0, 0.0]])
    frame = slab_frame([1.0, 1.0, 1.0])
    (section,) = plots.slab_sections(geometry, centers, -0.5, 0.5, frame)
    # the plane through the center of a cube along a diagonal: a regular
    # hexagon (extra collinear points where it cuts the face diagonals)
    assert section.shape[0] >= 6
    np.testing.assert_allclose(polygon_area(section), 3 * np.sqrt(3))


# =============================================================================
# slice
# =============================================================================


def test_slice_periodic(geometry, centers):
    _, ax = plt.subplots()
    out = plots.slice(geometry, centers, 4.0, 6.0, ax=ax, box_size=10.0)
    assert out is ax
    # void 0 crosses two edges: 4 images; void 1: 1
    assert len(ax.patches) == 5
    assert ax.get_xlim() == (0.0, 10.0)
    assert ax.get_ylim() == (0.0, 10.0)
    assert ax.patches[0].get_alpha() == 0.2
    assert ax.patches[0].get_fill()
    assert ax.get_xlabel() == r"Position, $x$ [Mpc/h]"


def test_slice_not_periodic(geometry, centers):
    _, ax = plt.subplots()
    out = plots.slice(
        geometry, centers, 4.0, 6.0, fill=False, alpha=1.0, ylabel="Y"
    )
    assert out is ax
    assert len(ax.patches) == 2
    assert not ax.patches[0].get_fill()
    assert ax.get_ylabel() == "Y"
    xmin, xmax = ax.get_xlim()
    assert xmin <= -0.5 and xmax >= 6.0


def test_slice_oblique_direction_is_not_periodic(geometry):
    centers = np.array([[0.0, 0.0, 0.0]])
    _, ax = plt.subplots()
    plots.slice(
        geometry, centers, -0.5, 0.5, ax=ax, direction=[1, 1, 1], box_size=10
    )
    assert len(ax.patches) == 1
    assert ax.get_xlabel() == r"Position, $u$ [Mpc/h]"
