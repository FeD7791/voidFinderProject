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

"""Tests for voidfindertk.core.voids.properties.velocity.plots."""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.voids.properties.velocity import plots
from voidfindertk.core.voids.properties.velocity.velocity import Velocity
from voidfindertk.utils.plot_utils import slab_frame

# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture
def centers():
    return np.array(
        [
            [1.0, 2.0, 0.5],
            [3.0, 4.0, 1.0],
            [5.0, 6.0, 1.5],
            [7.0, 8.0, 9.0],
        ]
    )


@pytest.fixture
def velocity():
    return Velocity(
        velocity=[
            [10.0, 20.0, 30.0],
            [np.nan, np.nan, np.nan],
            [-1.0, 0.0, 5.0],
            [1.0, 1.0, 1.0],
        ]
    )


# =============================================================================
# slab_velocities
# =============================================================================


def test_slab_velocities_drops_nan(velocity, centers):
    xy, uv = plots.slab_velocities(velocity, centers, 0, 2, slab_frame("z"))
    np.testing.assert_array_equal(xy, [[1, 2], [5, 6]])
    np.testing.assert_array_equal(uv, [[10, 20], [-1, 0]])


def test_slab_velocities_other_direction(velocity, centers):
    xy, uv = plots.slab_velocities(velocity, centers, 6, 8, slab_frame("x"))
    # "x" -> plot axes (y, z): only void 3 (x = 7)
    np.testing.assert_array_equal(xy, [[8.0, 9.0]])
    np.testing.assert_array_equal(uv, [[1.0, 1.0]])


def test_slab_velocities_empty(velocity, centers):
    xy, uv = plots.slab_velocities(velocity, centers, 50, 60, slab_frame("z"))
    assert xy.shape == uv.shape == (0, 2)


# =============================================================================
# slice
# =============================================================================


def test_slice(velocity, centers):
    _, ax = plt.subplots()
    out = plots.slice(velocity, centers, 0.0, 2.0, ax=ax, scale=1.0)
    assert out is ax
    (quiver,) = ax.collections
    np.testing.assert_array_equal(quiver.get_offsets(), [[1, 2], [5, 6]])
    np.testing.assert_array_equal(quiver.U, [10, -1])
    np.testing.assert_array_equal(quiver.V, [20, 0])
    assert quiver.angles == "xy"
    assert ax.get_xlabel() == r"Position, $x$ [Mpc/h]"
    assert ax.get_aspect() == 1.0


def test_slice_current_axes(velocity, centers):
    _, ax = plt.subplots()
    out = plots.slice(velocity, centers, 0.0, 2.0, angles="uv", xlabel="X")
    assert out is ax
    assert ax.collections[0].angles == "uv"
    assert ax.get_xlabel() == "X"
