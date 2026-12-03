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

"""Tests for voidfindertk.core.voids.properties.tracers.plots."""

# =============================================================================
# IMPORTS
# =============================================================================

from types import SimpleNamespace

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.voids.properties.tracers import plots
from voidfindertk.core.voids.properties.tracers.tracers import Tracers
from voidfindertk.utils.plot_utils import slab_frame

# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture
def xyz():
    return np.array(
        [
            [0.0, 0.0, 0.5],  # 0
            [1.0, 1.0, 1.5],  # 1
            [2.0, 2.0, 5.0],  # 2: outside the slab
            [3.0, 3.0, 0.1],  # 3
            [4.0, 4.0, 0.2],  # 4: tracer of a void outside the slab
        ]
    )


@pytest.fixture
def centers():
    return np.array([[0.0, 0.0, 1.0], [9.0, 9.0, 1.9], [5.0, 5.0, 7.0]])


@pytest.fixture
def tracers():
    return Tracers(
        tracers=[np.array([0, 1, 2]), np.array([3.0]), np.array([4])]
    )


# =============================================================================
# slab_tracers
# =============================================================================


def test_slab_tracers(tracers, centers, xyz):
    out = plots.slab_tracers(tracers, centers, xyz, 0.0, 2.0, slab_frame("z"))
    np.testing.assert_array_equal(out, [[0, 0], [1, 1], [3, 3]])


def test_slab_tracers_without_voids_in_slab(tracers, centers, xyz):
    out = plots.slab_tracers(tracers, centers, xyz, 50, 60, slab_frame("z"))
    assert out.shape == (0, 2)


def test_slab_tracers_other_direction(tracers, centers, xyz):
    # "x" slab [4, 10): voids 1 and 2; only tracer 4 (x = 4) is in it
    out = plots.slab_tracers(tracers, centers, xyz, 4, 10, slab_frame("x"))
    np.testing.assert_array_equal(out, [[4.0, 0.2]])
    out = plots.slab_tracers(tracers, centers, xyz, -1, 1, slab_frame("x"))
    # void 0 -> tracer 0 (x = 0) in the plane (y, z)
    np.testing.assert_array_equal(out, [[0.0, 0.5]])


# =============================================================================
# slice
# =============================================================================


def test_slice(tracers, centers, xyz):
    box = SimpleNamespace(xyz_=xyz)
    _, ax = plt.subplots()
    out = plots.slice(tracers, centers, box, 0.0, 2.0, ax=ax)
    assert out is ax
    (scatter,) = ax.collections
    np.testing.assert_array_equal(
        scatter.get_offsets(), [[0, 0], [1, 1], [3, 3]]
    )
    np.testing.assert_array_equal(scatter.get_sizes(), [1])
    assert ax.get_xlabel() == r"Position, $x$ [Mpc/h]"


def test_slice_current_axes_and_kwargs(tracers, centers, xyz):
    box = SimpleNamespace(xyz_=xyz)
    _, ax = plt.subplots()
    out = plots.slice(tracers, centers, box, 0.0, 2.0, s=4, ylabel="W")
    assert out is ax
    np.testing.assert_array_equal(ax.collections[0].get_sizes(), [4])
    assert ax.get_ylabel() == "W"
