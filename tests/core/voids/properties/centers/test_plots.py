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

"""Tests for voidfindertk.core.voids.properties.centers.plots."""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.voids.properties.centers import plots
from voidfindertk.core.voids.properties.centers.centers import Centers
from voidfindertk.utils.plot_utils import slab_frame

# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture
def centers():
    return np.array(
        [
            [1.0, 2.0, 0.5],
            [3.0, 4.0, 1.5],
            [5.0, 6.0, 2.5],
            [7.0, 8.0, 0.0],
        ]
    )


# =============================================================================
# slab_centers
# =============================================================================


def test_slab_centers_z(centers):
    out = plots.slab_centers(centers, 0.0, 2.0, slab_frame("z"))
    np.testing.assert_array_equal(out, [[1, 2], [3, 4], [7, 8]])


def test_slab_centers_x_uses_cyclic_axes(centers):
    out = plots.slab_centers(centers, 4.0, 6.0, slab_frame("x"))
    # "x" -> plot axes (y, z)
    np.testing.assert_array_equal(out, [[6.0, 2.5]])


def test_slab_centers_accepts_a_property(centers):
    out = plots.slab_centers(Centers(centers=centers), 2, 3, slab_frame("z"))
    np.testing.assert_array_equal(out, [[5.0, 6.0]])


def test_slab_centers_empty(centers):
    out = plots.slab_centers(centers, 10.0, 20.0, slab_frame("z"))
    assert out.shape == (0, 2)


# =============================================================================
# slice
# =============================================================================


def test_slice_plots_the_centers(centers):
    _, ax = plt.subplots()
    out = plots.slice(centers, 0.0, 2.0, ax=ax, color="k")
    assert out is ax
    (scatter,) = ax.collections
    np.testing.assert_array_equal(
        scatter.get_offsets(), [[1, 2], [3, 4], [7, 8]]
    )
    assert ax.get_xlabel() == r"Position, $x$ [Mpc/h]"
    assert ax.get_ylabel() == r"Position, $y$ [Mpc/h]"
    assert ax.get_aspect() == 1.0


def test_slice_current_axes_direction_and_labels(centers):
    _, ax = plt.subplots()
    out = plots.slice(
        # "y" -> plot axes (z, x); only void 0 has 1 <= y < 4
        centers,
        1.0,
        4.0,
        direction="y",
        xlabel="A",
        ylabel="B",
        text="T",
    )
    assert out is ax
    np.testing.assert_array_equal(
        ax.collections[0].get_offsets(), [[0.5, 1.0]]
    )
    assert (ax.get_xlabel(), ax.get_ylabel()) == ("A", "B")
    assert [t.get_text() for t in ax.texts] == ["T"]
