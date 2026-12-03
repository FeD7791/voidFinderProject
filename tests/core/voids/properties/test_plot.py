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

"""Tests for voidfindertk.core.voids.properties.plot."""

# =============================================================================
# IMPORTS
# =============================================================================

from types import SimpleNamespace

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.voids.properties import plot
from voidfindertk.utils.plot_utils import PROPERTY_LABELS, slab_frame

# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture
def profile_1d():
    bins = np.linspace(1.0, 5.0, 5)
    return SimpleNamespace(
        bins=bins,
        dist=-bins,
        err_pos=np.full(5, 0.1),
        err_neg=np.full(5, 0.2),
    )


@pytest.fixture
def profile_2d():
    edges_x = np.array([0.0, 1.0, 2.0, 3.0])
    edges_y = np.array([0.0, 2.0, 4.0])
    dist = np.arange(6, dtype=float).reshape(3, 2)
    dist[1, 1] = np.nan
    return SimpleNamespace(edges_x=edges_x, edges_y=edges_y, dist=dist)


# =============================================================================
# voids_in_slab
# =============================================================================


def test_voids_in_slab_axis():
    centers = np.array(
        [[0.0, 0.0, 1.0], [0.0, 0.0, 5.0], [9.0, 9.0, 2.0], [0, 0, 3.0]]
    )
    out = plot.voids_in_slab(centers, 1.0, 3.0, slab_frame("z"))
    np.testing.assert_array_equal(out, [0, 2])  # max is exclusive
    out = plot.voids_in_slab(centers, 5.0, 10.0, slab_frame("x"))
    np.testing.assert_array_equal(out, [2])


def test_voids_in_slab_oblique():
    centers = np.array([[1.0, 1.0, 0.0], [1.0, -1.0, 0.0]])
    out = plot.voids_in_slab(centers, 1.0, 2.0, slab_frame([1.0, 1.0, 0.0]))
    np.testing.assert_array_equal(out, [0])


# =============================================================================
# errorband
# =============================================================================


def test_errorband_on_given_axes(profile_1d):
    _, ax = plt.subplots()
    out = plot.errorband(
        profile_1d.dist,
        profile_1d.bins,
        (profile_1d.err_pos, profile_1d.err_neg),
        ax=ax,
        color="red",
        label="d",
    )
    assert out is ax
    (line,) = ax.lines
    np.testing.assert_array_equal(line.get_xdata(), profile_1d.bins)
    np.testing.assert_array_equal(line.get_ydata(), profile_1d.dist)
    assert line.get_label() == "d"
    (band,) = ax.collections
    ys = band.get_paths()[0].vertices[:, 1]
    np.testing.assert_allclose(ys.max(), -1.0 + 0.1)
    np.testing.assert_allclose(ys.min(), -5.0 - 0.2)


def test_errorband_uses_current_axes(profile_1d):
    fig, ax = plt.subplots()
    out = plot.errorband(
        profile_1d.dist, profile_1d.bins, (profile_1d.err_pos,) * 2
    )
    assert out is ax


# =============================================================================
# plot_d1 / plot_d2 / plot_grid
# =============================================================================


def test_plot_d1(profile_1d):
    _, ax = plt.subplots()
    out = plot.plot_d1(profile_1d, "radius", ax=ax)
    assert out is ax
    assert ax.get_xlabel() == PROPERTY_LABELS["radius"]
    assert "radius" in ax.get_ylabel()
    np.testing.assert_array_equal(ax.lines[0].get_ydata(), profile_1d.dist)


def test_plot_d1_unknown_name_is_the_label(profile_1d):
    _, ax = plt.subplots()
    plot.plot_d1(profile_1d, "my_prop", ax=ax, text="custom")
    assert ax.get_xlabel() == "my_prop"
    assert [t.get_text() for t in ax.texts] == ["custom"]


def test_plot_d2(profile_2d):
    fig, ax = plt.subplots()
    out = plot.plot_d2(profile_2d, "radius", "denv", ax=ax)
    assert out is ax
    (mesh,) = ax.collections
    data = mesh.get_array()
    assert data.size == 6
    assert np.ma.count_masked(data) == 1
    assert ax.get_xlabel() == PROPERTY_LABELS["radius"]
    assert ax.get_ylabel() == PROPERTY_LABELS["denv"]
    assert len(fig.axes) == 2  # colorbar
    assert "dN_v" in fig.axes[1].get_ylabel()


def test_plot_d2_without_colorbar_and_custom_label(profile_2d):
    fig, ax = plt.subplots()
    plot.plot_d2(profile_2d, "a", "b", ax=ax, colorbar=False, cmap="viridis")
    assert len(fig.axes) == 1
    assert ax.collections[0].get_cmap().name == "viridis"
    fig, ax = plt.subplots()
    plot.plot_d2(profile_2d, "a", "b", ax=ax, label="L")
    assert fig.axes[1].get_ylabel() == "L"


def test_plot_d2_current_axes(profile_2d):
    _, ax = plt.subplots()
    assert plot.plot_d2(profile_2d, "a", "b", colorbar=False) is ax


def test_plot_grid():
    edges_x = np.array([0.0, 1.0, 3.0])
    edges_y = np.array([0.0, 2.0, 4.0, 6.0])
    _, ax = plt.subplots()
    out = plot.plot_grid(edges_x, edges_y, ax=ax)
    assert out is ax
    assert len(ax.collections) == 2
    assert len(ax.texts) == 0


def test_plot_grid_labels():
    edges_x = np.array([0.0, 1.0, 3.0])
    edges_y = np.array([0.0, 2.0, 4.0, 6.0])
    _, ax = plt.subplots()
    plot.plot_grid(
        edges_x, edges_y, labels=True, label_kws={"color": "r"}, colors="b"
    )
    texts = {t.get_text(): t.get_position() for t in ax.texts}
    assert len(texts) == 6
    assert texts["1"] == (0.5, 1.0)
    assert texts["3"] == (0.5, 5.0)
    assert texts["4"] == (2.0, 1.0)
    assert ax.texts[0].get_color() == "r"
