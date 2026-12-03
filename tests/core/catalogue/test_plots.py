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

"""Tests for voidfindertk.core.catalogue.plots."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.core.catalogue import plots

# =============================================================================
# FIXTURES
# =============================================================================


@attrs.define
class FakeCatalogue:
    """Anything with an ``xyz_`` works as a catalogue for the plotter."""

    xyz_: np.ndarray


@pytest.fixture
def xyz():
    rng = np.random.default_rng(42)
    return rng.uniform(0, 10, (400, 3))


@pytest.fixture
def box(xyz):
    return Box(
        size=10.0,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )


@pytest.fixture
def ax():
    fig, ax = plt.subplots()
    yield ax
    plt.close(fig)


def offsets(ax):
    (collection,) = ax.collections
    return np.asarray(collection.get_offsets())


def sort_rows(a):
    return a[np.lexsort(a.T[::-1])]


# =============================================================================
# _PLOT_SLICE
# =============================================================================


@pytest.mark.parametrize(
    "direction, normal, plane",
    [("z", 2, [0, 1]), ("x", 0, [1, 2]), ("y", 1, [2, 0])],
)
def test_plot_slice_axis_directions(xyz, ax, direction, normal, plane):
    out = plots._plot_slice(xyz, 3.0, 6.0, ax=ax, direction=direction)
    assert out is ax
    inside = (xyz[:, normal] >= 3) & (xyz[:, normal] < 6)
    np.testing.assert_allclose(
        sort_rows(offsets(ax)), sort_rows(xyz[inside][:, plane])
    )
    assert ax.get_aspect() == 1.0


def test_plot_slice_labels(xyz, ax):
    plots._plot_slice(xyz, 0, 5, ax=ax, direction="x")
    assert "$y$" in ax.get_xlabel() and "$z$" in ax.get_ylabel()
    plots._plot_slice(xyz, 0, 5, ax=ax, xlabel="A", ylabel="B")
    assert (ax.get_xlabel(), ax.get_ylabel()) == ("A", "B")


def test_plot_slice_defaults_and_kwargs(xyz, ax):
    plots._plot_slice(xyz, 0, 10, ax=ax)
    (collection,) = ax.collections
    assert collection.get_alpha() == 0.5
    np.testing.assert_allclose(collection.get_sizes(), [0.5])
    ax.clear()
    plots._plot_slice(xyz, 0, 10, ax=ax, alpha=1.0, s=4)
    (collection,) = ax.collections
    assert collection.get_alpha() == 1.0
    np.testing.assert_allclose(collection.get_sizes(), [4])


def test_plot_slice_oblique_direction(xyz, ax):
    plots._plot_slice(xyz, 2.0, 4.0, ax=ax, direction=[1, 1, 0])
    proj = xyz @ (np.array([1, 1, 0]) / np.sqrt(2))
    assert len(offsets(ax)) == np.count_nonzero((proj >= 2) & (proj < 4))
    assert "$u$" in ax.get_xlabel() and "$w$" in ax.get_ylabel()


def test_plot_slice_uses_current_axes(xyz):
    fig = plt.figure()
    try:
        out = plots._plot_slice(xyz, 0, 1)
        assert out is plt.gca()
    finally:
        plt.close(fig)


def test_plot_slice_empty_slab(xyz, ax):
    plots._plot_slice(xyz, 20, 30, ax=ax)
    assert offsets(ax).shape[0] == 0


def test_plot_slice_bad_direction(xyz, ax):
    with pytest.raises(ValueError, match="direction"):
        plots._plot_slice(xyz, 0, 1, ax=ax, direction="w")


# =============================================================================
# PLOTTERS
# =============================================================================


def test_catalogue_plotter(xyz, ax):
    plotter = plots.CataloguePlotter(FakeCatalogue(xyz_=xyz))
    out = plotter.slice(1.0, 2.0, ax=ax, direction="y", color="k")
    assert out is ax
    inside = (xyz[:, 1] >= 1) & (xyz[:, 1] < 2)
    assert len(offsets(ax)) == inside.sum()


def test_box_plotter(box, ax):
    assert isinstance(box.plot, plots.BoxPlotter)
    out = box.plot.slice(0.0, 5.0, ax=ax)
    assert out is ax
    xyz = box.xyz_
    inside = (xyz[:, 2] >= 0) & (xyz[:, 2] < 5)
    np.testing.assert_allclose(
        sort_rows(offsets(ax)), sort_rows(xyz[inside][:, :2])
    )
