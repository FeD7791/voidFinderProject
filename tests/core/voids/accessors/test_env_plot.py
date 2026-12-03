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

"""Tests for voidfindertk.core.voids.accessors.env_plot."""

# =============================================================================
# IMPORTS
# =============================================================================

from unittest import mock

import matplotlib.pyplot as plt
from matplotlib import patches
from matplotlib.colors import Normalize

import numpy as np

import pytest

from voidfindertk.core.voids.accessors import env_plot
from voidfindertk.core.voids.accessors import environment_analyzer as ea
from voidfindertk.utils import format_outputs

# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture
def grid():
    rng = np.random.default_rng(99)
    radius = rng.uniform(10.0, 30.0, size=300)
    density = rng.uniform(-0.5, 0.5, size=300)
    return ea.GridSetter(
        void_radius=radius, void_mean_density=density
    ).get_analysis_grid(
        void_radius_bins=np.linspace(10.0, 30.0, 5),
        mean_density_bins=np.linspace(-0.5, 0.5, 4),
        catalog_volume=1.0e4,
    )


@pytest.fixture
def fig_ax():
    fig, ax = plt.subplots()
    yield fig, ax
    plt.close(fig)


# =============================================================================
# HELPERS
# =============================================================================


def test_mids():
    np.testing.assert_allclose(
        env_plot._mids(np.array([0.0, 1.0, 3.0])), [0.5, 2.0]
    )


def test_percentile_calculator():
    radius = np.arange(1.0, 101.0)
    dens = np.linspace(-1.0, 1.0, 101)
    out = env_plot._percentile_calculator(
        percentile_values=[0, 50, 100], radius=radius, mean_density=dens
    )
    np.testing.assert_allclose(out.rad_perc, [1.0, 50.5, 100.0])
    np.testing.assert_allclose(out.mean_dens_perc, [-1.0, 0.0, 1.0])


def test_add_patch_references(fig_ax):
    _, ax = fig_ax
    out = env_plot._add_patch_references(
        ax=ax, delta_perc=[-0.2, 0.0, 0.3], radius_perc=[5.0, 8.0, 12.0]
    )
    assert out is ax
    rects = [p for p in ax.patches if isinstance(p, patches.Rectangle)]
    assert len(rects) == 1
    rect = rects[0]
    assert rect.get_xy() == (-0.2, 5.0)
    assert rect.get_width() == pytest.approx(0.5)
    assert rect.get_height() == pytest.approx(7.0)
    assert "A11" in ax.texts[0].get_text()


def test_percentile_plotter(fig_ax):
    _, ax = fig_ax
    radius = np.arange(1.0, 11.0)
    dens = np.linspace(0.0, 1.0, 10)
    env_plot._percentile_plotter(
        percentile_values=[25, 75], radius=radius, mean_density=dens, ax=ax
    )
    # one vertical + one horizontal line per percentile
    assert len(ax.lines) == 4
    xs = sorted(line.get_xdata()[0] for line in ax.lines[0::2])
    np.testing.assert_allclose(xs, np.percentile(dens, [25, 75]))
    ys = sorted(line.get_ydata()[0] for line in ax.lines[1::2])
    np.testing.assert_allclose(ys, np.percentile(radius, [25, 75]))
    assert len(ax.patches) == 1


def test_plot_single(fig_ax):
    _, ax = fig_ax
    profiles = np.array([[1.0, 2.0, 3.0], [3.0, 2.0, 1.0]])
    radial_bins = np.array([0.0, 1.0, 2.0, 3.0])
    out = env_plot.plot_single(
        profiles=profiles,
        radial_bins=radial_bins,
        global_cmap_bins=np.array([0.0, 10.0]),
        cmap_bins=np.array([2.0, 8.0]),
        ax=ax,
    )
    assert out is ax
    assert len(ax.lines) == 2
    np.testing.assert_allclose(ax.lines[1].get_xdata(), [0.5, 1.5, 2.5])
    np.testing.assert_allclose(ax.lines[1].get_ydata(), profiles[1])
    assert ax.lines[0].get_color() != ax.lines[1].get_color()
    assert ax.cbar.mappable.norm.vmax == 10.0


def test_plot_single_gca():
    fig = plt.figure()
    ax = env_plot.plot_single(
        profiles=np.ones((1, 2)),
        radial_bins=np.arange(3.0),
        global_cmap_bins=np.array([0.0, 1.0]),
        cmap_bins=np.array([0.5]),
        ax=None,
    )
    assert ax is fig.axes[0]
    plt.close(fig)


def test_env_map_function(fig_ax):
    _, ax = fig_ax
    env = np.array([[1.0, np.nan], [2.0, 3.0]])
    pcm = env_plot._env_map(
        env_map=env,
        dens_bins=np.array([0.0, 1.0, 2.0]),
        rad_bins=np.array([10.0, 20.0, 30.0]),
        ax=ax,
        percentile=None,
        void_radius=None,
        void_mean_density=None,
        norm=None,
    )
    assert pcm.norm.vmin == 1.0
    assert pcm.norm.vmax == 3.0
    arr = pcm.get_array()
    assert np.ma.is_masked(arr)
    assert arr.mask.sum() == 1
    assert len(ax.lines) == 0


# =============================================================================
# PLOTTERS
# =============================================================================


def test_radius_density_grid_plotter(grid, fig_ax):
    fig, ax = fig_ax
    plotter = grid.plot
    assert isinstance(plotter, env_plot.RadiusDensityGridPlotter)
    assert plotter._default_kind == "radius_density_grid"
    cbar = plotter.env_map(ax=ax)
    assert cbar.ax in fig.axes
    out = grid.env_map()
    finite = out.env_map[np.isfinite(out.env_map)]
    assert cbar.mappable.norm.vmin == pytest.approx(finite.min())
    assert cbar.mappable.norm.vmax == pytest.approx(finite.max())


def test_radius_density_grid_plotter_custom(grid):
    fig = plt.figure()
    norm = Normalize(vmin=-10.0, vmax=10.0)
    cbar = grid.plot.env_map(norm=norm, percentile=[30, 60])
    ax = fig.axes[0]
    assert cbar.mappable.norm is norm
    assert len(ax.lines) == 4
    assert len(ax.patches) == 1
    plt.close(fig)


def _fake_gpp(grid):
    profiles = np.array([[0.1, 0.2, 0.3], [0.4, 0.5, 0.6]])
    gpp = mock.Mock()
    gpp._grid = grid
    gpp.profile.return_value = format_outputs.Namespace(
        profiles=profiles,
        radial_bins=np.array([0.0, 1.0, 2.0, 3.0]),
        grid_radius_mids=np.array([15.0, 25.0]),
        grid_mean_dens_mids=np.array([-0.25, 0.25]),
    )
    return gpp


@pytest.mark.parametrize(
    "display, label, vmin",
    [("radius", r"$R_v$", 10.0), ("density", r"$\overline{\Delta}$", -0.5)],
)
def test_grid_profile_plotter(grid, fig_ax, display, label, vmin):
    _, ax = fig_ax
    gpp = _fake_gpp(grid)
    plotter = env_plot.GridProfilePlotter(gpp)
    assert plotter._default_kind == "grid_profile_plotter"
    out = plotter.profile_plotter(
        mean_density_range=[-0.5, 0.5],
        void_radius_range=[10.0, 30.0],
        n_min_elements=3,
        sigma=0.2,
        cmap_display=display,
        ax=ax,
    )
    assert out is ax
    gpp.profile.assert_called_once_with(
        mean_density_range=[-0.5, 0.5],
        void_radius_range=[10.0, 30.0],
        n_min_elements=3,
        sigma=0.2,
    )
    assert len(ax.lines) == 2
    assert ax.get_ylabel() == r"$\Delta$"
    assert ax.cbar.ax.get_ylabel() == label
    assert ax.cbar.mappable.norm.vmin == pytest.approx(vmin)


def test_grid_profile_plotter_bad_display(grid, fig_ax):
    _, ax = fig_ax
    plotter = env_plot.GridProfilePlotter(_fake_gpp(grid))
    with pytest.raises(ValueError, match="cmap_display"):
        plotter.profile_plotter(
            mean_density_range=[0, 1],
            void_radius_range=[0, 1],
            n_min_elements=1,
            cmap_display="other",
            ax=ax,
        )
