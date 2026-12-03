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

"""Tests for voidfindertk.core.voids.accessors.density_plot."""

# =============================================================================
# IMPORTS
# =============================================================================

from unittest import mock

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.voids.accessors import density_plot
from voidfindertk.utils import format_outputs

# =============================================================================
# FIXTURES
# =============================================================================

_RADIUS = np.linspace(0.5, 4.5, 5)
_SINGLE = np.array(
    [
        [-0.9, -0.7, -0.4, -0.1, 0.05],
        [-0.8, -0.6, -0.3, 0.0, 0.02],
        [-0.95, -0.8, -0.5, -0.2, 0.0],
    ]
)


@pytest.fixture
def fake_profile():
    prof = mock.Mock()
    prof.differential.return_value = format_outputs.Namespace(
        radius=_RADIUS, single=_SINGLE, stacked=_SINGLE.mean(axis=0)
    )
    prof.integrated.return_value = format_outputs.Namespace(
        radius=_RADIUS, stacked=np.cumsum(_SINGLE.mean(axis=0))
    )
    return prof


@pytest.fixture
def fig_ax():
    fig, ax = plt.subplots()
    yield fig, ax
    plt.close(fig)


# =============================================================================
# TESTS
# =============================================================================


def test_default_kind():
    plotter = density_plot.VoidsDensityProfilePlotter(mock.Mock())
    assert plotter._default_kind == "void_density_profile"


def test_differential_stacked(fake_profile, fig_ax):
    _, ax = fig_ax
    plotter = density_plot.VoidsDensityProfilePlotter(fake_profile)
    out = plotter.differential(bins=5, ax=ax)
    assert out is ax
    fake_profile.differential.assert_called_once_with(bins=5, rv=False)
    assert len(ax.lines) == 1
    np.testing.assert_allclose(ax.lines[0].get_xdata(), _RADIUS)
    np.testing.assert_allclose(ax.lines[0].get_ydata(), _SINGLE.mean(axis=0))
    assert ax.get_xlabel() == r"$R[Mpc h^{-1}]$"
    assert ax.get_ylabel() == r"$\delta(r)$"
    assert ax.get_title() == "Void Density Profile"


def test_differential_single_indexes(fake_profile, fig_ax):
    _, ax = fig_ax
    plotter = density_plot.VoidsDensityProfilePlotter(fake_profile)
    plotter.differential(
        bins=5, rv=True, ax=ax, index=[0, 2], color="red", title="T"
    )
    fake_profile.differential.assert_called_once_with(bins=5, rv=True)
    assert len(ax.lines) == 2
    np.testing.assert_allclose(ax.lines[0].get_ydata(), _SINGLE[0])
    np.testing.assert_allclose(ax.lines[1].get_ydata(), _SINGLE[2])
    assert ax.get_xlabel() == r"$R_{v}$"
    assert ax.get_title() == "T"


def test_differential_single_int_index(fake_profile, fig_ax):
    _, ax = fig_ax
    plotter = density_plot.VoidsDensityProfilePlotter(fake_profile)
    plotter.differential(bins=5, ax=ax, index=1)
    assert len(ax.lines) == 1
    np.testing.assert_allclose(ax.lines[0].get_ydata(), _SINGLE[1])


def test_differential_wrong_index(fake_profile, fig_ax):
    _, ax = fig_ax
    plotter = density_plot.VoidsDensityProfilePlotter(fake_profile)
    with pytest.raises(ValueError, match="Wrong Index Values"):
        plotter.differential(bins=5, ax=ax, index=[0.5])


def test_differential_gca(fake_profile):
    fig = plt.figure()
    plotter = density_plot.VoidsDensityProfilePlotter(fake_profile)
    ax = plotter.differential(bins=5, xlabel="X", ylabel="Y", grid=False)
    assert ax is fig.axes[0]
    assert ax.get_xlabel() == "X"
    assert ax.get_ylabel() == "Y"
    plt.close(fig)


def test_integrated(fake_profile, fig_ax):
    _, ax = fig_ax
    plotter = density_plot.VoidsDensityProfilePlotter(fake_profile)
    out = plotter.integrated(bins=5, ax=ax, index=[0, 1])
    assert out is ax
    fake_profile.integrated.assert_called_once_with(
        bins=5, rv=False, index=[0, 1]
    )
    assert len(ax.lines) == 1
    line = ax.lines[0]
    np.testing.assert_allclose(line.get_xdata(), _RADIUS)
    np.testing.assert_allclose(
        line.get_ydata(), np.cumsum(_SINGLE.mean(axis=0))
    )
    assert line.get_color() == "blue"
    assert ax.get_ylabel() == r"$\Delta(r)$"
    assert ax.get_xlabel() == r"$R[Mpc h^{-1}]$"


def test_integrated_custom(fake_profile):
    fig = plt.figure()
    plotter = density_plot.VoidsDensityProfilePlotter(fake_profile)
    ax = plotter.integrated(bins=3, rv=True, color="green", title="Z")
    assert ax is fig.axes[0]
    assert ax.lines[0].get_color() == "green"
    assert ax.get_xlabel() == r"$R_{v}$"
    assert ax.get_title() == "Z"
    plt.close(fig)


def test_call_with_kind(fake_profile, fig_ax):
    _, ax = fig_ax
    plotter = density_plot.VoidsDensityProfilePlotter(fake_profile)
    assert plotter("integrated", bins=5, ax=ax) is ax
    with pytest.raises(ValueError, match="invalid kind name"):
        plotter("_private")


@pytest.mark.xfail(
    reason=(
        "_default_kind 'void_density_profile' is not a method of "
        "VoidsDensityProfilePlotter"
    ),
    strict=True,
)
def test_call_default_kind(fake_profile, fig_ax):
    _, ax = fig_ax
    plotter = density_plot.VoidsDensityProfilePlotter(fake_profile)
    plotter(bins=5, ax=ax)
