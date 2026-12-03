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

"""Tests for voidfindertk.core.voids.accessors.velocity_plot."""

# =============================================================================
# IMPORTS
# =============================================================================

from unittest import mock

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.voids.accessors import velocity_plot
from voidfindertk.utils import format_outputs

# =============================================================================
# FIXTURES
# =============================================================================

_RADIUS = np.linspace(0.1, 1.9, 4)
_SINGLE = np.array(
    [[10.0, 50.0, 80.0, 20.0], [5.0, 40.0, 60.0, 10.0], [0.0, 30.0, 90.0, 5.0]]
)
_XAXIS = r"$r/R_v$"


@pytest.fixture
def fake_profile():
    prof = mock.Mock()
    prof.differential_profile.return_value = format_outputs.Namespace(
        radius=_RADIUS, single=_SINGLE, stacked=_SINGLE.mean(axis=0)
    )
    prof.stacked_profile.return_value = format_outputs.Namespace(
        radius=_RADIUS, profile=_SINGLE.mean(axis=0)
    )
    prof.velocity_dispersion.return_value = format_outputs.Namespace(
        radius=_RADIUS,
        disp_x=np.array([1.0, 2.0, 3.0, 4.0]),
        disp_y=np.array([2.0, 3.0, 4.0, 5.0]),
        disp_z=np.array([3.0, 4.0, 5.0, 6.0]),
        disp_mean=np.array([2.0, 3.0, 4.0, 5.0]),
    )
    return prof


@pytest.fixture
def plotter(fake_profile):
    p = velocity_plot.VelocityProfilePlotter(fake_profile)
    # The class reads ``self._xaxis`` but never defines it
    p._xaxis = _XAXIS
    return p


@pytest.fixture
def fig_ax():
    fig, ax = plt.subplots()
    yield fig, ax
    plt.close(fig)


# =============================================================================
# TESTS
# =============================================================================


def test_attributes(fake_profile):
    p = velocity_plot.VelocityProfilePlotter(fake_profile)
    assert p._v_vdensprof is fake_profile
    assert p._default_kind == "void_velocity_profile"


def test_differential_profile_stacked(plotter, fake_profile, fig_ax):
    _, ax = fig_ax
    out = plotter.differential_profile(bins=4, ax=ax)
    assert out is ax
    fake_profile.differential_profile.assert_called_once_with(bins=4, rv=False)
    assert len(ax.lines) == 1
    np.testing.assert_allclose(ax.lines[0].get_ydata(), _SINGLE.mean(axis=0))
    assert ax.get_title() == "Velocity profile"
    assert ax.get_xlabel() == _XAXIS
    assert ax.get_ylabel() == r"$v(r)$"


def test_differential_profile_index(plotter, fake_profile, fig_ax):
    _, ax = fig_ax
    plotter.differential_profile(
        bins=4, rv=True, index=[0, 2], ax=ax, xlabel="ignored"
    )
    fake_profile.differential_profile.assert_called_once_with(bins=4, rv=True)
    assert len(ax.lines) == 2
    np.testing.assert_allclose(ax.lines[0].get_ydata(), _SINGLE[0])
    np.testing.assert_allclose(ax.lines[1].get_ydata(), _SINGLE[2])


def test_differential_profile_gca(plotter):
    fig = plt.figure()
    ax = plotter.differential_profile(bins=4, index=1)
    assert ax is fig.axes[0]
    np.testing.assert_allclose(ax.lines[0].get_ydata(), _SINGLE[1])
    plt.close(fig)


def test_stacked_profile(plotter, fake_profile, fig_ax):
    _, ax = fig_ax
    out = plotter.stacked_profile(bins=4, range=(0, 2), n_batches=3, ax=ax)
    assert out is None
    fake_profile.stacked_profile.assert_called_once_with(
        bins=4, range=(0, 2), n_batches=3
    )
    line = ax.lines[0]
    assert line.get_marker() == "o"
    np.testing.assert_allclose(line.get_ydata(), _SINGLE.mean(axis=0))
    assert ax.get_xlabel() == _XAXIS


def test_stacked_profile_gca(plotter):
    fig = plt.figure()
    plotter.stacked_profile(bins=4)
    assert len(fig.axes[0].lines) == 1
    plt.close(fig)


@pytest.mark.parametrize("axis_param", ["mean", "x", "y", "z"])
def test_velocity_dispersion(plotter, fake_profile, fig_ax, axis_param):
    _, ax = fig_ax
    out = plotter.velocity_dispersion(
        bins=4, radial=True, axis_param=axis_param, ax=ax
    )
    assert out is ax
    fake_profile.velocity_dispersion.assert_called_once_with(
        4, range=[0, 1], radial=True
    )
    expected = fake_profile.velocity_dispersion.return_value.to_dict[
        "disp_" + axis_param
    ]
    np.testing.assert_allclose(ax.lines[0].get_ydata(), expected)
    assert ax.get_xlabel() == _XAXIS
    assert "sigma" in ax.get_ylabel()


def test_velocity_dispersion_gca(plotter):
    fig = plt.figure()
    ax = plotter.velocity_dispersion(bins=4, range=[0, 2])
    assert ax is fig.axes[0]
    plt.close(fig)


def test_velocity_dispersion_bad_axis(plotter, fig_ax):
    _, ax = fig_ax
    with pytest.raises(KeyError):
        plotter.velocity_dispersion(bins=4, axis_param="w", ax=ax)


@pytest.mark.xfail(
    reason=(
        "VelocityProfilePlotter uses self._xaxis, which is never defined "
        "(AttributeError)"
    ),
    strict=True,
)
def test_differential_profile_without_xaxis(fake_profile, fig_ax):
    _, ax = fig_ax
    p = velocity_plot.VelocityProfilePlotter(fake_profile)
    p.differential_profile(bins=4, ax=ax)
