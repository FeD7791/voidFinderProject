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

"""Tests for voidfindertk.core.frameworks.strategies.denv.plots."""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.frameworks.strategies.denv import _entropy
from voidfindertk.core.frameworks.strategies.denv.plots import DeltaEnvPlotter

# =============================================================================
# FIXTURES
# =============================================================================


def make_analysis(n_voids=60, nan_rows=()):
    rng = np.random.default_rng(5)
    k_bins = np.arange(1.0, 2.0, 0.1)
    delta_k = rng.uniform(-0.8, 0.9, (n_voids, len(k_bins)))
    radius = np.full(n_voids, 4.0)
    for i in nan_rows:
        delta_k[i] = np.nan
        radius[i] = np.nan
    return _entropy.entropy_analysis(
        delta_k, radius, k_bins, np.arange(-0.8, 1, 0.1)
    )


@pytest.fixture
def analysis():
    return make_analysis()


@pytest.fixture
def ax():
    fig, ax = plt.subplots()
    yield ax
    plt.close(fig)


# =============================================================================
# TESTS
# =============================================================================


def test_plotter_is_attached(analysis):
    assert isinstance(analysis.plot, DeltaEnvPlotter)
    assert "DeltaEnvPlotter" in repr(analysis.plot)


def test_entropy_plot(analysis, ax):
    out = analysis.plot.entropy(ax=ax, color="red")
    assert out is ax
    (line,) = ax.get_lines()
    np.testing.assert_allclose(line.get_xdata(), analysis.k_bins)
    np.testing.assert_allclose(line.get_ydata(), analysis.entropy)
    assert line.get_color() == "red"
    assert ax.get_xlabel() == r"$k$"
    assert ax.get_ylabel() == r"$H(k)$"


def test_entropy_plot_current_axes(analysis):
    fig = plt.figure()
    try:
        out = analysis.plot.entropy()
        assert out is plt.gca()
    finally:
        plt.close(fig)


def test_normalized_profiles_default_first_50(analysis, ax):
    out = analysis.plot.normalized_delta_profiles(ax=ax, lw=2)
    assert out is ax
    lines = ax.get_lines()
    assert len(lines) == 50
    np.testing.assert_allclose(lines[3].get_xdata(), analysis.k_bins)
    np.testing.assert_allclose(
        lines[3].get_ydata(), analysis.integrated_delta[3]
    )
    assert lines[0].get_linewidth() == 2
    assert ax.get_xlabel() == r"$r/R_{th}$"
    assert ax.get_ylabel() == r"$\Delta(r)$"


def test_normalized_profiles_selected(ax):
    analysis = make_analysis(n_voids=5)
    analysis.plot.normalized_delta_profiles(ax=ax, profiles_index=[1, 4])
    lines = ax.get_lines()
    assert len(lines) == 2
    np.testing.assert_allclose(
        lines[1].get_ydata(), analysis.integrated_delta[4]
    )


def test_normalized_profiles_fewer_than_50(ax):
    analysis = make_analysis(n_voids=7)
    analysis.plot.normalized_delta_profiles(ax=ax)
    assert len(ax.get_lines()) == 7


@pytest.mark.xfail(
    reason=(
        "normalized_delta_profiles calls the NaN profile of a void without "
        "radius (TypeError) instead of skipping it"
    ),
    strict=True,
)
def test_normalized_profiles_skip_voids_without_radius(ax):
    analysis = make_analysis(n_voids=5, nan_rows=(2,))
    analysis.plot.normalized_delta_profiles(ax=ax)
    assert len(ax.get_lines()) == 4
