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

"""Tests for voidfindertk.core.voids.properties.radius.plots."""

# =============================================================================
# IMPORTS
# =============================================================================

import warnings

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.voids.properties.radius import plots
from voidfindertk.core.voids.properties.radius.distribution import vsf
from voidfindertk.utils.format_outputs import Namespace

# =============================================================================
# FIXTURES
# =============================================================================

VOLUME = 1.0e6


@pytest.fixture(scope="module")
def radius():
    return np.random.default_rng(0).gamma(3, 4, 20000) + 1.0


@pytest.fixture
def bins():
    return np.geomspace(2.0, 40.0, 20)


@pytest.fixture
def quiet():
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        yield


# =============================================================================
# plot_vsf
# =============================================================================


def test_plot_vsf(radius, bins):
    profile = vsf(radius, bins, VOLUME)
    _, ax = plt.subplots()
    out = plots.plot_vsf(profile, ax=ax, color="b")
    assert out is ax
    (line,) = ax.lines
    np.testing.assert_array_equal(line.get_xdata(), profile.bins)
    np.testing.assert_array_equal(line.get_ydata(), profile.vsf)
    assert len(ax.collections) == 1
    assert "R_V" in ax.get_xlabel()
    assert "dN_v" in ax.get_ylabel()
    assert [t.get_text() for t in ax.texts] == ["VSF"]
    assert ax.get_legend() is None


def test_plot_vsf_with_a_failed_fit_draws_only_the_vsf():
    profile = Namespace(
        bins=np.array([1.0, 2.0]),
        vsf=np.array([-3.0, -4.0]),
        err_pos=np.array([0.1, 0.1]),
        err_neg=np.array([0.1, 0.1]),
        shot_noise_radius=None,
    )
    _, ax = plt.subplots()
    plots.plot_vsf(profile, ax=ax)
    assert len(ax.lines) == 1


def test_plot_vsf_draws_the_shot_noise_fit():
    bins = np.array([2.0, 4.0, 8.0])
    profile = Namespace(
        bins=bins,
        vsf=np.array([-3.0, -3.5, -5.0]),
        err_pos=np.full(3, 0.1),
        err_neg=np.full(3, 0.1),
        shot_noise_radius=3.5,
        power_law=np.array([-3.1, -3.4, -3.7]),
        schechter=np.array([-2.0, -3.4, -5.1]),
    )
    _, ax = plt.subplots()
    plots.plot_vsf(profile, ax=ax, text=None)
    assert len(ax.lines) == 4
    np.testing.assert_array_equal(ax.lines[1].get_ydata(), profile.power_law)
    np.testing.assert_array_equal(ax.lines[2].get_ydata(), profile.schechter)
    np.testing.assert_allclose(ax.lines[3].get_xdata(), [3.5, 3.5])
    labels = [t.get_text() for t in ax.get_legend().get_texts()]
    assert labels[:2] == ["Power law", "Schechter"]
    assert "3.50" in labels[2]
    assert len(ax.texts) == 0


# =============================================================================
# distribution
# =============================================================================


def test_distribution(radius, bins):
    _, ax = plt.subplots()
    out = plots.distribution(radius, bins, VOLUME, label="sample")
    assert out is ax
    expected = vsf(radius, bins, VOLUME)
    np.testing.assert_array_equal(ax.lines[0].get_ydata(), expected.vsf)
    assert ax.lines[0].get_label() == "sample"


def test_distribution_with_shot_noise(radius, bins, quiet):
    _, ax = plt.subplots()
    plots.distribution(
        radius, bins, VOLUME, ax=ax, shot_noise=True, fit_kws={"n_tail": 4}
    )
    expected = vsf(radius, bins, VOLUME, shot_noise=True, n_tail=4)
    assert len(ax.lines) == 4
    np.testing.assert_allclose(
        ax.lines[3].get_xdata()[0], expected.shot_noise_radius
    )


def test_distribution_validates_volume(radius, bins):
    with pytest.raises(TypeError):
        plots.distribution(radius, bins, "big")
