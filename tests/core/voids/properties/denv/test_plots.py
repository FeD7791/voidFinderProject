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

"""Tests for voidfindertk.core.voids.properties.denv.plots."""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.voids.properties.denv import plots
from voidfindertk.core.voids.properties.denv.distribution import vef

# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture
def denv():
    return np.random.default_rng(5).uniform(-1.0, 1.0, size=400)


@pytest.fixture
def bins():
    return np.linspace(-1.0, 1.0, 9)


# =============================================================================
# TESTS
# =============================================================================


def test_plot_vef(denv, bins):
    profile = vef(denv, bins, 100.0)
    _, ax = plt.subplots()
    out = plots.plot_vef(profile, ax=ax, color="g")
    assert out is ax
    (line,) = ax.lines
    np.testing.assert_array_equal(line.get_xdata(), profile.bins)
    np.testing.assert_array_equal(line.get_ydata(), profile.vef)
    assert len(ax.collections) == 1  # error band
    assert "Delta" in ax.get_xlabel()
    assert "dN_v" in ax.get_ylabel()
    assert [t.get_text() for t in ax.texts] == ["VEF"]


def test_plot_vef_text_can_be_hidden(denv, bins):
    _, ax = plt.subplots()
    plots.plot_vef(vef(denv, bins, 100.0), ax=ax, text=None)
    assert len(ax.texts) == 0


def test_distribution(denv, bins):
    _, ax = plt.subplots()
    out = plots.distribution(denv, bins, 100.0, label="sample")
    assert out is ax
    expected = vef(denv, bins, 100.0)
    np.testing.assert_array_equal(ax.lines[0].get_ydata(), expected.vef)
    assert ax.lines[0].get_label() == "sample"


def test_distribution_validates_volume(denv, bins):
    with pytest.raises(ValueError):
        plots.distribution(denv, bins, 0.0)
