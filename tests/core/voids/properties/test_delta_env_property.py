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

"""Tests for the DeltaEnv property and its Void Environment Function."""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.binning import BinArray
from voidfindertk.core.voids.properties import DeltaEnv
from voidfindertk.core.voids.properties.denv.distribution import _vef, vef
from voidfindertk.core.voids.properties.denv.plots import plot_vef
from voidfindertk.utils.format_outputs import Namespace

# =============================================================================
# CONSTANTS
# =============================================================================

VOLUME = 1000.0**3
EDGES = np.array([-1.0, -0.5, 0.0, 0.25, 0.5, 1.0])


# =============================================================================
# DeltaEnv
# =============================================================================


class TestDeltaEnv:

    @pytest.fixture
    def denv(self):
        return DeltaEnv(denv=[-0.8, -0.3, 0.1, 0.4, 0.9])

    def test_values(self, denv):
        assert isinstance(denv.denv, np.ndarray)
        assert len(denv) == 5
        assert denv.entropy_analysis is None

    def test_filter_keeps_analysis_and_update_drops_it(self):
        denv = DeltaEnv(denv=[0.1, 0.2, 0.3], entropy_analysis="analysis")
        assert denv.filter_by_index([0]).entropy_analysis == "analysis"
        denv.update(DeltaEnv(denv=[0.4]))
        np.testing.assert_array_equal(denv.denv, [0.1, 0.2, 0.3, 0.4])
        assert denv.entropy_analysis is None

    def test_filter_by_range_and_index(self, denv):
        idx = denv.filter_by_range((-0.5, 0.5))
        sub = denv.filter_by_index(idx)
        assert isinstance(sub, DeltaEnv)
        np.testing.assert_array_equal(sub.denv, [-0.3, 0.1, 0.4])


# =============================================================================
# _vef / vef
# =============================================================================


class TestVEFComputation:

    def test_matches_analytic_values(self):
        counts = np.array([4, 9, 16, 25, 100])
        out = _vef(counts, VOLUME, BinArray(EDGES))

        vef = counts / (VOLUME * np.diff(EDGES))
        np.testing.assert_allclose(out.vef, np.log10(vef))
        np.testing.assert_allclose(
            out.err_pos, np.log10(1 + 1 / np.sqrt(counts))
        )
        np.testing.assert_allclose(
            out.err_neg, -np.log10(1 - 1 / np.sqrt(counts))
        )
        np.testing.assert_allclose(out.bins, BinArray(EDGES).mids)

    def test_drops_invalid_bins(self):
        counts = np.array([0, 4, 1, 9, 0])
        with np.errstate(divide="ignore", invalid="ignore"):
            out = _vef(counts, VOLUME, BinArray(EDGES))
        np.testing.assert_allclose(out.bins, BinArray(EDGES).mids[[1, 3]])
        assert out.vef.shape == out.err_pos.shape == out.err_neg.shape == (2,)

    def test_returns_namespace_with_counts_edges_and_mask(self):
        counts = np.array([0, 4, 1, 9, 0])
        with np.errstate(divide="ignore", invalid="ignore"):
            out = _vef(counts, VOLUME, EDGES)
        assert isinstance(out, Namespace)
        np.testing.assert_array_equal(out.mask, [0, 1, 0, 1, 0])
        np.testing.assert_array_equal(out.counts, [4, 9])
        np.testing.assert_array_equal(out.edges, EDGES)


class TestVEF:

    def test_histograms_denv(self):
        values = [-0.7] * 4 + [-0.2] * 9 + [0.7] * 16
        denv = DeltaEnv(denv=values)
        with np.errstate(divide="ignore", invalid="ignore"):
            out = vef(denv, bins=list(EDGES), volume=VOLUME)

        assert isinstance(out, Namespace)
        np.testing.assert_allclose(out.bins, BinArray(EDGES).mids[[0, 1, 4]])
        expected = np.array([4, 9, 16]) / (VOLUME * np.diff(EDGES)[[0, 1, 4]])
        np.testing.assert_allclose(out.vef, np.log10(expected))

    def test_bins_need_at_least_two_edges(self):
        with pytest.raises(ValueError):
            vef([0.1] * 9, bins=[0.0], volume=VOLUME)


# =============================================================================
# plot_vef
# =============================================================================


class TestPlotVEF:

    @pytest.fixture
    def profile(self):
        return _vef(np.array([4, 9, 16, 25, 100]), VOLUME, BinArray(EDGES))

    def test_line_and_band(self, profile):
        fig, ax = plt.subplots()
        out = plot_vef(profile, ax=ax, color="k")
        assert out is ax
        (line,) = ax.lines
        np.testing.assert_allclose(line.get_xdata(), profile.bins)
        np.testing.assert_allclose(line.get_ydata(), profile.vef)
        assert len(ax.collections) == 1
        assert r"Delta_{\rm env}" in ax.get_xlabel()
