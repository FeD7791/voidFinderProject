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

"""Tests for the Radius property and its Void Size Function.

The workflow covered here is:

    tracer distances -> integrated_delta_radius -> Radius
        -> Radius.distribution(BinArray, volume) -> VoidSizeFunction -> plot

``Radius.analysis_distribution`` is intentionally not tested: it is going to
be moved to ``VoidSizeFunction``.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.binning import BinArray
from voidfindertk.core.voids.properties import (
    GlobalProperties,
    Radius,
    integrated_delta_radius,
)
from voidfindertk.core.voids.properties.radius.radius import (
    VoidSizeFunction,
    _vsf,
)


# =============================================================================
# CONSTANTS
# =============================================================================

VOLUME = 1000.0**3
EDGES = np.array([1.0, 2.0, 4.0, 8.0, 16.0, 32.0])


# =============================================================================
# integrated_delta_radius
# =============================================================================


class TestIntegratedDeltaRadius:

    @pytest.mark.parametrize("void_radius", [5.0, 10.0, 20.0])
    def test_recovers_analytic_radius(self, make_void_distances, void_radius):
        # delta(r) = -(R/r)^3 crosses the threshold at R * (-thr)^(-1/3)
        threshold = -0.8
        expected = void_radius * (-threshold) ** (-1 / 3)

        radius = integrated_delta_radius(
            distances=[make_void_distances(void_radius, n_tracers=20000)],
            delta_threshold=threshold,
            mean_dens=1.0,
        )

        assert radius.shape == (1,)
        np.testing.assert_allclose(radius[0], expected, rtol=1e-2)

    def test_one_radius_per_void(self, make_void_distances):
        distances = [make_void_distances(r) for r in (4.0, 6.0, 8.0)]
        radius = integrated_delta_radius(
            distances=distances, delta_threshold=-0.8, mean_dens=1.0
        )
        assert radius.shape == (3,)
        assert np.all(np.diff(radius) > 0)

    def test_does_not_depend_on_tracer_order(self, make_void_distances):
        dist = make_void_distances(10.0)
        shuffled = np.random.default_rng(0).permutation(dist)
        r1 = integrated_delta_radius([dist], -0.8, 1.0)
        r2 = integrated_delta_radius([shuffled], -0.8, 1.0)
        np.testing.assert_array_equal(r1, r2)

    def test_nan_when_threshold_never_reached(self, make_void_distances):
        # The profile never goes below -0.99 once r is past the first tracer
        radius = integrated_delta_radius(
            distances=[make_void_distances(1.0)],
            delta_threshold=-0.99999,
            mean_dens=1.0,
        )
        assert np.isnan(radius[0])

    def test_distances_must_be_a_list(self, make_void_distances):
        with pytest.raises(ValueError):
            integrated_delta_radius(
                distances=np.array([make_void_distances(5.0)]),
                delta_threshold=-0.8,
                mean_dens=1.0,
            )

    def test_threshold_must_be_float(self, make_void_distances):
        with pytest.raises(ValueError):
            integrated_delta_radius(
                distances=[make_void_distances(5.0)],
                delta_threshold=-1,
                mean_dens=1.0,
            )


# =============================================================================
# Radius
# =============================================================================


class TestRadius:

    @pytest.fixture
    def radius(self):
        return Radius(radius=[3.0, 5.0, 7.0, 9.0, 11.0])

    def test_converts_input_to_array(self, radius):
        assert isinstance(radius.radius, np.ndarray)
        np.testing.assert_array_equal(radius.radius, [3, 5, 7, 9, 11])
        assert len(radius) == 5

    def test_behaves_like_numpy_array(self, radius):
        assert radius.max() == 11.0
        assert radius.mean() == 7.0
        np.testing.assert_array_equal(np.asarray(radius), radius.radius)
        np.testing.assert_array_equal(np.sqrt(radius), np.sqrt(radius.radius))
        np.testing.assert_array_equal(
            np.greater(radius, 6), [False, False, True, True, True]
        )

    def test_filter_by_range_is_inclusive(self, radius):
        np.testing.assert_array_equal(radius.filter_by_range((5, 9)), [1, 2, 3])

    def test_filter_by_bins(self, radius):
        idx = radius.filter_by_bins(BinArray([0, 6, 10, 20]))
        assert [list(i) for i in idx] == [[0, 1], [2, 3], [4]]

    def test_filter_by_index_returns_new_radius(self, radius):
        sub = radius.filter_by_index(np.array([0, 4]))
        assert isinstance(sub, Radius)
        np.testing.assert_array_equal(sub.radius, [3, 11])
        # original untouched
        assert len(radius) == 5

    def test_update_concatenates(self, radius):
        radius.update(Radius(radius=[13.0]))
        np.testing.assert_array_equal(radius.radius, [3, 5, 7, 9, 11, 13])

    def test_update_rejects_other_types(self, radius):
        with pytest.raises(ValueError):
            radius.update(np.array([1.0]))


# =============================================================================
# _vsf / Radius.distribution
# =============================================================================


def _expected_vsf(counts, edges, volume):
    counts = np.asarray(counts, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        vsf = counts / (volume * np.diff(np.log10(edges)))
        rel = 1 / np.sqrt(counts)
        return np.log10(vsf), np.log10(1 + rel), -np.log10(1 - rel)


class TestVSFComputation:

    def test_matches_analytic_values(self):
        counts = np.array([4, 9, 16, 25, 100])
        out = _vsf(counts, VOLUME, BinArray(EDGES))

        vsf, err_pos, err_neg = _expected_vsf(counts, EDGES, VOLUME)
        np.testing.assert_allclose(out.vsf, vsf)
        np.testing.assert_allclose(out.err_pos, err_pos)
        np.testing.assert_allclose(out.err_neg, err_neg)
        np.testing.assert_allclose(out.bins, BinArray(EDGES).mids)

    def test_drops_empty_and_single_count_bins(self):
        # 0 -> vsf = 0 ; 1 -> err_neg = inf. Both must be removed.
        counts = np.array([0, 4, 1, 9, 0])
        with np.errstate(divide="ignore", invalid="ignore"):
            out = _vsf(counts, VOLUME, BinArray(EDGES))

        mids = BinArray(EDGES).mids
        np.testing.assert_allclose(out.bins, mids[[1, 3]])
        assert out.vsf.shape == out.err_pos.shape == out.err_neg.shape == (2,)
        vsf, err_pos, err_neg = _expected_vsf(counts, EDGES, VOLUME)
        np.testing.assert_allclose(out.vsf, vsf[[1, 3]])
        np.testing.assert_allclose(out.err_pos, err_pos[[1, 3]])
        np.testing.assert_allclose(out.err_neg, err_neg[[1, 3]])

    def test_outputs_are_aligned(self):
        counts = np.array([0, 4, 1, 9, 50])
        with np.errstate(divide="ignore", invalid="ignore"):
            out = _vsf(counts, VOLUME, BinArray(EDGES))
        n = len(out.bins)
        assert len(out.vsf) == len(out.err_pos) == len(out.err_neg) == n
        assert np.all(np.isfinite(out.vsf))
        assert np.all(out.err_pos > 0) and np.all(out.err_neg > 0)

    def test_all_bins_empty(self):
        with np.errstate(divide="ignore", invalid="ignore"):
            out = _vsf(np.zeros(5), VOLUME, BinArray(EDGES))
        assert len(out.bins) == len(out.vsf) == 0

    def test_has_no_mask_nor_bins_scheeme(self):
        out = _vsf(np.array([4, 9, 16, 25, 100]), VOLUME, BinArray(EDGES))
        assert not hasattr(out, "mask")
        assert not hasattr(out, "bins_scheeme")


class TestRadiusDistribution:

    def test_returns_void_size_function(self):
        radius = Radius(radius=[1.5] * 4 + [3.0] * 9)
        out = radius.distribution(bins=BinArray(EDGES), volume=VOLUME)
        assert isinstance(out, VoidSizeFunction)

    def test_histograms_the_radius(self):
        # 4 voids in [1,2), 9 in [2,4), 16 in [8,16)
        values = [1.5] * 4 + [3.0] * 9 + [10.0] * 16
        radius = Radius(radius=values)

        with np.errstate(divide="ignore", invalid="ignore"):
            out = radius.distribution(bins=BinArray(EDGES), volume=VOLUME)

        mids = BinArray(EDGES).mids
        np.testing.assert_allclose(out.bins, mids[[0, 1, 3]])
        vsf = np.array([4, 9, 16]) / (
            VOLUME * np.diff(np.log10(EDGES))[[0, 1, 3]]
        )
        np.testing.assert_allclose(out.vsf, np.log10(vsf))

    def test_uses_the_given_volume(self):
        values = [3.0] * 9
        out_small = Radius(radius=values).distribution(
            BinArray(EDGES), volume=1.0
        )
        out_big = Radius(radius=values).distribution(
            BinArray(EDGES), volume=1000.0
        )
        np.testing.assert_allclose(out_small.vsf - out_big.vsf, 3.0)

    def test_bins_must_be_bin_array(self):
        radius = Radius(radius=[3.0] * 9)
        with pytest.raises(ValueError):
            radius.distribution(bins=EDGES, volume=VOLUME)

    @pytest.mark.parametrize(
        "volume, error",
        [(0.0, ValueError), (-1.0, ValueError), ("1", TypeError),
         (True, TypeError)],
    )
    def test_volume_is_validated(self, volume, error):
        with pytest.raises(error):
            Radius(radius=[3.0] * 9).distribution(BinArray(EDGES), volume)


# =============================================================================
# VoidSizeFunction.plot
# =============================================================================


class TestVoidSizeFunctionPlot:

    @pytest.fixture
    def vsf(self):
        return _vsf(np.array([4, 9, 16, 25, 100]), VOLUME, BinArray(EDGES))

    def test_plots_on_current_axis_by_default(self, vsf):
        fig, ax = plt.subplots()
        assert vsf.plot() is ax

    def test_plots_on_given_axis(self, vsf):
        _, (ax1, ax2) = plt.subplots(1, 2)
        out = vsf.plot(ax=ax2)
        assert out is ax2
        assert len(ax1.lines) == 0

    def test_line_is_vsf_vs_bins(self, vsf):
        ax = vsf.plot()
        (line,) = ax.lines
        np.testing.assert_allclose(line.get_xdata(), vsf.bins)
        np.testing.assert_allclose(line.get_ydata(), vsf.vsf)

    def test_error_band(self, vsf):
        ax = vsf.plot()
        (band,) = ax.collections
        verts = band.get_paths()[0].vertices
        y_upper = vsf.vsf + vsf.err_pos
        y_lower = vsf.vsf - vsf.err_neg
        assert np.isclose(verts[:, 1].max(), y_upper.max())
        assert np.isclose(verts[:, 1].min(), y_lower.min())

    def test_forwards_plot_kwargs(self, vsf):
        ax = vsf.plot(color="red", label="my vsf")
        (line,) = ax.lines
        assert line.get_color() == "red"
        assert line.get_label() == "my vsf"

    def test_axis_labels(self, vsf):
        ax = vsf.plot()
        assert "R_v" in ax.get_xlabel()
        assert "log_{10}" in ax.get_ylabel()


# =============================================================================
# WORKFLOW
# =============================================================================


def test_radius_to_vsf_plot_workflow(make_void_distances):
    """From tracer distances to the VSF plot, through GlobalProperties."""
    rng = np.random.default_rng(42)
    true_radius = rng.uniform(5.0, 25.0, size=200)

    # 1) radius from the integrated density contrast
    rad = integrated_delta_radius(
        distances=[make_void_distances(r, n_tracers=3000) for r in true_radius],
        delta_threshold=-0.9,
        mean_dens=1.0,
    )
    assert np.all(np.isfinite(rad))

    # 2) register it as a property
    props = GlobalProperties()
    props.radius = Radius(radius=rad)
    assert len(props) == 200

    # 3) keep only part of the catalogue
    idx = props.radius.filter_by_range((8.0, 30.0))
    props = props.filter_by_index(idx)
    assert len(props) == len(idx) < 200
    assert props.radius.min() >= 8.0

    # 4) void size function
    bins = BinArray(np.geomspace(5.0, 40.0, 8))
    vsf = props.radius.distribution(bins=bins, volume=VOLUME)
    assert isinstance(vsf, VoidSizeFunction)
    assert len(vsf.bins) > 0
    assert np.all((vsf.bins > 8.0 / 1.5) & (vsf.bins < 40.0))

    # counts are recovered from the VSF
    counts, _ = np.histogram(props.radius, bins=bins)
    width = np.diff(np.log10(bins.values))
    keep = counts > 1
    np.testing.assert_allclose(
        10**vsf.vsf * VOLUME * width[keep], counts[keep]
    )

    # 5) plot
    fig, ax = plt.subplots()
    vsf.plot(ax=ax, label="VSF")
    (line,) = ax.lines
    np.testing.assert_allclose(line.get_xdata(), vsf.bins)
    assert len(ax.collections) == 1
