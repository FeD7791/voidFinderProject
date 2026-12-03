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
        -> vsf(radius, bins, volume) -> Namespace -> plot_vsf
"""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.binning import BinArray
from voidfindertk.core.frameworks.strategies.radius import (
    integrated_delta_radius,
)
from voidfindertk.core.voids.properties import GlobalProperties, Radius
from voidfindertk.core.voids.properties.radius.distribution import (
    _vsf,
    vsf,
)
from voidfindertk.core.voids.properties.radius.plots import plot_vsf
from voidfindertk.utils.format_outputs import Namespace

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
        np.testing.assert_array_equal(
            radius.filter_by_range((5, 9)), [1, 2, 3]
        )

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


# =============================================================================
# _vsf / vsf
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

    def test_returns_namespace_with_counts_edges_and_mask(self):
        counts = np.array([0, 4, 1, 9, 0])
        with np.errstate(divide="ignore", invalid="ignore"):
            out = _vsf(counts, VOLUME, EDGES)
        assert isinstance(out, Namespace)
        np.testing.assert_array_equal(out.mask, [0, 1, 0, 1, 0])
        np.testing.assert_array_equal(out.counts, [4, 9])
        np.testing.assert_array_equal(out.edges, EDGES)


class TestVSF:

    def test_returns_namespace(self):
        radius = Radius(radius=[1.5] * 4 + [3.0] * 9)
        out = vsf(radius, bins=BinArray(EDGES), volume=VOLUME)
        assert isinstance(out, Namespace)

    def test_histograms_the_radius(self):
        # 4 voids in [1,2), 9 in [2,4), 16 in [8,16)
        values = [1.5] * 4 + [3.0] * 9 + [10.0] * 16
        radius = Radius(radius=values)

        with np.errstate(divide="ignore", invalid="ignore"):
            out = vsf(radius, bins=BinArray(EDGES), volume=VOLUME)

        mids = BinArray(EDGES).mids
        np.testing.assert_allclose(out.bins, mids[[0, 1, 3]])
        expected = np.array([4, 9, 16]) / (
            VOLUME * np.diff(np.log10(EDGES))[[0, 1, 3]]
        )
        np.testing.assert_allclose(out.vsf, np.log10(expected))

    def test_uses_the_given_volume(self):
        values = [3.0] * 9
        out_small = vsf(values, EDGES, volume=1.0)
        out_big = vsf(values, EDGES, volume=1000.0)
        np.testing.assert_allclose(out_small.vsf - out_big.vsf, 3.0)

    @pytest.mark.parametrize(
        "bins", [list(EDGES), tuple(EDGES), EDGES, BinArray(EDGES)]
    )
    def test_bins_accept_any_iterable(self, bins):
        values = [1.5] * 4 + [3.0] * 9
        with np.errstate(divide="ignore", invalid="ignore"):
            out = vsf(values, bins, VOLUME)
        np.testing.assert_allclose(out.bins, BinArray(EDGES).mids[[0, 1]])

    @pytest.mark.parametrize(
        "bins, error", [(5, TypeError), ([1.0], ValueError), ([], ValueError)]
    )
    def test_bins_need_at_least_two_edges(self, bins, error):
        with pytest.raises(error):
            vsf([3.0] * 9, bins, VOLUME)

    @pytest.mark.parametrize(
        "volume, error",
        [
            (0.0, ValueError),
            (-1.0, ValueError),
            ("1", TypeError),
            (True, TypeError),
        ],
    )
    def test_volume_is_validated(self, volume, error):
        with pytest.raises(error):
            vsf([3.0] * 9, EDGES, volume)


@pytest.fixture(scope="module")
def gamma_radius():
    return np.random.default_rng(0).gamma(3, 4, 20000) + 1.0


class TestShotNoise:

    @pytest.fixture
    def radius(self, gamma_radius):
        return gamma_radius

    @pytest.fixture
    def bins(self):
        return np.geomspace(2.0, 40.0, 20)

    def test_without_shot_noise_there_is_no_fit(self, radius, bins):
        out = vsf(radius, bins, VOLUME)
        assert not hasattr(out, "shot_noise_radius")

    def test_adds_the_fit_to_the_vsf(self, radius, bins):
        plain = vsf(radius, bins, VOLUME)
        with np.errstate(divide="ignore", invalid="ignore"):
            out = vsf(radius, bins, VOLUME, shot_noise=True)

        # the VSF itself is unchanged
        for name in ("bins", "vsf", "err_pos", "err_neg", "counts"):
            np.testing.assert_array_equal(
                getattr(out, name), getattr(plain, name)
            )
        assert out.power_law.shape == out.schechter.shape == out.bins.shape
        assert len(out.power_law_params) == 2
        assert len(out.schechter_params) == 3
        assert bins[0] < out.shot_noise_radius < bins[-1]

    def test_both_fits_meet_at_the_shot_noise_radius(self, radius, bins):
        with np.errstate(divide="ignore", invalid="ignore"):
            out = vsf(radius, bins, VOLUME, shot_noise=True)
        log_r = np.log10(out.shot_noise_radius)
        a, alpha = out.power_law_params
        n_star, r_star, alpha_s = out.schechter_params
        r = 10**log_r
        pwl = np.log10(a * r**alpha)
        sch = np.log10(
            (n_star / r_star) * (r / r_star) ** alpha_s * np.exp(-r / r_star)
        )
        assert abs(pwl - sch) < 0.01

    @pytest.mark.parametrize(
        "bins", [[2.0, 4.0, 8.0], [2.0, 4.0, 8.0, 16.0, 32.0], [100.0, 200.0]]
    )
    def test_a_fit_that_fails_returns_the_vsf_with_none(self, radius, bins):
        plain = vsf(radius, bins, VOLUME)
        with np.errstate(divide="ignore", invalid="ignore"):
            with pytest.warns(
                UserWarning, match="Shot-noise radius not found"
            ):
                out = vsf(radius, bins, VOLUME, shot_noise=True)

        np.testing.assert_array_equal(out.vsf, plain.vsf)
        for name in (
            "shot_noise_radius",
            "power_law",
            "schechter",
            "power_law_params",
            "schechter_params",
        ):
            assert getattr(out, name) is None

    def test_a_failed_fit_plots_only_the_vsf(self, radius):
        with np.errstate(divide="ignore", invalid="ignore"):
            with pytest.warns(UserWarning):
                out = vsf(radius, [2.0, 4.0, 8.0], VOLUME, shot_noise=True)
        _, ax = plt.subplots()
        plot_vsf(out, ax=ax)
        assert len(ax.lines) == 1


# =============================================================================
# plot_vsf
# =============================================================================


class TestPlotVSF:

    @pytest.fixture
    def profile(self):
        return _vsf(np.array([4, 9, 16, 25, 100]), VOLUME, BinArray(EDGES))

    def test_plots_on_current_axis_by_default(self, profile):
        fig, ax = plt.subplots()
        assert plot_vsf(profile) is ax

    def test_plots_on_given_axis(self, profile):
        _, (ax1, ax2) = plt.subplots(1, 2)
        out = plot_vsf(profile, ax=ax2)
        assert out is ax2
        assert len(ax1.lines) == 0

    def test_line_is_vsf_vs_bins(self, profile):
        ax = plot_vsf(profile)
        (line,) = ax.lines
        np.testing.assert_allclose(line.get_xdata(), profile.bins)
        np.testing.assert_allclose(line.get_ydata(), profile.vsf)

    def test_error_band(self, profile):
        ax = plot_vsf(profile)
        (band,) = ax.collections
        verts = band.get_paths()[0].vertices
        y_upper = profile.vsf + profile.err_pos
        y_lower = profile.vsf - profile.err_neg
        assert np.isclose(verts[:, 1].max(), y_upper.max())
        assert np.isclose(verts[:, 1].min(), y_lower.min())

    def test_forwards_plot_kwargs(self, profile):
        ax = plot_vsf(profile, color="red", label="my vsf")
        (line,) = ax.lines
        assert line.get_color() == "red"
        assert line.get_label() == "my vsf"

    def test_axis_labels(self, profile):
        ax = plot_vsf(profile)
        assert "R_V" in ax.get_xlabel()
        assert "log_{10}" in ax.get_ylabel()

    def test_draws_the_shot_noise_fit(self):
        radius = np.random.default_rng(0).gamma(3, 4, 20000) + 1.0
        with np.errstate(divide="ignore", invalid="ignore"):
            profile = vsf(
                radius, np.geomspace(2.0, 40.0, 20), VOLUME, shot_noise=True
            )
        _, ax = plt.subplots()
        plot_vsf(profile, ax=ax)
        # vsf, power law, Schechter and the vertical line
        assert len(ax.lines) == 4
        np.testing.assert_allclose(
            ax.lines[-1].get_xdata(), profile.shot_noise_radius
        )


# =============================================================================
# WORKFLOW
# =============================================================================


def test_radius_to_vsf_plot_workflow(make_void_distances):
    """From tracer distances to the VSF plot, through GlobalProperties."""
    rng = np.random.default_rng(42)
    true_radius = rng.uniform(5.0, 25.0, size=200)

    # 1) radius from the integrated density contrast
    rad = integrated_delta_radius(
        distances=[
            make_void_distances(r, n_tracers=3000) for r in true_radius
        ],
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
    out = vsf(props.radius, bins=bins, volume=VOLUME)
    assert isinstance(out, Namespace)
    assert len(out.bins) > 0
    assert np.all((out.bins > 8.0 / 1.5) & (out.bins < 40.0))

    # counts are recovered from the VSF
    counts, _ = np.histogram(props.radius, bins=bins)
    width = np.diff(np.log10(bins.values))
    keep = counts > 1
    np.testing.assert_allclose(
        10**out.vsf * VOLUME * width[keep], counts[keep]
    )

    # 5) plot
    fig, ax = plt.subplots()
    plot_vsf(out, ax=ax, label="VSF")
    (line,) = ax.lines
    np.testing.assert_allclose(line.get_xdata(), out.bins)
    assert len(ax.collections) == 1
