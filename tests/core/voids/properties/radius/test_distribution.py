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

"""Tests for voidfindertk.core.voids.properties.radius.distribution."""

# =============================================================================
# IMPORTS
# =============================================================================

import warnings

import numpy as np

import pytest

from scipy.optimize import brentq

from voidfindertk.core.binning import BinArray
from voidfindertk.core.voids.properties.radius import distribution as dist
from voidfindertk.core.voids.properties.radius.radius import Radius
from voidfindertk.utils.format_outputs import Namespace

# =============================================================================
# CONSTANTS AND FIXTURES
# =============================================================================

VOLUME = 1.0e6

PWL = (1.0e-3, 2.0)  # a, alpha
SCH = (0.05, 5.0, -1.0)  # n_star, r_star, alpha


@pytest.fixture(scope="module")
def gamma_radius():
    return np.random.default_rng(0).gamma(3, 4, 20000) + 1.0


@pytest.fixture(scope="module")
def gamma_vsf(gamma_radius):
    return dist.vsf(gamma_radius, np.geomspace(2.0, 40.0, 20), VOLUME)


@pytest.fixture
def quiet():
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        yield


# =============================================================================
# MODEL FUNCTIONS
# =============================================================================


def test_schechter_radius():
    log_r = np.array([0.0, 0.5, 1.0])
    r = 10**log_r
    n_star, r_star, alpha = SCH
    expected = np.log10(
        (n_star / r_star) * (r / r_star) ** alpha * np.exp(-r / r_star)
    )
    np.testing.assert_allclose(dist._schechter_radius(log_r, *SCH), expected)


def test_power_law():
    log_r = np.array([0.0, 1.0, 2.0])
    np.testing.assert_allclose(
        dist._power_law(log_r, *PWL), np.log10(1e-3) + 2.0 * log_r
    )


def test_diff_pwr_law_schechter():
    x = np.linspace(0.1, 1.5, 7)
    expected = dist._power_law(x, *PWL) - dist._schechter_radius(x, *SCH)
    np.testing.assert_allclose(
        dist._diff_pwr_law_schechter(
            x=x,
            a=PWL[0],
            alpha_pwr=PWL[1],
            n_star=SCH[0],
            r_star=SCH[1],
            alpha_sch=SCH[2],
        ),
        expected,
    )


def test_schechter_initial_estimation():
    rad = np.linspace(0.2, 1.4, 12)
    vsf = dist._schechter_radius(rad, *SCH)
    n_star, r_star, alpha = dist._schechter_initial_estimation(
        rad, vsf, n_tail=4
    )
    r_tail, v_tail = 10 ** rad[-4:], vsf[-4:]
    slope = np.polyfit(rad[-4:], v_tail, 1)[0]
    assert alpha == pytest.approx(slope)
    assert r_star == pytest.approx(np.median(r_tail))
    ri, ni = r_tail[2], 10 ** v_tail[2]
    assert n_star == pytest.approx(
        ni * r_star * (r_star / ri) ** slope * np.exp(ri / r_star)
    )


def test_power_law_initial_estimation_runs():
    rad = np.linspace(0.2, 1.4, 12)
    vsf = dist._power_law(rad, *PWL)
    a, alpha = dist._power_law_initial_estimation(rad, vsf, n=1)
    assert np.isfinite(a) and np.isfinite(alpha)


@pytest.mark.xfail(
    reason=(
        "radius/distribution.py:_power_law_initial_estimation swaps rad and "
        "vsf (slope computed as drad/dvsf), so it does not recover the "
        "parameters of an exact power law"
    ),
    strict=True,
)
def test_power_law_initial_estimation_recovers_a_power_law():
    rad = np.linspace(0.2, 1.4, 12)
    vsf = dist._power_law(rad, *PWL)
    a, alpha = dist._power_law_initial_estimation(rad, vsf, n=0)
    assert alpha == pytest.approx(PWL[1])
    assert a == pytest.approx(PWL[0])


# =============================================================================
# INTERSECTION
# =============================================================================


def _diff(x):
    return dist._power_law(x, *PWL) - dist._schechter_radius(x, *SCH)


def test_pwr_law_schechter_intersection_finds_the_root():
    root = brentq(_diff, 0.1, 1.0)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        x = dist._pwr_law_schechter_intersection(
            root + 0.05, 0.1, *PWL, *SCH, tol=1e-3
        )
    assert x == pytest.approx(root, abs=1e-3)


def test_pwr_law_schechter_intersection_warns_when_far():
    root = brentq(_diff, 0.1, 1.0)
    with pytest.warns(UserWarning, match="No exact intersection"):
        x = dist._pwr_law_schechter_intersection(
            root + 0.5, 0.1, *PWL, *SCH, tol=1e-3
        )
    # the closest point of the interval, at its lower end
    assert x == pytest.approx(root + 0.4, abs=1e-3)


# =============================================================================
# FIT
# =============================================================================


def test_shot_noise_radius_estimation(gamma_vsf, quiet):
    rad = np.log10(gamma_vsf.bins)
    out = dist._shot_noise_radius_estimation(
        rad_=rad, vsf_=gamma_vsf.vsf, r_thresh=rad[8], n_tail=5, n_top=0
    )
    assert out.pwl_popt.shape == (2,)
    assert out.pwl_pcov.shape == (2, 2)
    assert out.sch_popt.shape == (3,)
    assert out.sch_pcov.shape == (3, 3)
    # the Schechter fit follows the large-radius VSF
    tail = dist._schechter_radius(rad[9:], *out.sch_popt)
    np.testing.assert_allclose(tail, gamma_vsf.vsf[9:], atol=0.2)


def test_shot_noise_radius_estimation_error(gamma_vsf, quiet):
    rad = np.log10(gamma_vsf.bins)
    err = dist._shot_noise_radius_estimation_error(
        rad_=rad, vsf_=gamma_vsf.vsf, r_thresh=rad[8], n_top=0, n_tail=5
    )
    assert np.isscalar(err) or np.ndim(err) == 0
    assert err > 0


def test_find_shot_noise_radius(gamma_vsf, quiet):
    rad = np.log10(gamma_vsf.bins)
    out = dist.find_shot_noise_radius(gamma_vsf.vsf, rad)
    assert isinstance(out, Namespace)
    assert rad[0] < out.shot_noise_rad < rad[-1]
    diff = dist._power_law(
        out.shot_noise_rad, *out.power_law_params
    ) - dist._schechter_radius(out.shot_noise_rad, *out.schechter_params)
    assert abs(diff) < 0.01


def test_find_shot_noise_radius_remove_first_n(gamma_vsf, quiet):
    rad = np.log10(gamma_vsf.bins)
    out = dist.find_shot_noise_radius(gamma_vsf.vsf, rad, remove_first_n=2)
    assert rad[2] - 0.1 <= out.shot_noise_rad


def test_find_shot_noise_radius_fails_with_few_bins(quiet):
    with pytest.raises(dist._FIT_ERRORS):
        dist.find_shot_noise_radius([1.0, 0.5, 0.1], [0.1, 0.2, 0.3])


# =============================================================================
# with_shot_noise
# =============================================================================


def _fake_vsf():
    return Namespace(bins=np.array([1.0, 10.0, 100.0]), vsf=np.zeros(3))


def test_with_shot_noise_default_is_the_plain_function():
    func = dist.with_shot_noise(_fake_vsf)
    out = func()
    assert not hasattr(out, "shot_noise_radius")
    assert func.__name__ == "_fake_vsf"


def test_with_shot_noise_adds_the_fit(monkeypatch):
    calls = {}

    def fake_find(**kwargs):
        calls.update(kwargs)
        return Namespace(
            shot_noise_rad=1.0,
            power_law_params=np.array(PWL),
            schechter_params=np.array(SCH),
        )

    monkeypatch.setattr(dist, "find_shot_noise_radius", fake_find)
    plain = _fake_vsf()
    func = dist.with_shot_noise(lambda: plain)
    out = func(shot_noise=True, n_top=1, n_tail=3, remove_first_n=2, tol=0.5)

    np.testing.assert_array_equal(calls["radius"], [0.0, 1.0, 2.0])
    assert (calls["n_top"], calls["n_tail"]) == (1, 3)
    assert (calls["remove_first_n"], calls["tol"]) == (2, 0.5)
    assert out is not plain
    assert not hasattr(plain, "shot_noise_radius")
    assert out.shot_noise_radius == pytest.approx(10.0)
    np.testing.assert_allclose(
        out.power_law, dist._power_law(np.array([0.0, 1.0, 2.0]), *PWL)
    )
    np.testing.assert_allclose(
        out.schechter,
        dist._schechter_radius(np.array([0.0, 1.0, 2.0]), *SCH),
    )
    np.testing.assert_array_equal(out.power_law_params, PWL)
    np.testing.assert_array_equal(out.schechter_params, SCH)


@pytest.mark.parametrize("error", dist._FIT_ERRORS)
def test_with_shot_noise_failed_fit(monkeypatch, error):
    def fake_find(**kwargs):
        raise error("boom")

    monkeypatch.setattr(dist, "find_shot_noise_radius", fake_find)
    func = dist.with_shot_noise(_fake_vsf)
    with pytest.warns(UserWarning, match="Shot-noise radius not found"):
        out = func(shot_noise=True)
    np.testing.assert_array_equal(out.vsf, np.zeros(3))
    for name in (
        "shot_noise_radius",
        "power_law",
        "schechter",
        "power_law_params",
        "schechter_params",
    ):
        assert getattr(out, name) is None


# =============================================================================
# VSF
# =============================================================================


def test_vsf_counts_formula():
    counts = np.array([4, 9, 0, 1, 25])
    edges = np.geomspace(1.0, 32.0, 6)
    with np.errstate(all="ignore"):
        out = dist._vsf(counts, 10.0, edges)
    value = counts / (10.0 * np.diff(np.log10(edges)))
    np.testing.assert_array_equal(out.mask, [True, True, False, False, True])
    np.testing.assert_allclose(out.vsf, np.log10(value[out.mask]))
    err = value[out.mask] / np.sqrt(counts[out.mask])
    np.testing.assert_allclose(
        out.err_pos,
        np.log10(value[out.mask] + err) - np.log10(value[out.mask]),
    )
    np.testing.assert_allclose(
        out.err_neg,
        np.log10(value[out.mask]) - np.log10(value[out.mask] - err),
    )
    np.testing.assert_allclose(out.bins, BinArray(edges).mids[out.mask])
    np.testing.assert_array_equal(out.counts, [4, 9, 25])
    np.testing.assert_array_equal(out.edges, edges)


def test_vsf_histograms_the_radius(gamma_radius):
    bins = np.geomspace(2.0, 40.0, 8)
    out = dist.vsf(Radius(radius=gamma_radius), list(bins), VOLUME)
    counts, _ = np.histogram(gamma_radius, bins=bins)
    np.testing.assert_array_equal(out.counts, counts)
    assert not hasattr(out, "shot_noise_radius")


def test_vsf_with_shot_noise(gamma_radius, gamma_vsf, quiet):
    bins = np.geomspace(2.0, 40.0, 20)
    out = dist.vsf(gamma_radius, bins, VOLUME, shot_noise=True)
    np.testing.assert_array_equal(out.vsf, gamma_vsf.vsf)
    assert bins[0] < out.shot_noise_radius < bins[-1]
    assert out.power_law.shape == out.bins.shape


@pytest.mark.parametrize(
    "volume, error", [(0, ValueError), (-2.0, ValueError), (None, TypeError)]
)
def test_vsf_validates_volume(gamma_radius, volume, error):
    with pytest.raises(error):
        dist.vsf(gamma_radius, [2.0, 4.0], volume)
