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

"""Tests for voidfindertk.core.voids.accessors.correlation_function."""

# =============================================================================
# IMPORTS
# =============================================================================

from types import SimpleNamespace
from unittest import mock

import numpy as np

import pytest

import scipy

from voidfindertk.core.voids.accessors import correlation_function as cf
from voidfindertk.core.voids.accessors import vgcf_plot

# =============================================================================
# FIXTURES
# =============================================================================

_HALF_SIDE = 10.0
_N_PER_VOID = 40000
_N_VOIDS = 3


def _uniform_void_xyz(seed, n_voids=_N_VOIDS, n=_N_PER_VOID, half=_HALF_SIDE):
    """Void-centric positions of an unclustered (Poisson) field."""
    rng = np.random.default_rng(seed)
    xyz = [rng.uniform(-half, half, size=(n, 3)) for _ in range(n_voids)]
    density = n / (2 * half) ** 3
    return xyz, density


def _mu_s_sigma_pi(xyz):
    s = [np.linalg.norm(x, axis=1) for x in xyz]
    mu = [x[:, 2] / d for x, d in zip(xyz, s)]
    sigma = [np.sqrt(x[:, 0] ** 2 + x[:, 1] ** 2) for x in xyz]
    pi = [np.abs(x[:, 2]) for x in xyz]
    return mu, s, sigma, pi


def _build_vgcf(xyz, density, void_radius=None, unit="Mpc"):
    mu, s, sigma, pi = _mu_s_sigma_pi(xyz)
    if void_radius is None:
        void_radius = np.ones(len(xyz))
    return cf.VoidGalaxyCrossCorrFunc(
        mu=mu,
        s=s,
        sigma=sigma,
        pi=pi,
        box_mean_density=density,
        void_radius=void_radius,
        distance_unit=unit,
    )


@pytest.fixture(scope="module")
def uniform_vgcf():
    xyz, density = _uniform_void_xyz(seed=123)
    return _build_vgcf(xyz, density, void_radius=np.array([4.0, 5.0, 6.0]))


# =============================================================================
# UTILS
# =============================================================================


def test_single_2d_dot_product():
    rng = np.random.default_rng(5)
    arr1 = rng.normal(size=(20, 3))
    arr2 = rng.normal(size=(20, 3))
    out = cf.single_2d_dot_product(arr1, arr2)
    expected = np.array([np.sum(a * b) for a, b in zip(arr1, arr2)])
    assert out.shape == (20,)
    np.testing.assert_allclose(out, expected)
    np.testing.assert_allclose(
        cf.single_2d_dot_product(arr1, arr1),
        np.linalg.norm(arr1, axis=1) ** 2,
    )


def test_dr_mu_s_total_volume():
    radius, density = 3.0, 2.5
    mu_bins = np.linspace(-1, 1, 11)
    s_bins = np.linspace(0, radius, 7)
    dr = cf._dr(
        map_="mu_s",
        alpha_bins=mu_bins,
        beta_bins=s_bins,
        box_mean_density=density,
    )
    assert dr.shape == (10, 6)
    np.testing.assert_allclose(dr.sum(), density * 4 / 3 * np.pi * radius**3)
    # Uniform in mu
    np.testing.assert_allclose(dr[0], dr[-1])
    expected = (
        density * 2 * np.pi / 3 * 0.2 * (s_bins[1:] ** 3 - s_bins[:-1] ** 3)
    )
    np.testing.assert_allclose(dr[3], expected)


def test_dr_sigma_pi_total_volume():
    sig_max, pi_max, density = 4.0, 2.0, 0.5
    sigma_bins = np.linspace(0, sig_max, 5)
    pi_bins = np.linspace(0, pi_max, 3)
    dr = cf._dr(
        map_="sigma_pi",
        alpha_bins=sigma_bins,
        beta_bins=pi_bins,
        box_mean_density=density,
    )
    assert dr.shape == (4, 2)
    # Cylinder of radius sig_max and height 2 * pi_max (pi = |z|)
    np.testing.assert_allclose(
        dr.sum(), density * np.pi * sig_max**2 * 2 * pi_max
    )


def test_xi_s_multipoles_constant_monopole():
    mu_bin = np.linspace(-1, 1, 41)
    s_bin = np.linspace(0, 5, 6)
    xi = np.full((40, 5), 0.7)
    xi_l, s_mids = cf._xi_s_multipoles(xi=xi, mu_bin=mu_bin, s_bin=s_bin, n=0)
    np.testing.assert_allclose(xi_l, 0.7)
    np.testing.assert_allclose(s_mids, [0.5, 1.5, 2.5, 3.5, 4.5])

    xi_2, _ = cf._xi_s_multipoles(xi=xi, mu_bin=mu_bin, s_bin=s_bin, n=2)
    np.testing.assert_allclose(xi_2, 0.0, atol=2e-3)


def test_xi_s_multipoles_quadrupole_recovered():
    mu_bin = np.linspace(-1, 1, 201)
    mu_mids = 0.5 * (mu_bin[1:] + mu_bin[:-1])
    s_bin = np.linspace(0, 3, 4)
    amp = np.array([1.0, 2.0, 3.0])
    xi = scipy.special.legendre(2)(mu_mids)[:, None] * amp[None, :]
    xi_2, _ = cf._xi_s_multipoles(xi=xi, mu_bin=mu_bin, s_bin=s_bin, n=2)
    xi_0, _ = cf._xi_s_multipoles(xi=xi, mu_bin=mu_bin, s_bin=s_bin, n=0)
    np.testing.assert_allclose(xi_2, amp, rtol=1e-3)
    np.testing.assert_allclose(xi_0, 0.0, atol=1e-4)


def test_stacked_histogram_2d():
    alpha = [np.array([0.1, 0.2, 0.9]), np.array([0.5, 0.6])]
    beta = [np.array([1.0, 3.0, 3.5]), np.array([0.5, 2.5])]
    hist, abins, bbins = cf.stacked_histogram_2d(
        alpha=alpha,
        beta=beta,
        alpha_bins=[0.0, 0.5, 1.0],
        beta_bins=[0.0, 2.0, 4.0],
        a_range=None,
        b_range=None,
    )
    assert len(hist) == 2
    np.testing.assert_array_equal(hist[0], [[1, 1], [0, 1]])
    np.testing.assert_array_equal(hist[1], [[0, 0], [1, 1]])
    assert abins.shape == (2, 3)
    assert bbins.shape == (2, 3)
    np.testing.assert_allclose(abins[1], [0.0, 0.5, 1.0])


def test_stacked_histogram_2d_with_range():
    alpha = [np.array([0.1, 0.2, 0.9, 5.0])]
    beta = [np.array([1.0, 3.0, 3.5, 1.0])]
    hist, abins, bbins = cf.stacked_histogram_2d(
        alpha=alpha,
        beta=beta,
        alpha_bins=2,
        beta_bins=2,
        a_range=[0.0, 1.0],
        b_range=[0.0, 4.0],
    )
    np.testing.assert_allclose(abins[0], [0.0, 0.5, 1.0])
    np.testing.assert_allclose(bbins[0], [0.0, 2.0, 4.0])
    # The point at alpha=5 is out of range
    assert hist[0].sum() == 3


def test_histogram2d_ranges_scaled_by_radius():
    alpha = [np.array([1.0, 3.0]), np.array([1.0, 3.0])]
    beta = [np.array([0.5, 0.5]), np.array([0.5, 0.5])]
    hist, abins, bbins = cf.histogram2d(
        alpha=alpha,
        beta=beta,
        alpha_bins=2,
        beta_bins=1,
        a_range=[0.0, 1.0],
        b_range=[0.0, 1.0],
        rad=[2.0, 4.0],
    )
    np.testing.assert_allclose(abins[0], [0.0, 1.0, 2.0])
    np.testing.assert_allclose(abins[1], [0.0, 2.0, 4.0])
    np.testing.assert_allclose(bbins[1], [0.0, 4.0])
    # First void: alpha=3 out of range [0, 2]
    assert hist[0].sum() == 1
    np.testing.assert_array_equal(hist[1][:, 0], [1, 1])


# =============================================================================
# CLASS
# =============================================================================


def test_properties_and_repr(uniform_vgcf):
    v = uniform_vgcf
    assert len(v.mu) == len(v.s) == len(v.sigma) == len(v.pi) == 3
    np.testing.assert_allclose(v.void_radius, [4.0, 5.0, 6.0])
    assert v.distance_unit == "Mpc"
    assert v.box_mean_density == pytest.approx(_N_PER_VOID / 20.0**3)
    r = repr(v)
    assert r.startswith("<VoidGalaxyCrossCorrFunc")
    assert "xi_mu_s" in r
    assert isinstance(v.plot, vgcf_plot.VGCFEstimatorPlotter)


def test_xi_mu_s_unclustered_field_is_zero(uniform_vgcf):
    mu_bins = np.linspace(-1, 1, 5)
    s_bins = np.linspace(2.0, _HALF_SIDE, 5)
    out = uniform_vgcf.xi_mu_s(mu_bins=mu_bins, s_bins=s_bins)
    assert out.xi_single.shape == (3, 4, 4)
    assert out.xi_stacked.shape == (4, 4)
    np.testing.assert_allclose(out.mu_bins, mu_bins)
    np.testing.assert_allclose(out.s_bins, s_bins)
    np.testing.assert_allclose(out.xi_stacked, 0.0, atol=0.08)
    np.testing.assert_allclose(
        out.xi_stacked,
        scipy.ndimage.gaussian_filter(out.xi_single.mean(axis=0), 0.01),
    )


def test_xi_mu_s_index_selection(uniform_vgcf):
    mu_bins = np.linspace(-1, 1, 3)
    s_bins = np.linspace(2.0, _HALF_SIDE, 3)
    full = uniform_vgcf.xi_mu_s(mu_bins=mu_bins, s_bins=s_bins)
    sub = uniform_vgcf.xi_mu_s(
        mu_bins=mu_bins, s_bins=s_bins, index=np.array([0, 2])
    )
    assert sub.xi_single.shape == (2, 2, 2)
    np.testing.assert_allclose(sub.xi_single, full.xi_single[[0, 2]])


@pytest.mark.parametrize(
    "index, error",
    [(5, TypeError), ([0.5, 1.5], ValueError)],
)
def test_xi_mu_s_bad_index(uniform_vgcf, index, error):
    with pytest.raises(error):
        uniform_vgcf.xi_mu_s(
            mu_bins=[-1, 0, 1], s_bins=[2.0, 5.0, 8.0], index=index
        )


def test_xi_mu_s_bins_must_be_iterable(uniform_vgcf):
    with pytest.raises(TypeError, match="mu_bins"):
        uniform_vgcf.xi_mu_s(mu_bins=4, s_bins=[1.0, 2.0])
    with pytest.raises(TypeError, match="s_bins"):
        uniform_vgcf.xi_mu_s(mu_bins=[-1.0, 1.0], s_bins=4)


def test_xi_mu_s_rv_scaling_consistent():
    xyz, density = _uniform_void_xyz(seed=9, n_voids=2, n=20000)
    radius = np.array([2.0, 4.0])
    physical = _build_vgcf(xyz, density, void_radius=radius)
    scaled = _build_vgcf(
        [x / r for x, r in zip(xyz, radius)], density, void_radius=radius
    )
    mu_bins = np.linspace(-1, 1, 3)
    s_bins_rv = np.linspace(0.2, 1.0, 4)

    out_rv = scaled.xi_mu_s(mu_bins=mu_bins, s_bins=s_bins_rv, rv=True)
    single_0 = physical.xi_mu_s(
        mu_bins=mu_bins, s_bins=s_bins_rv * radius[0], index=[0]
    )
    np.testing.assert_allclose(out_rv.xi_single[0], single_0.xi_single[0])
    # Returned bins are in units of the void radius
    np.testing.assert_allclose(out_rv.s_bins, s_bins_rv)


def test_xi_sigma_pi_unclustered_field_is_zero(uniform_vgcf):
    sigma_bins = np.linspace(0.0, 8.0, 5)
    pi_bins = np.linspace(0.0, 8.0, 5)
    out = uniform_vgcf.xi_sigma_pi(sigma_bins=sigma_bins, pi_bins=pi_bins)
    assert out.xi_single.shape == (3, 4, 4)
    np.testing.assert_allclose(out.sigma_bins, sigma_bins)
    np.testing.assert_allclose(out.pi_bins, pi_bins)
    # Small sigma bins are noisy, check the averaged map
    np.testing.assert_allclose(out.xi_stacked[1:], 0.0, atol=0.08)
    sub = uniform_vgcf.xi_sigma_pi(
        sigma_bins=sigma_bins, pi_bins=pi_bins, index=[1]
    )
    np.testing.assert_allclose(sub.xi_single[0], out.xi_single[1])


def test_xi_sigma_pi_rv(uniform_vgcf):
    xyz, density = _uniform_void_xyz(seed=4, n_voids=1, n=20000)
    radius = np.array([5.0])
    scaled = _build_vgcf([xyz[0] / 5.0], density, void_radius=radius)
    physical = _build_vgcf(xyz, density, void_radius=radius)
    bins_rv = np.linspace(0.0, 1.5, 4)
    out_rv = scaled.xi_sigma_pi(sigma_bins=bins_rv, pi_bins=bins_rv, rv=True)
    out = physical.xi_sigma_pi(sigma_bins=bins_rv * 5, pi_bins=bins_rv * 5)
    np.testing.assert_allclose(out_rv.xi_single, out.xi_single)


def test_xi_sigma_pi_bins_must_be_iterable(uniform_vgcf):
    with pytest.raises(TypeError, match="sigma_bins"):
        uniform_vgcf.xi_sigma_pi(sigma_bins=3, pi_bins=[0, 1])
    with pytest.raises(TypeError, match="pi_bins"):
        uniform_vgcf.xi_sigma_pi(sigma_bins=[0, 1], pi_bins=3)


def test_xi_s_multipoles(uniform_vgcf):
    mu_bins = np.linspace(-1, 1, 9)
    s_bins = np.linspace(2.0, _HALF_SIDE, 5)
    out = uniform_vgcf.xi_s_multipoles(n=0, s_bins=s_bins, mu_bins=mu_bins)
    np.testing.assert_allclose(out.s, 0.5 * (s_bins[1:] + s_bins[:-1]))
    assert out.xi_s.shape == (4,)
    np.testing.assert_allclose(out.xi_s, 0.0, atol=0.05)

    xi = uniform_vgcf.xi_mu_s(
        mu_bins=mu_bins, s_bins=s_bins, gaussian_sigma=0.01
    )
    expected, _ = cf._xi_s_multipoles(
        xi=xi.xi_stacked, mu_bin=mu_bins, s_bin=s_bins, n=0
    )
    out_nosmooth = uniform_vgcf.xi_s_multipoles(
        n=0, s_bins=s_bins, mu_bins=mu_bins, g_sigma_1d=1e-3
    )
    np.testing.assert_allclose(out_nosmooth.xi_s, expected)


def test_xi_s_multipoles_bins_must_be_iterable(uniform_vgcf):
    with pytest.raises(TypeError):
        uniform_vgcf.xi_s_multipoles(n=0, s_bins=4, mu_bins=[-1, 1])


def test_interface():
    counts = mock.Mock()
    counts.mu_s.return_value = SimpleNamespace(mu="MU", s="S")
    counts.sigma_pi.return_value = SimpleNamespace(sigma="SIG", pi="PI")
    box = SimpleNamespace(rho_med_=0.25, x=SimpleNamespace(unit="Mpc"))
    radius = np.array([1.0, 2.0])

    with mock.patch.object(cf, "VoidGalaxyCrossCorrFunc") as klass:
        out = cf.interface(counts=counts, box=box, void_radius=radius)

    counts.mu_s.assert_called_once_with(void_radius=radius)
    counts.sigma_pi.assert_called_once_with(void_radius=radius)
    klass.assert_called_once_with(
        mu_s=counts.mu_s.return_value,
        sigma_pi=counts.sigma_pi.return_value,
        box_mean_density=0.25,
        void_radius=radius,
        distance_unit="Mpc",
    )
    assert out is klass.return_value


@pytest.mark.xfail(
    reason=(
        "interface() passes mu_s/sigma_pi keywords that "
        "VoidGalaxyCrossCorrFunc does not accept (it expects mu, s, sigma, "
        "pi) and calls counts.mu_s()/sigma_pi() absent from CountsWrapper"
    ),
    strict=True,
)
def test_interface_builds_vgcf():
    from voidfindertk.core.voids.counters.counter_abc import CountsWrapper

    rng = np.random.default_rng(0)
    xyz = [rng.normal(size=(10, 3)) for _ in range(2)]
    counts = CountsWrapper(
        xyz=xyz,
        dist=[np.linalg.norm(x, axis=1) for x in xyz],
        index=[np.arange(10), np.arange(10)],
    )
    box = SimpleNamespace(rho_med_=0.25, x=SimpleNamespace(unit="Mpc"))
    out = cf.interface(counts=counts, box=box, void_radius=np.ones(2))
    assert isinstance(out, cf.VoidGalaxyCrossCorrFunc)
