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

"""Tests for voidfindertk.core.voids.stats.profiles."""

# =============================================================================
# IMPORTS
# =============================================================================

import pickle

import numpy as np

import pytest

from voidfindertk.core.binning import BinArray, BinsScheeme
from voidfindertk.core.voids.stats import profiles
from voidfindertk.core.voids.stats._plots import ProfilePlots
from voidfindertk.core.voids.stats.profiles import Profiles, compute_profiles

# =============================================================================
# HELPERS
# =============================================================================

_RADIAL = BinArray(np.array([0.0, 1.0, 2.0]))
_MU = BinArray(np.array([-1.0, 0.0, 1.0]))
_S = BinArray(np.array([0.0, 1.0, 2.0]))
_SIGMA = BinArray(np.array([0.0, 1.0]))
_PI = BinArray(np.array([0.0, 1.0, 2.0]))

_VELOCITY_NAMES = (
    "sum_vx",
    "sum_vy",
    "sum_vz",
    "sum_vx_2",
    "sum_vy_2",
    "sum_vz_2",
    "sum_rad_v",
)


@pytest.fixture
def bins():
    return BinsScheeme(
        radial_bins=_RADIAL,
        mu_s_bins=(_MU, _S),
        sigma_pi_bins=(_SIGMA, _PI),
    )


def _velocity_sums(frame, n_tracers, rng):
    v = rng.normal(0, 10, n_tracers.shape)
    return {
        f"{frame}_sum_vx": v * n_tracers,
        f"{frame}_sum_vy": 2 * v * n_tracers,
        f"{frame}_sum_vz": -v * n_tracers,
        # second moment: mean^2 + 4 (dispersion 2)
        f"{frame}_sum_vx_2": (v**2 + 4.0) * n_tracers,
        f"{frame}_sum_vy_2": (4 * v**2 + 9.0) * n_tracers,
        f"{frame}_sum_vz_2": (v**2 + 1.0) * n_tracers,
        f"{frame}_sum_rad_v": 3.0 * n_tracers,
    }


def _sums(bins, with_velocities=True):
    rng = np.random.default_rng(0)
    n_tracers = np.array([[2.0, 6.0], [4.0, 8.0]])
    sums = {
        "n_tracers": n_tracers,
        "n_tracers_mu_s": rng.integers(0, 5, (2, 2, 2)).astype(float),
        "n_tracers_sigma_pi": rng.integers(0, 5, (2, 1, 2)).astype(float),
    }
    if with_velocities:
        sums["vf_n_tracers"] = n_tracers
        sums.update(_velocity_sums("obs", n_tracers, rng))
        sums.update(_velocity_sums("vf", n_tracers, rng))
    return sums


# =============================================================================
# HELPERS: NONE CHECKING
# =============================================================================


def test_none_arguments_helper_unwraps_bin_arrays():
    out = profiles._none_arguments_helper([_RADIAL, None, 3])
    np.testing.assert_array_equal(out[0], _RADIAL.values)
    assert out[1:] == [None, 3]


def test_none_cheking_decorator():
    @profiles.none_cheking
    def add(a, b=0):
        return a + b

    assert add(1, b=2) == 3
    assert add(None, b=2) is None
    assert add(1, b=None) is None
    assert add.__name__ == "add"


def test_finite_or_zero():
    assert profiles._finite_or_zero(None) is None
    out = profiles._finite_or_zero(np.array([1.0, np.nan, np.inf, -np.inf]))
    np.testing.assert_array_equal(out, [1.0, 0.0, 0.0, 0.0])


# =============================================================================
# PROFILE HELPERS
# =============================================================================


def test_integrated_density_profile():
    n = np.array([[1.0, 3.0], [0.0, 0.0]])
    volume = np.array([2.0, 6.0])
    n_voids = np.array([1.0, 2.0])
    out = profiles._integrated_density_profile(n, volume, 0.5, n_voids)
    # rho = cumsum(n) / cumsum(volume) = [0.5, 0.5]; / 0.5 - 1 = 0
    np.testing.assert_allclose(out, [[0.0, 0.0], [-1.0, -1.0]])


def test_differential_density_profile_scales_with_n_voids():
    n = np.array([[2.0, 4.0], [2.0, 4.0]])
    volume = np.array([1.0, 2.0])
    n_voids = np.array([1.0, 2.0])
    out = profiles._differential_density_profile(n, volume, 2.0, n_voids)
    np.testing.assert_allclose(out, [[0.0, 0.0], [-0.5, -0.5]])


def test_radial_velocity_profile():
    out = profiles._radial_velocity_profile(
        np.array([[2.0, 4.0]]), np.array([[6.0, -4.0]])
    )
    np.testing.assert_allclose(out, [[3.0, -1.0]])
    assert profiles._radial_velocity_profile(None, np.ones(2)) is None


def test_velocity_dispersion_profile():
    n = np.array([[4.0]])
    values = np.array([1.0, 3.0, 1.0, 3.0])  # mean 2, std 1
    out = profiles._velocity_dispersion_profile(
        n,
        np.array([[values.sum()]]),
        np.array([[0.0]]),
        np.array([[2 * values.sum()]]),
        np.array([[(values**2).sum()]]),
        np.array([[0.0]]),
        np.array([[(4 * values**2).sum()]]),
    )
    np.testing.assert_allclose(np.ravel(out), [1.0, 0.0, 2.0])


def test_velocity_dispersion_profile_none():
    assert profiles._velocity_dispersion_profile(None, *[1] * 6) is None


def test_xi_map():
    n_voids = np.array([1.0, 2.0])
    volume = np.array([[1.0, 2.0]])
    n_tracers = np.array([[[2.0, 2.0]], [[4.0, 8.0]]])
    out = profiles._xi_map(n_voids, n_tracers, volume, 2.0)
    # dr = n_voids * volume * dens
    np.testing.assert_allclose(out, [[[0.0, -0.5]], [[0.0, 0.0]]])


def test_xi_multipoles_of_constant_map():
    xi = np.full((1, 4, 3), 2.0)
    mu_bins = (np.linspace(-1, 1, 5), np.arange(4.0))
    np.testing.assert_allclose(
        profiles._xi_multipoles(0, xi, mu_bins), [[2.0, 2.0, 2.0]]
    )
    np.testing.assert_allclose(
        profiles._xi_multipoles(1, xi, mu_bins), 0.0, atol=1e-12
    )
    np.testing.assert_allclose(
        profiles._xi_multipoles(2, xi, mu_bins), 0.0, atol=1e-12
    )


def test_xi_multipoles_dipole_of_sign_map():
    # xi = sign(mu): dipole = 3/2 * (int_0^1 mu - int_-1^0 mu) = 3/2
    xi = np.array([[[-1.0], [1.0]]])
    out = profiles._xi_multipoles(1, xi, (np.array([-1.0, 0.0, 1.0]), None))
    np.testing.assert_allclose(out, [[1.5]])


# =============================================================================
# COMPUTE PROFILES
# =============================================================================


def test_compute_profiles_all_quantities(bins):
    sums = _sums(bins)
    out = compute_profiles(
        np.array([1, 2]),
        sums,
        bins,
        catalog_mean_dens=1.0,
        property_binning=BinArray(np.array([0.0, 1.0, 2.0])),
        property_name="radius",
    )
    assert isinstance(out, Profiles)
    assert out.property_name == "radius"
    np.testing.assert_array_equal(out.property_binning.values, [0, 1, 2])
    assert out.bins_scheeme is bins

    vol = bins.radial_volume
    expected_diff = sums["n_tracers"] / vol / np.array([[1.0], [2.0]]) - 1
    np.testing.assert_allclose(out.diff_density, expected_diff)
    expected_int = (
        np.cumsum(sums["n_tracers"], axis=1)
        / np.cumsum(vol)
        / np.array([[1.0], [2.0]])
        - 1
    )
    np.testing.assert_allclose(out.integrated_density, expected_int)

    for frame in ("obs_frame", "void_frame"):
        np.testing.assert_allclose(
            getattr(out, f"{frame}_radial_velocity"), 3.0
        )
        np.testing.assert_allclose(
            getattr(out, f"{frame}_velocity_x_dispersion"), 2.0
        )
        np.testing.assert_allclose(
            getattr(out, f"{frame}_velocity_y_dispersion"), 3.0
        )
        np.testing.assert_allclose(
            getattr(out, f"{frame}_velocity_z_dispersion"), 1.0
        )

    assert out.xi_mu_s_map.shape == (2, 2, 2)
    assert out.xi_sigma_pi_map.shape == (2, 1, 2)
    assert np.all(np.isfinite(out.xi_mu_s_map))
    for name in ("monopole_moment", "dipole_moment", "quadrupole_moment"):
        assert getattr(out, name).shape == (2, 2)
    # with 2 equal mu bins the monopole is the mu average of the map
    np.testing.assert_allclose(
        out.monopole_moment, out.xi_mu_s_map.mean(axis=1)
    )


def test_compute_profiles_without_maps(bins):
    out = compute_profiles(np.ones(2), _sums(bins), bins, 1.0, maps=False)
    for name in (
        "xi_mu_s_map",
        "xi_sigma_pi_map",
        "monopole_moment",
        "dipole_moment",
        "quadrupole_moment",
    ):
        assert getattr(out, name) is None
    assert out.property_binning is None
    assert out.property_name is None


def test_compute_profiles_without_velocities(bins):
    out = compute_profiles(
        np.ones(2), _sums(bins, with_velocities=False), bins, 1.0
    )
    assert out.integrated_density is not None
    for name in (
        "obs_frame_radial_velocity",
        "void_frame_radial_velocity",
        "obs_frame_velocity_x_dispersion",
        "obs_frame_velocity_y_dispersion",
        "obs_frame_velocity_z_dispersion",
        "void_frame_velocity_x_dispersion",
        "void_frame_velocity_y_dispersion",
        "void_frame_velocity_z_dispersion",
    ):
        assert getattr(out, name) is None


def test_compute_profiles_empty_group_gives_nan_density_and_zero_maps(bins):
    sums = {k: np.zeros_like(v) for k, v in _sums(bins).items()}
    with np.errstate(all="raise"):
        out = compute_profiles(np.array([0.0, 0.0]), sums, bins, 1.0)
    assert np.all(np.isnan(out.integrated_density))
    np.testing.assert_array_equal(out.xi_mu_s_map, 0.0)
    np.testing.assert_array_equal(out.xi_sigma_pi_map, 0.0)


def test_compute_profiles_only_maps():
    bins = BinsScheeme(mu_s_bins=(_MU, _S))
    sums = {"n_tracers_mu_s": np.ones((1, 2, 2))}
    out = compute_profiles(np.ones(1), sums, bins, 1.0)
    assert out.integrated_density is None
    assert out.xi_sigma_pi_map is None
    assert out.xi_mu_s_map.shape == (1, 2, 2)


# =============================================================================
# PROFILES OBJECT
# =============================================================================


def test_profiles_defaults():
    p = Profiles()
    for name in (
        "integrated_density",
        "diff_density",
        "xi_mu_s_map",
        "bins_scheeme",
        "property_binning",
        "property_name",
    ):
        assert getattr(p, name) is None
    assert isinstance(p.plot, ProfilePlots)
    assert p.plot._stacked_profiles is p


def test_profiles_repr(bins):
    out = compute_profiles(np.ones(2), _sums(bins), bins, 1.0)
    text = repr(out)
    assert "Profiles" in text
    assert "integrated_density" in text


def test_profiles_to_pickle(tmp_path, bins):
    out = compute_profiles(np.ones(2), _sums(bins), bins, 1.0)
    path = tmp_path / "profiles.pkl"
    out.to_pickle(path)
    with open(path, "rb") as f:
        loaded = pickle.load(f)
    assert isinstance(loaded, Profiles)
    np.testing.assert_allclose(
        loaded.integrated_density, out.integrated_density
    )
    np.testing.assert_allclose(loaded.xi_mu_s_map, out.xi_mu_s_map)
    assert loaded.plot._stacked_profiles is loaded
