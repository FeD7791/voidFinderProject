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

"""Tests for voidfindertk.core.voids.stats._plots."""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

import numpy as np

import pytest

from voidfindertk.core.binning import BinArray, BinsScheeme
from voidfindertk.core.voids.stats import _plots
from voidfindertk.core.voids.stats._plots import ProfilePlots
from voidfindertk.core.voids.stats.profiles import compute_profiles

# =============================================================================
# FIXTURES
# =============================================================================

_N_R = 5
_RADIAL = BinArray(np.linspace(0, 50, _N_R + 1))
_MU_S = (BinArray(np.linspace(-1, 1, 5)), BinArray(np.linspace(0, 40, 5)))
_SIGMA_PI = (BinArray(np.linspace(0, 30, 4)), BinArray(np.linspace(0, 40, 5)))
_PROP_BINS = BinArray(np.array([10.0, 20.0, 30.0, 40.0]))

_PROFILE_METHODS = [
    "integrated_density",
    "diff_density",
    "obs_frame_radial_velocity",
    "void_frame_radial_velocity",
    "void_frame_velocity_z_dispersion",
    "obs_frame_velocity_z_dispersion",
    "monopole_moment",
    "dipole_moment",
    "quadrupole_moment",
]


def _sums(n_groups, seed=0):
    rng = np.random.default_rng(seed)
    n = rng.integers(5, 50, (n_groups, _N_R)).astype(float)
    sums = {
        "n_tracers": n,
        "vf_n_tracers": n,
        "n_tracers_mu_s": rng.integers(0, 20, (n_groups, 4, 4)).astype(float),
        "n_tracers_sigma_pi": rng.integers(0, 20, (n_groups, 3, 4)).astype(
            float
        ),
    }
    for frame in ("obs", "vf"):
        for name in (
            "sum_vx",
            "sum_vy",
            "sum_vz",
            "sum_vx_2",
            "sum_vy_2",
            "sum_vz_2",
            "sum_rad_v",
        ):
            values = rng.normal(0, 1, n.shape) * n
            if name.endswith("_2"):
                values = np.abs(values) * 100 + n
            sums[f"{frame}_{name}"] = values
    return sums


@pytest.fixture
def bins():
    return BinsScheeme(
        radial_bins=_RADIAL, mu_s_bins=_MU_S, sigma_pi_bins=_SIGMA_PI
    )


@pytest.fixture
def stacked(bins):
    """Three groups stacked by radius bins."""
    return compute_profiles(
        np.array([2.0, 3.0, 4.0]),
        _sums(3),
        bins,
        catalog_mean_dens=1e-3,
        property_binning=_PROP_BINS,
        property_name="radius",
    )


@pytest.fixture
def single(bins):
    """Four individual voids (no maps)."""
    return compute_profiles(
        np.ones(4), _sums(4, seed=1), bins, 1e-3, maps=False
    )


@pytest.fixture
def one_group(bins):
    return compute_profiles(np.array([5.0]), _sums(1, seed=2), bins, 1e-3)


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


# =============================================================================
# PURE HELPERS
# =============================================================================


def test_group_index():
    xi = np.zeros((3, 2, 2))
    assert _plots._group_index(xi, 2) == 2
    assert _plots._group_index(xi[:1], None) == 0
    with pytest.raises(ValueError, match="3 stacked groups"):
        _plots._group_index(xi, None)


def test_xi_full_mirrors_on_both_axes():
    xi = np.array([[1.0, 2.0], [3.0, 4.0]])
    full = _plots._xi_full(xi)
    assert full.shape == (4, 4)
    expected = np.array(
        [
            [4.0, 3.0, 3.0, 4.0],
            [2.0, 1.0, 1.0, 2.0],
            [2.0, 1.0, 1.0, 2.0],
            [4.0, 3.0, 3.0, 4.0],
        ]
    )
    np.testing.assert_array_equal(full, expected)
    np.testing.assert_array_equal(full, full[::-1])
    np.testing.assert_array_equal(full, full[:, ::-1])
    # the original quarter is the lower right block
    np.testing.assert_array_equal(full[2:, 2:], xi)


# =============================================================================
# CBAR 1D
# =============================================================================


def test_cbar_1d_without_binning_plots_plain_lines():
    _, ax = plt.subplots()
    profile = np.arange(12.0).reshape(3, 4)
    mids = np.arange(4.0)
    out = _plots._cbar_1d_interface(profile, mids, None, ax=ax, lw=3)
    assert out is ax
    assert len(ax.lines) == 3
    assert ax.lines[0].get_linewidth() == 3
    np.testing.assert_array_equal(ax.lines[2].get_ydata(), profile[2])
    assert len(ax.figure.axes) == 1  # no colorbar


def test_cbar_1d_uses_gca_and_index():
    fig, ax = plt.subplots()
    profile = np.arange(12.0).reshape(3, 4)
    out = _plots._cbar_1d_interface(profile, np.arange(4.0), None, index=[1])
    assert out is ax
    assert len(ax.lines) == 1
    np.testing.assert_array_equal(ax.lines[0].get_ydata(), profile[1])


def test_colorbar_plot_colours_and_normalize():
    _, ax = plt.subplots()
    profile = np.ones((3, 2))
    mids = np.array([5.0, 10.0])
    out = _plots._cbar_1d_interface(
        profile,
        mids,
        _PROP_BINS,
        index=[0, 2],
        ax=ax,
        cmap="viridis",
        colorbar_label="R",
        normalize=True,
    )
    assert out is ax
    assert len(ax.lines) == 2
    prop_mids = _PROP_BINS.mids
    np.testing.assert_allclose(ax.lines[0].get_xdata(), mids / prop_mids[0])
    np.testing.assert_allclose(ax.lines[1].get_xdata(), mids / prop_mids[2])
    cmap = plt.get_cmap("viridis")
    np.testing.assert_allclose(ax.lines[0].get_color(), cmap(0.0))
    np.testing.assert_allclose(ax.lines[1].get_color(), cmap(1.0))
    cbar_ax = ax.figure.axes[-1]
    assert cbar_ax is not ax
    assert cbar_ax.get_ylabel() == "R"


# =============================================================================
# CORRELATION MAPS
# =============================================================================


def test_correlation_maps_plain():
    _, ax = plt.subplots()
    a, b = np.arange(3.0), np.arange(4.0) + 1
    xi = np.arange(12.0).reshape(4, 3)
    out = _plots._correlation_maps(a, b, xi, levels=5, ax=ax, kind=None)
    assert out is ax
    assert ax.get_xlim() == (0.0, 2.0)
    assert ax.get_ylim() == (1.0, 4.0)
    assert ax.figure.axes[-1].get_ylabel() == r"$\xi(\mu, s)$"


def test_correlation_maps_symmetric():
    _, ax = plt.subplots()
    a, b = np.array([1.0, 2.0]), np.array([1.0, 3.0])
    xi = np.array([[0.0, 1.0], [2.0, 3.0]])
    _plots._correlation_maps(
        a, b, xi, levels=4, ax=ax, label="L", norm=Normalize(0, 3)
    )
    assert ax.get_xlim() == (-2.0, 2.0)
    assert ax.get_ylim() == (-3.0, 3.0)
    assert ax.figure.axes[-1].get_ylabel() == "L"


def test_correlation_interface_uses_mids():
    _, ax = plt.subplots()
    a_bins = BinArray(np.array([0.0, 2.0, 4.0]))
    b_bins = BinArray(np.array([0.0, 10.0, 20.0]))
    _plots._correlation_interface(
        xi=np.ones((2, 2)) + np.eye(2),
        ax=ax,
        levels=3,
        label="X",
        a_bins=a_bins,
        b_bins=b_bins,
        kind=None,
        norm=None,
    )
    assert ax.get_xlim() == (1.0, 3.0)
    assert ax.get_ylim() == (5.0, 15.0)


# =============================================================================
# PROFILE PLOTS
# =============================================================================


def test_profiles_plot_is_profile_plots(stacked):
    assert isinstance(stacked.plot, ProfilePlots)
    assert stacked.plot._stacked_profiles is stacked


@pytest.mark.parametrize("name", _PROFILE_METHODS)
def test_stacked_1d(stacked, name):
    _, ax = plt.subplots()
    out = getattr(stacked.plot, name)(ax=ax)
    assert out is ax
    assert len(ax.lines) == 3
    data = getattr(stacked, name)
    for line, row in zip(ax.lines, data):
        np.testing.assert_allclose(line.get_ydata(), row)
    is_moment = name.endswith("_moment")
    mids = _MU_S[1].mids if is_moment else _RADIAL.mids
    np.testing.assert_allclose(ax.lines[0].get_xdata(), mids)
    assert ax.get_xlabel() == (
        _plots._S_LABEL if is_moment else _plots._R_LABEL
    )
    assert ax.figure.axes[-1].get_ylabel() == _plots._PROPERTY_LABELS["radius"]


@pytest.mark.parametrize("name", _PROFILE_METHODS)
def test_stacked_2d(stacked, name):
    _, ax = plt.subplots()
    out = getattr(stacked.plot, name)(kind="2d", ax=ax, levels=6)
    assert out is ax
    assert ax.get_ylabel() == _plots._PROPERTY_LABELS["radius"]
    assert ax.get_ylim() == (_PROP_BINS.mids[0], _PROP_BINS.mids[-1])
    assert ax.figure.axes[-1].get_ylabel() != ""


def test_2d_custom_label(stacked):
    _, ax = plt.subplots()
    stacked.plot.diff_density(kind="2d", ax=ax, label="delta")
    assert ax.figure.axes[-1].get_ylabel() == "delta"


def test_unknown_kind_raises(stacked):
    with pytest.raises(KeyError):
        stacked.plot.diff_density(kind="3d")


def test_normalize_changes_r_label(stacked):
    _, ax = plt.subplots()
    stacked.plot.integrated_density(ax=ax, normalize=True)
    assert ax.get_xlabel() == _plots._R_NORM_LABEL
    np.testing.assert_allclose(
        ax.lines[1].get_xdata(), _RADIAL.mids / _PROP_BINS.mids[1]
    )


def test_normalize_keeps_s_label(stacked):
    _, ax = plt.subplots()
    stacked.plot.monopole_moment(ax=ax, normalize=True)
    assert ax.get_xlabel() == _plots._S_LABEL


def test_user_labels(stacked):
    _, ax = plt.subplots()
    stacked.plot.diff_density(
        ax=ax, xlabel="x", ylabel="y", colorbar_label="c", text="T"
    )
    assert ax.get_xlabel() == "x"
    assert ax.get_ylabel() == "y"
    assert ax.figure.axes[-1].get_ylabel() == "c"
    assert [t.get_text() for t in ax.texts] == ["T"]


def test_single_lines_without_colorbar(single):
    _, ax = plt.subplots()
    single.plot.obs_frame_radial_velocity(ax=ax, index=[0, 3])
    assert len(ax.lines) == 2
    assert len(ax.figure.axes) == 1
    np.testing.assert_allclose(
        ax.lines[1].get_ydata(), single.obs_frame_radial_velocity[3]
    )


def test_single_has_no_2d(single):
    with pytest.raises(AttributeError):
        single.plot.diff_density(kind="2d")


@pytest.mark.parametrize("name", ["xi_mu_s_map", "xi_sigma_pi_map"])
def test_maps_need_index_with_many_groups(stacked, name):
    with pytest.raises(ValueError, match="pass the index"):
        getattr(stacked.plot, name)()


def test_xi_mu_s_map(stacked):
    _, ax = plt.subplots()
    out = stacked.plot.xi_mu_s_map(1, ax=ax, levels=5, vmin=-2, vmax=2)
    assert out is ax
    assert ax.get_xlabel() == r"Cosine to line of sight, $\mu$"
    assert ax.get_ylabel() == _plots._S_LABEL
    assert ax.get_xlim() == (_MU_S[0].mids[0], _MU_S[0].mids[-1])
    assert ax.figure.axes[-1].get_ylabel() == r"$\xi(\mu, s)$"


def test_xi_mu_s_map_limits(stacked):
    _, ax = plt.subplots()
    stacked.plot.xi_mu_s_map(0, ax=ax, xlim=(-0.5, 0.5), ylim=(0, 30))
    assert ax.get_xlim() == (-0.5, 0.5)
    assert ax.get_ylim() == (0, 30)


def test_xi_sigma_pi_map_is_symmetric(stacked):
    _, ax = plt.subplots()
    stacked.plot.xi_sigma_pi_map(2, ax=ax, xlabel="s", ylabel="p")
    xmin, xmax = ax.get_xlim()
    ymin, ymax = ax.get_ylim()
    assert xmin == pytest.approx(-xmax)
    assert ymin == pytest.approx(-ymax)
    assert xmax == pytest.approx(_SIGMA_PI[0].mids[-1])
    assert ax.get_xlabel() == "s"
    assert ax.get_ylabel() == "p"


@pytest.mark.parametrize("name", ["xi_mu_s_map", "xi_sigma_pi_map"])
def test_maps_of_one_group(one_group, name):
    ax = getattr(one_group.plot, name)()
    assert ax is plt.gca()
