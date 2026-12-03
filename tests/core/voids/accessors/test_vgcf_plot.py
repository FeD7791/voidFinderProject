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

"""Tests for voidfindertk.core.voids.accessors.vgcf_plot."""

# =============================================================================
# IMPORTS
# =============================================================================

from unittest import mock

import matplotlib.pyplot as plt
from matplotlib import colors

import numpy as np

import pytest

from voidfindertk.core.voids.accessors import correlation_function as cf
from voidfindertk.core.voids.accessors import vgcf_plot
from voidfindertk.utils import format_outputs

# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture(scope="module")
def vgcf():
    rng = np.random.default_rng(31)
    half, n = 10.0, 8000
    xyz = [rng.uniform(-half, half, size=(n, 3)) for _ in range(3)]
    s = [np.linalg.norm(x, axis=1) for x in xyz]
    return cf.VoidGalaxyCrossCorrFunc(
        mu=[x[:, 2] / d for x, d in zip(xyz, s)],
        s=s,
        sigma=[np.hypot(x[:, 0], x[:, 1]) for x in xyz],
        pi=[np.abs(x[:, 2]) for x in xyz],
        box_mean_density=n / (2 * half) ** 3,
        void_radius=np.array([3.0, 4.0, 5.0]),
        distance_unit="Mpc",
    )


@pytest.fixture
def fig_ax():
    fig, ax = plt.subplots()
    yield fig, ax
    plt.close(fig)


_MU_BINS = np.linspace(-1, 1, 6)
_S_BINS = np.linspace(1.0, 9.0, 6)

# =============================================================================
# TESTS
# =============================================================================


def test_plotter_is_attached(vgcf):
    assert isinstance(vgcf.plot, vgcf_plot.VGCFEstimatorPlotter)
    assert vgcf.plot._vgcf is vgcf
    assert vgcf.plot._default_kind == "vgcf"


def test_xi_mu_s(vgcf, fig_ax):
    fig, ax = fig_ax
    out = vgcf.plot.xi_mu_s(s_bins=_S_BINS, mu_bins=_MU_BINS, ax=ax)
    assert out is ax
    assert ax.get_xlabel() == r"$\mu$"
    assert ax.get_ylabel() == r"$s$"
    assert "xi(s, \\mu)" in ax.get_title()
    # filled contour + contour + colorbar axes
    assert len(fig.axes) == 2
    assert fig.axes[1].get_ylabel() == r"$\xi(\mu, s)$"
    assert len(ax.collections) >= 1


def test_xi_mu_s_custom_labels_no_colorbar(vgcf, fig_ax):
    fig, ax = fig_ax
    vgcf.plot.xi_mu_s(
        s_bins=_S_BINS,
        mu_bins=_MU_BINS,
        ax=ax,
        colorbar=False,
        xlabel="MU",
        ylabel="S",
        title="T",
        grid=False,
        index=np.array([0, 1]),
    )
    assert ax.get_xlabel() == "MU"
    assert ax.get_ylabel() == "S"
    assert ax.get_title() == "T"
    assert len(fig.axes) == 1


def test_xi_mu_s_uses_gca_and_norm(vgcf):
    fig = plt.figure()
    ax = vgcf.plot.xi_mu_s(
        s_bins=_S_BINS,
        mu_bins=_MU_BINS,
        vmin=-1.0,
        vmax=1.0,
        center=0.0,
        flevels=11,
        cmap="viridis",
    )
    assert ax is fig.axes[0]
    cbar_ax = fig.axes[1]
    assert cbar_ax.get_ylim() == pytest.approx((-1.0, 1.0))
    plt.close(fig)


def test_xi_mu_s_passes_args_to_vgcf(fig_ax):
    _, ax = fig_ax
    output = format_outputs.Namespace(
        xi_stacked=np.arange(12.0).reshape(3, 4),
        mu_bins=np.linspace(-1, 1, 4),
        s_bins=np.linspace(0, 4, 5),
    )
    fake = mock.Mock()
    fake.xi_mu_s.return_value = output
    plotter = vgcf_plot.VGCFEstimatorPlotter(fake)
    plotter.xi_mu_s(
        s_bins=[1, 2],
        mu_bins=[0, 1],
        rv=True,
        gaussian_sigma=0.5,
        index=[1],
        ax=ax,
    )
    fake.xi_mu_s.assert_called_once_with(
        mu_bins=[0, 1], s_bins=[1, 2], rv=True, gaussian_sigma=0.5, index=[1]
    )


def test_call_with_kind(vgcf, fig_ax):
    _, ax = fig_ax
    out = vgcf.plot("xi_mu_s", s_bins=_S_BINS, mu_bins=_MU_BINS, ax=ax)
    assert out is ax


@pytest.mark.xfail(
    reason="_default_kind 'vgcf' is not a method of VGCFEstimatorPlotter",
    strict=True,
)
def test_call_default_kind(vgcf, fig_ax):
    _, ax = fig_ax
    vgcf.plot(s_bins=_S_BINS, mu_bins=_MU_BINS, ax=ax)


@pytest.mark.xfail(
    reason=(
        "Default s_bins=20/mu_bins=10 are ints, but "
        "VoidGalaxyCrossCorrFunc.xi_mu_s requires iterable bins"
    ),
    strict=True,
)
def test_xi_mu_s_default_bins(vgcf, fig_ax):
    _, ax = fig_ax
    vgcf.plot.xi_mu_s(ax=ax)


def test_xi_sigma_pi(vgcf, fig_ax):
    fig, ax = fig_ax
    sigma_bins = np.linspace(0.0, 8.0, 5)
    pi_bins = np.linspace(0.0, 8.0, 4)
    out = vgcf.plot.xi_sigma_pi(
        sigma_bins=sigma_bins, pi_bins=pi_bins, index=None, ax=ax
    )
    assert out is ax
    assert ax.get_xlabel() == r"$\sigma$"
    assert ax.get_ylabel() == r"$\pi$"
    # Mirrored map spans negative and positive values
    xmin, xmax = ax.get_xlim()
    ymin, ymax = ax.get_ylim()
    assert xmin == pytest.approx(-xmax)
    assert ymin == pytest.approx(-ymax)
    assert xmax == pytest.approx(7.0)
    assert ymax == pytest.approx(pi_bins[-1] - (pi_bins[1] - pi_bins[0]) / 2)
    assert fig.axes[1].get_ylabel() == r"$\xi(\sigma, \pi)$"


def test_xi_sigma_pi_mirrors_quadrants(fig_ax):
    _, ax = fig_ax
    xi = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
    fake = mock.Mock()
    fake.xi_sigma_pi.return_value = format_outputs.Namespace(
        xi_stacked=xi,
        sigma_bins=np.array([0.0, 1.0, 2.0]),
        pi_bins=np.array([0.0, 1.0, 2.0, 3.0]),
    )
    plotter = vgcf_plot.VGCFEstimatorPlotter(fake)
    with mock.patch.object(ax, "contourf", wraps=ax.contourf) as cfill:
        plotter.xi_sigma_pi(ax=ax, colorbar=False, index=None)
    x, y, z = cfill.call_args.args[:3]
    assert z.shape == (6, 4)
    assert x.shape == y.shape == z.shape
    # symmetric along both axes
    np.testing.assert_allclose(z, z[::-1, :])
    np.testing.assert_allclose(z, z[:, ::-1])
    # positive quadrant is the original map (transposed)
    np.testing.assert_allclose(z[3:, 2:], xi.T)
    fake.xi_sigma_pi.assert_called_once_with(
        sigma_bins=20, pi_bins=20, rv=False, index=None, gaussian_sigma=0.01
    )


@pytest.mark.xfail(
    reason=(
        "xi_sigma_pi default index=False is rejected by "
        "VoidGalaxyCrossCorrFunc._index_handler (not None nor iterable)"
    ),
    strict=True,
)
def test_xi_sigma_pi_default_index(vgcf, fig_ax):
    _, ax = fig_ax
    vgcf.plot.xi_sigma_pi(
        sigma_bins=np.linspace(0, 8, 5), pi_bins=np.linspace(0, 8, 5), ax=ax
    )


@pytest.mark.xfail(
    reason=(
        "xi_s_multipoles forwards s_range/mu_range, which "
        "VoidGalaxyCrossCorrFunc.xi_s_multipoles does not accept"
    ),
    strict=True,
)
def test_xi_s_multipoles_real(vgcf, fig_ax):
    _, ax = fig_ax
    vgcf.plot.xi_s_multipoles(
        n=0, s_bins=_S_BINS, mu_bins=_MU_BINS, g_sigma_1d=0.1, ax=ax
    )


@pytest.mark.parametrize("errorbar", [False, True])
def test_xi_s_multipoles_with_fake(fig_ax, errorbar):
    _, ax = fig_ax
    s = np.array([1.0, 2.0, 3.0])
    xi_s = np.array([-0.5, -0.1, 0.05])
    fake = mock.Mock()
    fake.xi_s_multipoles.return_value = format_outputs.Namespace(
        s=s, xi_s=xi_s, cov=np.diag([0.01, 0.04, 0.09])
    )
    plotter = vgcf_plot.VGCFEstimatorPlotter(fake)
    out = plotter.xi_s_multipoles(n=2, ax=ax, errorbar=errorbar, title="X")
    assert out is ax
    assert ax.get_title() == "X"
    assert ax.get_xlabel() == r"$s$"
    np.testing.assert_allclose(ax.lines[0].get_ydata(), xi_s)
    if errorbar:
        assert len(ax.containers) == 1
    else:
        assert len(ax.containers) == 0
    kwargs = fake.xi_s_multipoles.call_args.kwargs
    assert kwargs["n"] == 2
    assert kwargs["s_range"] == [0, 1]


def test_xi_s_multipoles_default_title(fig_ax):
    _, ax = fig_ax
    fake = mock.Mock()
    fake.xi_s_multipoles.return_value = format_outputs.Namespace(
        s=np.arange(3.0), xi_s=np.zeros(3)
    )
    vgcf_plot.VGCFEstimatorPlotter(fake).xi_s_multipoles(n=4, ax=ax)
    assert "n=4" in ax.get_title()


def test_colorbar_levels_norm(vgcf, fig_ax):
    _, ax = fig_ax
    with mock.patch.object(ax, "contourf", wraps=ax.contourf) as cfill:
        vgcf.plot.xi_mu_s(
            s_bins=_S_BINS,
            mu_bins=_MU_BINS,
            ax=ax,
            vmin=-2.0,
            vmax=1.0,
            center=0.0,
            flevels=7,
        )
    kwargs = cfill.call_args.kwargs
    assert isinstance(kwargs["norm"], colors.TwoSlopeNorm)
    np.testing.assert_allclose(kwargs["levels"], np.linspace(-2.0, 1.0, 7))
