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

"""Tests for voidfindertk.core.voids.stats._plots (Profiles.plot)."""

# =============================================================================
# IMPORTS
# =============================================================================

import pickle

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402

import numpy as np  # noqa: E402

import pytest  # noqa: E402

from voidfindertk.core.binning import (  # noqa: E402
    BinArray,
    BinsScheeme,
)
from voidfindertk.core.catalogue.catalogue import Box  # noqa: E402
from voidfindertk.core.voids.periodic import VoidsSingle  # noqa: E402
from voidfindertk.core.voids.properties import (  # noqa: E402
    DeltaEnv,
    GlobalProperties,
    Radius,
)
from voidfindertk.core.voids.stats import VoidStatistics  # noqa: E402
from voidfindertk.core.voids.stats._plots import ProfilePlots  # noqa: E402
from voidfindertk.core.voids.stats.profiles import Profiles  # noqa: E402
from voidfindertk.utils.plot_utils import paper_style  # noqa: E402


# =============================================================================
# FIXTURES
# =============================================================================

_N_VOIDS = 12
_RADIAL_BINS = BinArray(np.arange(0, 80, 10))
_MU_S_BINS = (BinArray(np.linspace(-1, 1, 6)), BinArray(np.linspace(0, 80, 9)))
_SIGMA_PI_BINS = (
    BinArray(np.linspace(0, 80, 10)), BinArray(np.linspace(0, 80, 10))
)
_DENV_BINS = BinArray(np.linspace(-1.0, 0.0, 4))  # 3 groups
_PROFILES = [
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


@pytest.fixture(scope="module")
def result():
    rng = np.random.default_rng(0)
    size = 400.0
    coords = rng.uniform(0, size, (3_000, 3))
    vels = rng.uniform(-200, 200, (3_000, 3))
    box = Box(
        size=size,
        x=coords[:, 0], y=coords[:, 1], z=coords[:, 2],
        vx=vels[:, 0], vy=vels[:, 1], vz=vels[:, 2],
        mass=np.ones(3_000),
    )
    props = GlobalProperties()
    props.radius = Radius(rng.uniform(15, 40, _N_VOIDS))
    props.denv = DeltaEnv(rng.uniform(-1.0, 0.0, _N_VOIDS))
    voids = VoidsSingle(
        method="synthetic",
        box=box,
        centers_=rng.uniform(60, size - 60, (_N_VOIDS, 3)),
        properties_=props,
    )
    bins = BinsScheeme(
        radial_bins=_RADIAL_BINS,
        mu_s_bins=_MU_S_BINS,
        sigma_pi_bins=_SIGMA_PI_BINS,
    )
    return VoidStatistics(bins_scheeme=bins)(voids)


@pytest.fixture(scope="module")
def stacked(result):
    return result.stacked({"denv": _DENV_BINS}).denv


@pytest.fixture(scope="module")
def single(result):
    return result.single()


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


# =============================================================================
# INTEGRATION Profiles <-> ProfilePlots
# =============================================================================


class TestIntegration:

    def test_plot_is_profile_plots_bound_to_profiles(self, stacked):
        assert isinstance(stacked, Profiles)
        assert isinstance(stacked.plot, ProfilePlots)
        assert stacked.plot._stacked_profiles is stacked

    def test_property_binning_stacked(self, stacked):
        assert stacked.property_binning == _DENV_BINS

    def test_property_binning_single_is_none(self, single):
        assert single.property_binning is None

    def test_pickle_keeps_plot_bound(self, stacked):
        loaded = pickle.loads(pickle.dumps(stacked))
        assert loaded.plot._stacked_profiles is loaded
        np.testing.assert_allclose(
            loaded.integrated_density, stacked.integrated_density
        )

    def test_repr(self, stacked):
        assert "property_binning" in repr(stacked)

    @pytest.mark.parametrize(
        "name", ["monopole_moment", "dipole_moment", "quadrupole_moment"]
    )
    def test_single_has_no_multipoles(self, single, name):
        assert getattr(single, name) is None

    @pytest.mark.parametrize("name", _PROFILES)
    @pytest.mark.parametrize("kind", ["1d", "2d"])
    def test_every_profile_method(self, stacked, name, kind):
        ax = getattr(stacked.plot, name)(kind=kind)
        assert len(ax.figure.axes) == 2  # profiles/map + colorbar

    @pytest.mark.parametrize("name", ["cbar_1d", "cbar_2d"])
    def test_cbar_plotters_are_private(self, stacked, name):
        assert not hasattr(stacked.plot, name)
        assert hasattr(stacked.plot, "_" + name)

    @pytest.mark.parametrize("name", ["vsf", "vef", "vsf_vef_dist"])
    def test_no_property_distributions(self, stacked, name):
        assert not hasattr(stacked, name)
        assert not hasattr(stacked.plot, name)


# =============================================================================
# CBAR 1D
# =============================================================================


class TestCbar1D:

    def test_stacked_one_line_per_group_with_colorbar(self, stacked):
        ax = stacked.plot.integrated_density(colorbar_label="d")
        assert len(ax.lines) == len(_DENV_BINS) - 1
        assert len(ax.figure.axes) == 2
        assert ax.figure.axes[1].get_ylabel() == "d"

    def test_stacked_colors_follow_property_bins(self, stacked):
        ax = stacked.plot.diff_density(cmap="viridis")
        mids = _DENV_BINS.mids
        norm = plt.Normalize(mids.min(), mids.max())
        cmap = plt.get_cmap("viridis")
        for line, mid in zip(ax.lines, mids):
            np.testing.assert_allclose(line.get_color(), cmap(norm(mid)))

    def test_stacked_index_subset(self, stacked):
        ax = stacked.plot.integrated_density(index=[0, 2])
        assert len(ax.lines) == 2
        np.testing.assert_allclose(
            ax.lines[1].get_ydata(), stacked.integrated_density[2]
        )

    def test_stacked_normalize_divides_x(self, stacked):
        ax = stacked.plot.integrated_density(index=[1], normalize=True
        )
        np.testing.assert_allclose(
            ax.lines[0].get_xdata(),
            _RADIAL_BINS.mids / _DENV_BINS.mids[1],
        )

    def test_single_all_voids_without_colorbar(self, single):
        ax = single.plot.integrated_density()
        assert len(ax.lines) == _N_VOIDS
        assert len(ax.figure.axes) == 1

    def test_single_index_subset(self, single):
        ax = single.plot.diff_density(index=[3, 5], lw=2)
        assert len(ax.lines) == 2
        assert ax.lines[0].get_linewidth() == 2
        np.testing.assert_allclose(
            ax.lines[1].get_ydata(), single.diff_density[5]
        )

    def test_radial_profiles_use_radial_mids(self, stacked):
        ax = stacked.plot.obs_frame_radial_velocity()
        np.testing.assert_allclose(ax.lines[0].get_xdata(), _RADIAL_BINS.mids)

    @pytest.mark.parametrize(
        "name", ["monopole_moment", "dipole_moment", "quadrupole_moment"]
    )
    def test_moments_use_s_mids(self, stacked, name):
        ax = getattr(stacked.plot, name)()
        np.testing.assert_allclose(
            ax.lines[0].get_xdata(), _MU_S_BINS[1].mids
        )

    def test_uses_given_ax(self, stacked):
        _, ax = plt.subplots()
        assert stacked.plot.integrated_density(ax=ax) is ax


# =============================================================================
# CBAR 2D
# =============================================================================


class TestCbar2D:

    def test_stacked_map(self, stacked):
        ax = stacked.plot.integrated_density(kind="2d")
        assert len(ax.collections) > 0
        assert len(ax.figure.axes) == 2

    def test_stacked_custom_label_and_levels(self, stacked):
        ax = stacked.plot.quadrupole_moment(
            kind="2d", levels=np.linspace(-1, 1, 5), label="xi2"
        )
        assert ax.figure.axes[1].get_ylabel() == "xi2"

    def test_axes_limits_follow_bins(self, stacked):
        ax = stacked.plot.diff_density(kind="2d")
        np.testing.assert_allclose(
            ax.get_xlim(), (_RADIAL_BINS.mids[0], _RADIAL_BINS.mids[-1])
        )
        np.testing.assert_allclose(
            ax.get_ylim(), (_DENV_BINS.mids[0], _DENV_BINS.mids[-1])
        )

    def test_single_not_available(self, single):
        with pytest.raises(AttributeError):
            single.plot.integrated_density(kind="2d")


# =============================================================================
# CORRELATION MAPS
# =============================================================================


class TestCorrelationMaps:

    def test_xi_mu_s_map(self, stacked):
        ax = stacked.plot.xi_mu_s_map(0)
        assert ax.figure.axes[1].get_ylabel() == r"$\xi(\mu, s)$"

    @pytest.mark.parametrize("name", ["xi_mu_s_map", "xi_sigma_pi_map"])
    def test_maps_of_one_group_need_no_index(self, result, name):
        one = result.stack([np.arange(5)])
        _, ax = plt.subplots()
        assert getattr(one.plot, name)(ax=ax) is ax
        _, ax2 = plt.subplots()
        getattr(one.plot, name)(0, ax=ax2)
        np.testing.assert_allclose(
            ax.collections[0].get_array(), ax2.collections[0].get_array()
        )

    @pytest.mark.parametrize("name", ["xi_mu_s_map", "xi_sigma_pi_map"])
    def test_maps_of_many_groups_need_the_index(self, stacked, name):
        with pytest.raises(ValueError, match="pass the index"):
            getattr(stacked.plot, name)()

    def test_xi_sigma_pi_map_is_symmetric(self, stacked):
        ax = stacked.plot.xi_sigma_pi_map(0)
        xmin, xmax = ax.get_xlim()
        np.testing.assert_allclose(xmin, -xmax)


# =============================================================================
# PAPER STYLE
# =============================================================================


class TestPaperStyle:

    def test_styles_the_axes_without_changing_rc_params(self, stacked):
        before = dict(matplotlib.rcParams)
        ax = stacked.plot.integrated_density()
        assert ax.xaxis.label.get_size() == 12
        assert ax.xaxis.get_major_ticks()[0].label1.get_size() == 10
        assert dict(matplotlib.rcParams) == before

    def test_inward_ticks_on_every_side(self, stacked):
        ax = stacked.plot.diff_density()
        major = ax.xaxis.get_major_ticks()[0]
        assert major.tick1line.get_marker() == 2  # TICKUP = inward
        assert major.tick2line.get_visible()  # top ticks
        assert ax.yaxis.get_major_ticks()[0].tick2line.get_visible()
        assert len(ax.xaxis.get_minor_ticks()) > 0

    def test_default_label_in_panel(self, stacked):
        ax = stacked.plot.integrated_density()
        assert [t.get_text() for t in ax.texts] == [r"$\Delta(r)$"]

    def test_label_override_and_hide(self, stacked):
        ax = stacked.plot.monopole_moment(text="custom")
        assert [t.get_text() for t in ax.texts] == ["custom"]
        _, ax = plt.subplots()
        stacked.plot.monopole_moment(ax=ax, text=None)
        assert len(ax.texts) == 0

    def test_maps_have_no_label(self, stacked):
        ax = stacked.plot.xi_mu_s_map(0)
        # only contour labels, nothing placed in axes coordinates
        assert all(t.get_transform() != ax.transAxes for t in ax.texts)

    def test_decorator_keeps_name(self):
        assert ProfilePlots.quadrupole_moment.__name__ == "quadrupole_moment"

    def test_decorator_on_plain_function(self):
        @paper_style("lab")
        def plotter(ax):
            ax.plot([0, 1], [0, 1])
            return ax

        _, ax = plt.subplots()
        assert plotter(ax) is ax
        assert ax.texts[0].get_text() == "lab"


# =============================================================================
# AXIS LABELS
# =============================================================================


class TestAxisLabels:

    def test_property_name_stored(self, stacked, single):
        assert stacked.property_name == "denv"
        assert single.property_name is None

    def test_1d_default_labels(self, stacked):
        ax = stacked.plot.integrated_density()
        assert ax.get_xlabel() == r"Distance, $r$ [Mpc/h]"
        assert ax.get_ylabel() == r"Integrated density contrast, $\Delta(r)$"
        # colorbar takes the stacking property
        assert ax.figure.axes[1].get_ylabel() == r"Environment, $\Delta_{\rm env}$"

    def test_moments_use_s_label(self, stacked):
        ax = stacked.plot.dipole_moment()
        assert ax.get_xlabel() == r"Distance, $s$ [Mpc/h]"
        assert ax.get_ylabel() == r"Dipole, $\xi_1(s)$"

    def test_2d_property_on_y_profile_on_colorbar(self, stacked):
        ax = stacked.plot.diff_density(kind="2d")
        assert ax.get_xlabel() == r"Distance, $r$ [Mpc/h]"
        assert ax.get_ylabel() == r"Environment, $\Delta_{\rm env}$"
        assert ax.figure.axes[1].get_ylabel() == r"Density contrast, $\delta(r)$"

    def test_normalize_changes_xlabel(self, stacked):
        ax = stacked.plot.integrated_density(normalize=True)
        assert ax.get_xlabel() == r"Distance, $r/R_V$"

    def test_user_labels_override(self, stacked):
        ax = stacked.plot.obs_frame_radial_velocity(
            xlabel="x", ylabel="y", colorbar_label="c", normalize=True
        )
        assert (ax.get_xlabel(), ax.get_ylabel()) == ("x", "y")
        assert ax.figure.axes[1].get_ylabel() == "c"

    def test_single_has_labels_without_colorbar(self, single):
        ax = single.plot.obs_frame_velocity_z_dispersion()
        assert ax.get_ylabel() == (
            r"Velocity dispersion, $\sigma_z^{\rm obs}$ [km/s]"
        )
        assert len(ax.figure.axes) == 1

    def test_maps_labels(self, stacked):
        ax = stacked.plot.xi_sigma_pi_map(0)
        assert ax.get_xlabel() == r"Perpendicular distance, $\sigma$ [Mpc/h]"
        assert ax.get_ylabel() == r"Parallel distance, $\pi$ [Mpc/h]"
        _, ax = plt.subplots()
        stacked.plot.xi_mu_s_map(0, ax=ax)
        assert ax.get_xlabel() == r"Cosine to line of sight, $\mu$"
        assert ax.get_ylabel() == r"Distance, $s$ [Mpc/h]"
