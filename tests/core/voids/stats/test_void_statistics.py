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

"""Tests for voidfindertk.core.voids.stats.VoidStatistics.

Covers the workflow:
  BinsScheeme -> VoidStatistics(bins)(voids, batches)
  -> VoidStatisticsResult.single() / .stack(indexes) / .stacked(bins)

Unit tests use a small synthetic dataset so the suite stays fast.
One integration test (marked 'integration') downloads a real Sparkling
catalog from Google Drive and runs the same workflow end-to-end.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

import pytest

from voidfindertk.core.binning import BinArray, BinsScheeme
from voidfindertk.core.catalogue.catalogue import Box
from voidfindertk.core.voids.periodic import VoidsEnsemble, VoidsSingle
from voidfindertk.core.voids.properties import (
    DeltaEnv,
    GlobalProperties,
    Radius,
    Velocity,
)
from voidfindertk.core.voids.properties.properties_abc import (
    NumericPropertiesABC,
)
from voidfindertk.core.voids.stats import VoidStatistics, VoidStatisticsResult
from voidfindertk.core.voids.stats._sums import VoidSums, _bin_index
from voidfindertk.core.voids.stats.profiles import _xi_multipoles

# =============================================================================
# CONSTANTS  — keep the synthetic dataset tiny so the NN search is fast
# =============================================================================

_SEED = 42
_BOX_SIZE = 500.0  # Mpc
_N_TRACERS = 5_000  # tracers in the box
_N_VOIDS = 30  # synthetic void centers
_R_MIN = 15.0  # Mpc — minimum void radius in the fixture
_R_MAX = 50.0  # Mpc — maximum void radius in the fixture

# Radial bins go up to 80 Mpc, well above _R_MAX, so every void has
# at least a few shells with tracers inside.
_RADIAL_BINS = BinArray(np.arange(0, 80, 10))
_MU_S_BINS = (
    BinArray(np.linspace(-1, 1, 6)),
    BinArray(np.linspace(0, 80, 10)),
)
_SIGMA_PI_BINS = (
    BinArray(np.linspace(0, 80, 10)),
    BinArray(np.linspace(0, 80, 10)),
)

# Property bins must cover [_R_MIN, _R_MAX] and [-1, 0] for denv
_RADIUS_PROP_BINS = BinArray(np.array([10.0, 30.0, 55.0]))  # 2 bins
_DENV_PROP_BINS = BinArray(np.linspace(-1.0, 0.1, 5))  # 4 bins


# =============================================================================
# HELPERS
# =============================================================================


@attrs.define
class _VoidVelocity(NumericPropertiesABC):
    """Minimal (n_voids, 3) property, only for these tests."""

    _property: np.ndarray = attrs.field(alias="velocity")


def _make_voids(
    seed=_SEED, n_tracers=_N_TRACERS, n_voids=_N_VOIDS, velocities=True
):
    rng = np.random.default_rng(seed)
    coords = rng.uniform(0, _BOX_SIZE, (n_tracers, 3))
    vels = rng.uniform(-220, 220, (n_tracers, 3)) if velocities else None
    box = Box(
        size=_BOX_SIZE,
        x=coords[:, 0],
        y=coords[:, 1],
        z=coords[:, 2],
        vx=None if vels is None else vels[:, 0],
        vy=None if vels is None else vels[:, 1],
        vz=None if vels is None else vels[:, 2],
        mass=rng.uniform(1e10, 1e12, n_tracers),
    )
    centers = rng.uniform(60, _BOX_SIZE - 60, (n_voids, 3))
    props = GlobalProperties()
    _BOX_SIZE**3
    props.radius = Radius(rng.uniform(_R_MIN, _R_MAX, n_voids))
    props.denv = DeltaEnv(rng.uniform(-1.0, 0.0, n_voids))
    return VoidsSingle(
        method="synthetic", box=box, centers_=centers, properties_=props
    )


@attrs.define
class _Source:
    voids: VoidsSingle

    def load(self):
        return self.voids


# =============================================================================
# MODULE-SCOPED FIXTURES
# (scope="module" avoids re-running the NN search for every test)
# =============================================================================


@pytest.fixture(scope="module")
def bins():
    """BinsScheeme with radial, (mu, s) and (sigma, pi) bins."""
    return BinsScheeme(
        radial_bins=_RADIAL_BINS,
        mu_s_bins=_MU_S_BINS,
        sigma_pi_bins=_SIGMA_PI_BINS,
    )


@pytest.fixture(scope="module")
def bins_properties():
    """Bins of radius and denv consistent with the synthetic voids."""
    return {"radius": _RADIUS_PROP_BINS, "denv": _DENV_PROP_BINS}


@pytest.fixture(scope="module")
def synthetic_voids():
    """VoidsSingle: 5 000 tracers in a 500 Mpc cube, 30 voids with radius
    in [15, 50] Mpc and random denv."""
    return _make_voids()


@pytest.fixture(scope="module")
def stats(bins, synthetic_voids):
    """VoidStatisticsResult of the synthetic voids, in 3 batches."""
    return VoidStatistics(bins_scheeme=bins)(synthetic_voids, batches=3)


# =============================================================================
# TestBinsScheeme
# =============================================================================


class TestBinsScheeme:
    """Construction and attribute checks for BinsScheeme."""

    def test_construction_with_all_bin_kinds(self, bins):
        assert bins is not None

    def test_radial_bins_stored_as_bin_array(self, bins):
        assert isinstance(bins.radial_bins, BinArray)

    def test_radial_bins_values_match_input(self, bins):
        np.testing.assert_array_equal(bins.radial_bins.values, _RADIAL_BINS)

    def test_mu_s_bins_stored_as_tuple(self, bins):
        assert isinstance(bins.mu_s_bins, tuple)

    def test_mu_s_bins_has_two_bin_arrays(self, bins):
        mu, s = bins.mu_s_bins
        assert isinstance(mu, BinArray)
        assert isinstance(s, BinArray)

    def test_sigma_pi_bins_stored_as_tuple(self, bins):
        assert isinstance(bins.sigma_pi_bins, tuple)

    def test_sigma_pi_bins_has_two_bin_arrays(self, bins):
        sigma, pi = bins.sigma_pi_bins
        assert isinstance(sigma, BinArray)
        assert isinstance(pi, BinArray)

    def test_bin_pair_with_wrong_length_raises(self):
        with pytest.raises(ValueError):
            BinsScheeme(mu_s_bins=(BinArray(np.linspace(-1, 1, 6)),))

    def test_construction_with_only_radial_bins(self):
        b = BinsScheeme(radial_bins=BinArray(np.arange(0, 50, 5)))
        assert b.radial_bins is not None
        assert b.mu_s_bins is None
        assert b.sigma_pi_bins is None

    def test_construction_with_no_args(self):
        b = BinsScheeme()
        assert b.radial_bins is None
        assert b.mu_s_bins is None
        assert b.sigma_pi_bins is None


# =============================================================================
# voids.stats
# =============================================================================


class TestVoidsStats:

    def test_default_radial_bins_single_and_stacked(self, synthetic_voids):
        out = synthetic_voids.stats()
        assert set(out.to_dict) == {"single", "stacked", "radius_denv"}
        assert list(out.radius_denv) == list(range(1, 12 * 12 + 1))
        np.testing.assert_array_equal(
            out.stacked.radius.bins_scheeme.radial_bins, np.linspace(0, 60, 31)
        )
        mu, s = out.stacked.radius.bins_scheeme.mu_s_bins
        np.testing.assert_array_equal(mu, np.linspace(-1, 1, 20))
        np.testing.assert_array_equal(s, np.linspace(0, 60, 31))
        sigma, pi = out.stacked.radius.bins_scheeme.sigma_pi_bins
        np.testing.assert_array_equal(sigma, np.linspace(0, 60, 31))
        np.testing.assert_array_equal(pi, np.linspace(0, 60, 31))
        assert out.single.integrated_density is not None
        assert out.single.integrated_density.shape == (_N_VOIDS, 30)
        bins = synthetic_voids.distribution.bins
        assert set(out.stacked.to_dict) == {"radius", "denv"}
        assert (
            len(out.stacked.radius.integrated_density) == len(bins.radius) - 1
        )

    def test_matches_void_statistics(self, synthetic_voids, bins):
        out = synthetic_voids.stats(
            radial_bins=list(_RADIAL_BINS.values),
            mu_s_bins=tuple(b.values for b in _MU_S_BINS),
            sigma_pi_bins=_SIGMA_PI_BINS,
            batches=2,
        )
        ref = VoidStatistics(bins)(synthetic_voids)
        np.testing.assert_allclose(
            out.single.integrated_density, ref.single().integrated_density
        )
        np.testing.assert_allclose(
            out.stacked.denv.xi_mu_s_map,
            ref.stacked(synthetic_voids.distribution.bins).denv.xi_mu_s_map,
        )

    def test_stacked_uses_the_set_properties(self):
        voids = _make_voids(n_voids=10)
        voids.distribution.set(velocity=Radius(np.linspace(1, 2, 10)))
        out = voids.stats(
            radial_bins=[0, 10, 20], mu_s_bins=None, sigma_pi_bins=None
        )
        assert set(out.stacked.to_dict) == {"radius", "denv", "velocity"}

    def test_false_leaves_the_maps_out(self):
        out = _make_voids(n_voids=5).stats(
            radial_bins=[0, 10, 20], mu_s_bins=None, sigma_pi_bins=None
        )
        assert out.stacked.radius.bins_scheeme.mu_s_bins is None
        assert out.stacked.radius.bins_scheeme.sigma_pi_bins is None

    def test_grid_stacks_each_cell(self, synthetic_voids):
        out = synthetic_voids.stats(
            radial_bins=[0, 10, 20, 40], mu_s_bins=None, sigma_pi_bins=None
        )
        cells = synthetic_voids.distribution.grid("radius", "denv")
        ref = VoidStatistics(BinsScheeme(radial_bins=[0, 10, 20, 40]))(
            synthetic_voids
        )
        assert list(out.radius_denv) == list(cells)
        for key in (1, 50, 144):
            np.testing.assert_allclose(
                out.radius_denv[key].integrated_density,
                ref.stack([cells[key]]).integrated_density,
            )
            assert out.radius_denv[key].integrated_density.shape == (1, 3)

    def test_one_grid_per_pair_of_distribution_properties(self):
        voids = _make_voids(n_voids=12)
        voids.distribution.set(velocity=Radius(np.linspace(1, 2, 12)))
        out = voids.stats(
            radial_bins=[0, 10, 20], mu_s_bins=None, sigma_pi_bins=None
        )
        grids = set(out.to_dict) - {"single", "stacked"}
        assert grids == {"radius_denv", "radius_velocity", "denv_velocity"}

    def test_no_grid_with_one_numeric_property(self):
        voids = _make_voids(n_voids=5)
        props = GlobalProperties()
        props.radius = voids.properties_.radius
        voids = VoidsSingle(
            method="synthetic",
            box=voids.box,
            centers_=voids.centers_,
            properties_=props,
        )
        out = voids.stats(
            radial_bins=[0, 10, 20], mu_s_bins=None, sigma_pi_bins=None
        )
        assert voids.distribution.names == ["radius"]
        assert set(out.to_dict) == {"single", "stacked"}

    def test_stacked_follows_set_bins(self):
        voids = _make_voids(n_voids=10)
        voids.distribution.set_bins("radius", [_R_MIN, 30.0, _R_MAX + 1])
        out = voids.stats(radial_bins=[0, 10, 20])
        assert len(out.stacked.radius.integrated_density) == 2
        assert out.single.integrated_density.shape == (10, 2)

    def test_works_on_an_ensemble(self):
        ens = VoidsEnsemble.from_sources(
            [
                _Source(_make_voids(seed=1, n_voids=4)),
                _Source(_make_voids(seed=2, n_voids=6)),
            ]
        )
        out = ens.stats(radial_bins=[0, 10, 20])
        assert out.single.integrated_density.shape == (10, 2)

    @pytest.mark.parametrize(
        "kwargs, error",
        [
            (
                {
                    "radial_bins": None,
                    "mu_s_bins": None,
                    "sigma_pi_bins": None,
                },
                ValueError,
            ),
            ({"radial_bins": [10.0]}, ValueError),
        ],
    )
    def test_validates_the_input(self, kwargs, error):
        with pytest.raises(error):
            _make_voids(n_voids=5).stats(**kwargs)


# =============================================================================
# VoidSums
# =============================================================================


class TestVoidSums:

    def test_bin_index_follows_np_histogram(self):
        edges = np.array([0.0, 1.0, 2.0, 3.0])
        values = np.array([-0.5, 0.0, 0.5, 1.0, 2.999, 3.0, 3.5])
        idx = _bin_index(values, edges)
        np.testing.assert_array_equal(idx, [-1, 0, 0, 1, 2, 2, -1])
        counts = np.bincount(idx[idx >= 0], minlength=3)
        np.testing.assert_array_equal(counts, np.histogram(values, edges)[0])

    def test_from_counts_matches_np_histogram(self, bins, synthetic_voids):
        counts = synthetic_voids.nn_search(
            r_min=0.0,
            r_max=VoidStatistics(bins).max_scale,
            search_type="fixed_scale",
        )
        sums = VoidSums.from_counts(synthetic_voids, counts, bins)
        for i in range(len(synthetic_voids)):
            np.testing.assert_array_equal(
                sums["n_tracers"][i],
                np.histogram(counts.dist[i], bins=np.asarray(_RADIAL_BINS))[0],
            )
            np.testing.assert_array_equal(
                sums["n_tracers_mu_s"][i],
                np.histogram2d(
                    counts.mu[i],
                    counts.s[i],
                    bins=[np.asarray(b) for b in _MU_S_BINS],
                )[0],
            )

    def test_only_requested_quantities(self, synthetic_voids):
        radial_only = BinsScheeme(radial_bins=_RADIAL_BINS)
        counts = synthetic_voids.nn_search(
            r_min=0.0, r_max=70.0, search_type="fixed_scale"
        )
        sums = VoidSums.from_counts(
            synthetic_voids, counts, radial_only, velocities=False
        )
        assert set(sums.data) == {"n_tracers"}

    def test_group_is_the_sum_of_rows(self, stats):
        idx = [np.array([0, 3, 7]), np.array([], dtype=int)]
        n_voids, grouped = stats.sums.group(idx)
        np.testing.assert_array_equal(n_voids, [3, 0])
        for key, matrix in stats.sums.data.items():
            np.testing.assert_array_equal(
                grouped[key][0], matrix[idx[0]].sum(0)
            )
            assert not grouped[key][1].any()

    def test_concatenate(self, stats):
        joined = VoidSums.concatenate([stats.sums, stats.sums])
        assert len(joined) == 2 * len(stats.sums)


# =============================================================================
# TestVoidStatistics
# =============================================================================


class TestVoidStatistics:

    def test_requires_bins_scheeme(self):
        with pytest.raises(TypeError):
            VoidStatistics(bins_scheeme="bins")
        with pytest.raises(ValueError):
            VoidStatistics(bins_scheeme=BinsScheeme())

    def test_bins_scheeme_accessible(self, bins):
        assert VoidStatistics(bins_scheeme=bins).bins_scheeme is bins

    def test_max_scale_covers_all_bins(self, bins):
        assert VoidStatistics(bins).max_scale == pytest.approx(
            np.hypot(80, 80)
        )
        radial = BinsScheeme(radial_bins=_RADIAL_BINS)
        assert VoidStatistics(radial).max_scale == 70.0

    def test_warns_when_r_max_too_small(self, bins, synthetic_voids):
        with pytest.warns(UserWarning, match="r_max"):
            VoidStatistics(bins)(synthetic_voids, r_max=20.0)

    def test_result_context(self, stats, synthetic_voids):
        assert isinstance(stats, VoidStatisticsResult)
        assert len(stats) == stats.n_voids == _N_VOIDS
        assert stats.volume == synthetic_voids.volume
        assert stats.n_tracers == _N_TRACERS
        assert stats.mean_density == synthetic_voids.mean_density
        np.testing.assert_array_equal(stats.catalogue_id, np.zeros(_N_VOIDS))
        velocity_sums = {
            f"{frame}_{n}"
            for frame in ("obs", "vf")
            for n in (
                "sum_vx",
                "sum_vy",
                "sum_vz",
                "sum_vx_2",
                "sum_vy_2",
                "sum_vz_2",
                "sum_rad_v",
            )
        }
        assert (
            set(stats.sums.data)
            == {
                "n_tracers",
                "n_tracers_mu_s",
                "n_tracers_sigma_pi",
                "vf_n_tracers",
            }
            | velocity_sums
        )  # box has velocities: both frames
        assert "VoidStatisticsResult" in repr(stats)

    def test_batches_do_not_change_the_result(
        self, bins, stats, synthetic_voids
    ):
        one = VoidStatistics(bins)(synthetic_voids, batches=1)
        for key in stats.sums.data:
            np.testing.assert_array_equal(one.sums[key], stats.sums[key])

    def test_does_not_store_counts_in_voids(self, synthetic_voids, stats):
        assert not hasattr(synthetic_voids, "counts_")


class TestProgress:

    def test_progress_bar(self, bins, capsys):
        members = [_make_voids(seed=s, n_voids=6) for s in (1, 2)]
        ensemble = VoidsEnsemble.from_sources([_Source(m) for m in members])
        with_bar = VoidStatistics(bins)(ensemble, batches=2, progress=True)
        err = capsys.readouterr().err
        assert "VoidStatistics" in err and "4/4" in err

        without = VoidStatistics(bins)(ensemble, batches=2)
        assert capsys.readouterr().err == ""
        for key in with_bar.sums.data:
            np.testing.assert_array_equal(
                with_bar.sums[key], without.sums[key]
            )


# =============================================================================
# TestProfiles
# =============================================================================


class TestProfiles:

    def test_single_shapes(self, stats):
        single = stats.single()
        n_bins = len(_RADIAL_BINS) - 1
        assert single.integrated_density.shape == (_N_VOIDS, n_bins)
        assert single.diff_density.shape == (_N_VOIDS, n_bins)
        assert single.xi_mu_s_map is None  # no maps for single voids
        assert single.obs_frame_radial_velocity.shape == (_N_VOIDS, n_bins)
        # voids have no known velocity: the void frame is not available
        assert np.isnan(single.void_frame_radial_velocity).all()

    def test_single_integrated_density_value(self, stats):
        i = 4
        n = stats.sums["n_tracers"][i]
        volume = 4 / 3 * np.pi * np.asarray(_RADIAL_BINS)[1:] ** 3
        expected = np.cumsum(n) / volume / stats.mean_density - 1
        np.testing.assert_allclose(
            stats.single().integrated_density[i], expected
        )

    def test_stack_of_single_voids_equals_single(self, stats):
        groups = stats.stack([[i] for i in range(_N_VOIDS)])
        np.testing.assert_allclose(
            groups.integrated_density, stats.single().integrated_density
        )

    def test_stack_shapes(self, stats):
        out = stats.stack([np.arange(10), np.arange(10, 30)])
        assert out.integrated_density.shape == (2, len(_RADIAL_BINS) - 1)
        assert out.xi_mu_s_map.shape == (2, 5, 9)
        assert out.xi_sigma_pi_map.shape == (2, 9, 9)
        assert out.monopole_moment.shape == (2, 9)

    def test_stack_validates_indices(self, stats):
        with pytest.raises(IndexError):
            stats.stack([[_N_VOIDS]])

    def test_stacked_by_properties(self, stats, bins_properties):
        out = stats.stacked(bins_properties)
        assert set(out.to_dict) == {"radius", "denv"}
        assert len(out.radius.integrated_density) == len(_RADIUS_PROP_BINS) - 1
        assert len(out.denv.integrated_density) == len(_DENV_PROP_BINS) - 1
        groups = stats.properties_.radius.filter_by_bins(_RADIUS_PROP_BINS)
        np.testing.assert_allclose(
            out.radius.integrated_density,
            stats.stack(groups).integrated_density,
        )

    def test_stacked_needs_the_bins(self, stats):
        with pytest.raises(TypeError):
            stats.stacked()

    def test_stacked_accepts_any_iterable_of_edges(self, stats):
        out = stats.stacked({"radius": list(_RADIUS_PROP_BINS.values)})
        assert out.radius.property_binning == _RADIUS_PROP_BINS

    def test_stacked_errors(self, stats):
        with pytest.raises(TypeError):
            stats.stacked([_RADIUS_PROP_BINS])
        with pytest.raises(KeyError):
            stats.stacked({"ellipticity": _RADIUS_PROP_BINS})
        with pytest.raises(ValueError):
            stats.stacked({"radius": [10.0]})

    def test_stacked_after_adding_a_property(self, bins):
        voids = _make_voids(n_voids=10)
        result = VoidStatistics(bins)(voids)
        voids.properties_.ellipticity = Radius(np.linspace(0, 1, 10))
        out = result.stacked({"ellipticity": [0.0, 0.5, 1.0]})
        assert len(out.ellipticity.integrated_density) == 2

    def test_stacked_rejects_non_numeric_properties(self, bins):
        voids = _make_voids(n_voids=10)
        result = VoidStatistics(bins)(voids)
        voids.properties_.velocity = Velocity(np.ones((10, 3)))
        with pytest.raises(TypeError):
            result.stacked(
                {
                    "radius": _RADIUS_PROP_BINS,
                    "velocity": [0.0, 1.0, 2.0],
                }
            )


# =============================================================================
# TestMultipoles
# =============================================================================


def _bin_average(func, edges):
    """Exact average of a polynomial over each bin."""
    primitive = func.integ()
    return (primitive(edges[1:]) - primitive(edges[:-1])) / np.diff(edges)


class TestMultipoles:

    @pytest.mark.parametrize(
        "mu_edges",
        [
            np.linspace(-1, 1, 11),
            np.linspace(-1, 1, 21),
            np.array([-1.0, -0.8, -0.1, 0.0, 0.5, 1.0]),
        ],
    )
    def test_empty_region(self, mu_edges):
        s_edges = np.linspace(0, 10, 4)
        xi = np.full((2, len(mu_edges) - 1, len(s_edges) - 1), -1.0)
        bins = (BinArray(mu_edges), BinArray(s_edges))
        np.testing.assert_allclose(_xi_multipoles(0, xi, bins), -1.0)
        np.testing.assert_allclose(
            _xi_multipoles(1, xi, bins), 0.0, atol=1e-12
        )
        np.testing.assert_allclose(
            _xi_multipoles(2, xi, bins), 0.0, atol=1e-12
        )

    @pytest.mark.parametrize(
        "mu_edges",
        [
            np.array([-1.0, 0.0, 1.0]),
            np.linspace(-1, 1, 9),
            np.array([-1.0, -0.3, 0.0, 0.4, 1.0]),
        ],
    )
    def test_piecewise_constant_xi_is_exact(self, mu_edges):
        # xi(mu) = sign(mu): xi_0 = 0, xi_1 = 3/2, xi_2 = 0, whatever the
        # bins, as long as mu = 0 is a bin edge.
        mids = 0.5 * (mu_edges[1:] + mu_edges[:-1])
        xi = np.sign(mids)[None, :, None]
        bins = (BinArray(mu_edges), BinArray([0.0, 1.0]))
        np.testing.assert_allclose(
            _xi_multipoles(0, xi, bins), 0.0, atol=1e-12
        )
        np.testing.assert_allclose(_xi_multipoles(1, xi, bins), 1.5)
        np.testing.assert_allclose(
            _xi_multipoles(2, xi, bins), 0.0, atol=1e-12
        )

    def test_converges_to_legendre_coefficients(self):
        # xi(mu) = a + b P1 + c P2 sampled as bin averages: fine bins recover
        # the coefficients (binning only loses the variation inside bins).
        a, b, c = -0.7, 0.3, 0.2
        legendre = __import__("scipy").special.legendre
        poly = a * legendre(0) + b * legendre(1) + c * legendre(2)
        mu_edges = np.linspace(-1, 1, 201)
        xi = _bin_average(poly, mu_edges)[None, :, None]
        bins = (BinArray(mu_edges), BinArray([0.0, 1.0]))
        np.testing.assert_allclose(_xi_multipoles(0, xi, bins), a)
        np.testing.assert_allclose(_xi_multipoles(1, xi, bins), b, rtol=1e-3)
        np.testing.assert_allclose(_xi_multipoles(2, xi, bins), c, rtol=1e-3)

    def test_stacked_monopole_is_the_mu_average(self, stats):
        out = stats.stack([np.arange(_N_VOIDS)])
        dmu = np.diff(np.asarray(_MU_S_BINS[0]))
        np.testing.assert_allclose(
            out.monopole_moment[0],
            0.5 * np.sum(out.xi_mu_s_map[0] * dmu[:, None], axis=0),
        )


# =============================================================================
# TestVelocities
# =============================================================================


def _tracer_velocities(voids, counts, i):
    """Velocities, unit vectors and distances of the tracers of void i."""
    v = voids.box.v_xyz_[counts.index[i]]
    xyz = counts.xyz[i]
    r_hat = xyz / np.linalg.norm(xyz, axis=1)[:, None]
    return v, r_hat, counts.dist[i]


class TestVelocities:

    @pytest.fixture
    def radial(self):
        return BinsScheeme(radial_bins=_RADIAL_BINS)

    @pytest.fixture
    def moving_voids(self):
        voids = _make_voids(n_voids=8)
        v_void = np.random.default_rng(1).normal(0, 100, (8, 3))
        voids.properties_.velocity = _VoidVelocity(velocity=v_void)
        return voids

    def _counts_and_sums(self, voids, radial):
        counts = voids.nn_search(
            r_min=0.0, r_max=70.0, search_type="fixed_scale"
        )
        sums = VoidSums.from_counts(voids, counts, radial)
        return counts, sums

    def test_observer_frame_matches_manual(self, synthetic_voids, radial):
        counts, sums = self._counts_and_sums(synthetic_voids, radial)
        edges = np.asarray(_RADIAL_BINS)
        for i in (0, 5):
            v, r_hat, dist = _tracer_velocities(synthetic_voids, counts, i)
            np.testing.assert_allclose(
                sums["obs_sum_rad_v"][i],
                np.histogram(dist, edges, weights=np.sum(v * r_hat, 1))[0],
            )
            np.testing.assert_allclose(
                sums["obs_sum_vy_2"][i],
                np.histogram(dist, edges, weights=v[:, 1] ** 2)[0],
            )
        # no known void velocity: no tracer enters the void frame
        assert not sums["vf_n_tracers"].any()

    def test_void_frame_subtracts_void_velocity(self, moving_voids, radial):
        counts, sums = self._counts_and_sums(moving_voids, radial)
        edges = np.asarray(_RADIAL_BINS)
        v_void = np.asarray(moving_voids.properties_.velocity)
        for i in range(len(moving_voids)):
            _, r_hat, dist = _tracer_velocities(moving_voids, counts, i)
            np.testing.assert_allclose(
                sums["vf_sum_vx"][i],
                sums["obs_sum_vx"][i] - v_void[i, 0] * sums["n_tracers"][i],
            )
            shift = np.histogram(dist, edges, weights=r_hat @ v_void[i])[0]
            np.testing.assert_allclose(
                sums["vf_sum_rad_v"][i],
                sums["obs_sum_rad_v"][i] - shift,
                atol=1e-8,
            )

    def test_profiles_in_both_frames(self, moving_voids, radial):
        result = VoidStatistics(radial)(moving_voids, batches=2)
        single = result.single()
        with np.errstate(invalid="ignore", divide="ignore"):
            expected = result.sums["vf_sum_rad_v"] / result.sums["n_tracers"]
        np.testing.assert_allclose(
            single.void_frame_radial_velocity, expected, equal_nan=True
        )
        assert single.obs_frame_velocity_x_dispersion is not None
        stacked = result.stack([np.arange(4), np.arange(4, 8)])
        assert stacked.void_frame_radial_velocity.shape == (2, 7)

    def test_nan_void_velocity_is_left_out(self, moving_voids, radial):
        """Voids with NaN velocity do not enter the void-frame profiles."""
        velocity = np.asarray(moving_voids.properties_.velocity).copy()
        velocity[[1, 4]] = np.nan
        moving_voids.properties_.velocity = _VoidVelocity(velocity=velocity)
        result = VoidStatistics(radial)(moving_voids)
        known = np.array([0, 2, 3, 5, 6, 7])
        stacked_all = result.stack([np.arange(8)])
        stacked_known = result.stack([known])
        np.testing.assert_allclose(
            stacked_all.void_frame_radial_velocity,
            stacked_known.void_frame_radial_velocity,
        )
        single = result.single()
        assert np.isnan(single.void_frame_radial_velocity[[1, 4]]).all()
        # the observer frame keeps every void
        assert np.isfinite(single.obs_frame_radial_velocity[[1, 4]]).any()

    def test_all_nan_velocity_gives_nan_void_frame(self, radial):
        voids = _make_voids(n_voids=5)
        voids.properties_.velocity = _VoidVelocity(
            velocity=np.full((5, 3), np.nan)
        )
        result = VoidStatistics(radial)(voids)
        assert not result.sums["vf_n_tracers"].any()
        assert np.isnan(result.single().void_frame_radial_velocity).all()
        stacked = result.stack([np.arange(5)])
        assert np.isnan(stacked.void_frame_radial_velocity).all()

    def test_box_without_velocities(self, radial):
        voids = _make_voids(n_voids=5, velocities=False)
        voids.properties_.velocity = _VoidVelocity(velocity=np.zeros((5, 3)))
        result = VoidStatistics(radial)(voids)
        assert set(result.sums.data) == {"n_tracers"}
        single = result.single()
        assert single.integrated_density is not None
        assert single.obs_frame_radial_velocity is None
        assert single.void_frame_radial_velocity is None

    def test_radial_velocity_of_an_analytic_outflow(self):
        """Tracers moving radially away from their void with speed
        ``A + H r`` (plus the void velocity): the void-frame profile is the
        mean of ``A + H r`` in each shell, also for a moving void that
        crosses the edge of the periodic box."""
        rng = np.random.default_rng(0)
        size, amplitude, hubble = 200.0, 100.0, 5.0
        xyz = rng.uniform(0, size, (100_000, 3))
        centers = np.array([[100.0, 100.0, 100.0], [5.0, 195.0, 100.0]])
        v_void = np.array([[0.0, 0.0, 0.0], [300.0, -200.0, 50.0]])
        rel = np.stack(
            [(xyz - c + size / 2) % size - size / 2 for c in centers]
        )
        near = np.argmin(np.linalg.norm(rel, axis=2), axis=0)
        rel = rel[near, np.arange(len(xyz))]
        dist = np.linalg.norm(rel, axis=1)
        vel = ((amplitude + hubble * dist) / dist)[:, None] * rel + v_void[
            near
        ]
        box = Box(
            size=size,
            x=xyz[:, 0],
            y=xyz[:, 1],
            z=xyz[:, 2],
            vx=vel[:, 0],
            vy=vel[:, 1],
            vz=vel[:, 2],
            mass=None,
        )
        props = GlobalProperties()
        props.radius = Radius(np.full(2, 10.0))
        props.velocity = _VoidVelocity(velocity=v_void)
        voids = VoidsSingle(
            method="t", box=box, centers_=centers, properties_=props
        )
        edges = np.arange(5.0, 31.0, 5.0)
        result = VoidStatistics(BinsScheeme(radial_bins=BinArray(edges)))(
            voids
        )
        # mean distance of uniform tracers in each shell
        mean_r = 0.75 * np.diff(edges**4) / np.diff(edges**3)
        np.testing.assert_allclose(
            result.single().void_frame_radial_velocity,
            np.tile(amplitude + hubble * mean_r, (2, 1)),
            rtol=0.01,
        )

    def test_no_velocity_sums_without_radial_bins(self, synthetic_voids):
        maps_only = BinsScheeme(mu_s_bins=_MU_S_BINS)
        result = VoidStatistics(maps_only)(synthetic_voids)
        assert set(result.sums.data) == {"n_tracers_mu_s"}

    def test_ensemble_with_void_velocity(self, radial):
        members = []
        for seed in (1, 2):
            voids = _make_voids(seed=seed, n_voids=4)
            voids.properties_.velocity = _VoidVelocity(
                velocity=np.full((4, 3), float(seed))
            )
            members.append(voids)
        ensemble = VoidsEnsemble.from_sources([_Source(m) for m in members])
        result = VoidStatistics(radial)(ensemble)
        expected = np.concatenate(
            [VoidStatistics(radial)(m).sums["vf_sum_vx"] for m in members]
        )
        np.testing.assert_allclose(result.sums["vf_sum_vx"], expected)


# =============================================================================
# TestEnsemble
# =============================================================================


class TestEnsemble:

    def test_ensemble_equals_concatenated_members(self, bins):
        members = [_make_voids(seed=s, n_voids=8) for s in (1, 2)]
        ensemble = VoidsEnsemble.from_sources([_Source(m) for m in members])
        result = VoidStatistics(bins)(ensemble, batches=2)

        assert len(result) == 16
        np.testing.assert_array_equal(result.catalogue_id, [0] * 8 + [1] * 8)
        assert result.volume == 2 * _BOX_SIZE**3
        assert result.n_tracers == 2 * _N_TRACERS
        for key in result.sums.data:
            expected = np.concatenate(
                [VoidStatistics(bins)(m).sums[key] for m in members]
            )
            np.testing.assert_array_equal(result.sums[key], expected)

    def test_stack_by_catalogue(self, bins):
        members = [_make_voids(seed=s, n_voids=8) for s in (1, 2)]
        ensemble = VoidsEnsemble.from_sources([_Source(m) for m in members])
        result = VoidStatistics(bins)(ensemble)
        per_catalogue = result.stack(
            [np.flatnonzero(result.catalogue_id == i) for i in range(2)]
        )
        assert per_catalogue.integrated_density.shape[0] == 2


# =============================================================================
# TestRadiusProperty — isolated checks for Radius as used in the workflow
# =============================================================================


class TestRadiusProperty:

    def test_radius_construction(self):
        radii = np.linspace(10, 50, 20)
        r = Radius(radius=radii)
        assert len(r) == 20

    def test_filter_by_range_returns_indices(self):
        radii = np.array([10.0, 25.0, 35.0, 50.0])
        r = Radius(radius=radii)
        idx = r.filter_by_range((24.0, np.inf))
        assert set(idx) == {1, 2, 3}

    def test_filter_by_range_all_pass(self):
        radii = np.linspace(_R_MIN, _R_MAX, _N_VOIDS)
        r = Radius(radius=radii)
        idx = r.filter_by_range((0.0, np.inf))
        assert len(idx) == _N_VOIDS

    def test_filter_by_range_none_pass(self):
        radii = np.linspace(_R_MIN, _R_MAX, _N_VOIDS)
        r = Radius(radius=radii)
        idx = r.filter_by_range((1000.0, np.inf))
        assert len(idx) == 0

    def test_filter_by_bins_returns_list(self):
        radii = np.linspace(_R_MIN, _R_MAX, _N_VOIDS)
        r = Radius(radius=radii)
        result = r.filter_by_bins(_RADIUS_PROP_BINS)
        assert isinstance(result, list)
        assert len(result) == len(_RADIUS_PROP_BINS) - 1


# =============================================================================
# TestDeltaEnvProperty — isolated checks for DeltaEnv as used in the workflow
# =============================================================================


class TestDeltaEnvProperty:

    def test_denv_construction(self):
        denv = np.random.default_rng(_SEED).uniform(-1, 0, _N_VOIDS)
        d = DeltaEnv(denv=denv)
        assert len(d) == _N_VOIDS

    def test_denv_values_accessible(self):
        denv = np.array([-0.9, -0.5, -0.1])
        d = DeltaEnv(denv=denv)
        np.testing.assert_array_equal(d.denv, denv)

    def test_filter_by_bins_partitions_correctly(self):
        # 10 values uniformly distributed in [-1, 0]
        denv = np.linspace(-1.0, 0.0, 10)
        d = DeltaEnv(denv=denv)
        bins_array = BinArray(np.array([-1.0, -0.5, 0.1]))  # 2 bins
        result = d.filter_by_bins(bins_array)
        # All 10 values must appear exactly once across all bins
        all_indices = np.concatenate(result)
        assert len(all_indices) == 10
        assert len(set(all_indices)) == 10


# =============================================================================
# TestGlobalPropertiesIntegration — tests that properties_ on Voids works
# =============================================================================


class TestGlobalPropertiesIntegration:

    def test_can_set_radius_on_frozen_voids_properties(self, synthetic_voids):
        """properties_ is mutable even though Voids is frozen=True."""
        assert hasattr(synthetic_voids.properties_, "radius")

    def test_can_set_denv_on_frozen_voids_properties(self, synthetic_voids):
        assert hasattr(synthetic_voids.properties_, "denv")

    def test_properties_radius_length_matches_voids(self, synthetic_voids):
        assert len(synthetic_voids.properties_.radius) == len(synthetic_voids)

    def test_properties_denv_length_matches_voids(self, synthetic_voids):
        assert len(synthetic_voids.properties_.denv) == len(synthetic_voids)

    def test_properties_to_dict_has_radius_and_denv(self, synthetic_voids):
        d = synthetic_voids.properties_.to_dict
        assert "radius" in d
        assert "denv" in d

    def test_properties_mismatched_length_raises(self, synthetic_voids):
        """Adding a property with the wrong length must raise."""
        wrong_len = _N_VOIDS + 1
        with pytest.raises(ValueError):
            synthetic_voids.properties_.bad_prop = Radius(
                radius=np.ones(wrong_len),
            )


# =============================================================================
# Integration test — requires network access and Google Drive
# =============================================================================


@pytest.mark.integration
def test_full_workflow_with_real_sparkling_catalog(sparkling_voids):
    """End-to-end test using the real Sparkling void catalog.

    Downloads tracers and voids from Google Drive.
    Marks: 'integration' — skip with  pytest -m 'not integration'
    """
    legacy = sparkling_voids()
    vol = legacy.box.size**3

    props = GlobalProperties()
    props.radius = Radius(radius=legacy.extra_.radius)
    props.denv = DeltaEnv(
        denv=np.random.default_rng(_SEED).uniform(-1, 0, len(legacy)),
    )
    voids = VoidsSingle(
        method=legacy.method,
        box=legacy.box,
        centers_=legacy.centers_,
        properties_=props,
    )
    voids = voids.filter_by_index(
        voids.properties_.radius.filter_by_range((8.0, np.inf))
    )

    bins = BinsScheeme(
        radial_bins=BinArray(np.arange(0, 100, 1)),
        mu_s_bins=(
            BinArray(np.linspace(-1, 1, 20)),
            BinArray(np.linspace(0, 100, 50)),
        ),
        sigma_pi_bins=(
            BinArray(np.linspace(0, 100, 50)),
            BinArray(np.linspace(0, 100, 50)),
        ),
    )
    binsp = {
        "radius": np.linspace(0, 100, 3),
        "denv": np.linspace(-1, 1, 20),
    }

    stats = VoidStatistics(bins_scheeme=bins)(voids, batches=10)

    assert stats.n_voids == len(voids)
    assert stats.volume == pytest.approx(vol)
    assert stats.n_tracers == len(voids.box)
    assert stats.single().integrated_density.shape == (len(voids), 99)
    stacked = stats.stacked(binsp)
    assert set(stacked.to_dict) == {"radius", "denv"}
