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

Covers the full workflow:
  BinsScheeme + BinsProperties → VoidStatistics
  → attach Radius / DeltaEnv to Voids.properties_
  → update() with prefilter
  → profiles() shape and keys

Unit tests use a small synthetic dataset so the suite stays fast.
One integration test (marked 'integration') downloads a real Sparkling
catalog from Google Drive and runs the same workflow end-to-end.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np
import pytest

from voidfindertk.core.binning import BinArray, BinsProperties, BinsScheeme
from voidfindertk.core.catalogue.catalogue import Box
from voidfindertk.core.voids import Voids
from voidfindertk.core.voids.properties import DeltaEnv, Radius
from voidfindertk.core.voids.stats import VoidStatistics


# =============================================================================
# CONSTANTS  — keep the synthetic dataset tiny so the NN search is fast
# =============================================================================

_SEED = 42
_BOX_SIZE = 500.0          # Mpc
_N_TRACERS = 5_000         # tracers in the box
_N_VOIDS = 30              # synthetic void centers
_R_MIN = 15.0              # Mpc — minimum void radius in the fixture
_R_MAX = 50.0              # Mpc — maximum void radius in the fixture

# Radial bins go up to 80 Mpc, well above _R_MAX, so every void has
# at least a few shells with tracers inside.
_RADIAL_BINS = BinArray(np.arange(0, 80, 10))
_MU_S_BINS = (BinArray(np.linspace(-1, 1, 6)), BinArray(np.linspace(0, 80, 10)))
_SIGMA_PI_BINS = (BinArray(np.linspace(0, 80, 10)), BinArray(np.linspace(0, 80, 10)))

# BinsProperties bins must cover [_R_MIN, _R_MAX] and [-1, 0] for denv
_RADIUS_PROP_BINS = BinArray(np.array([10.0, 30.0, 55.0]))   # 2 bins
_DENV_PROP_BINS = BinArray(np.linspace(-1.0, 0.1, 5))        # 4 bins


# =============================================================================
# MODULE-SCOPED FIXTURES
# (scope="module" avoids re-running the NN search for every test)
# =============================================================================


@pytest.fixture(scope="module")
def bins():
    """Minimal BinsScheeme for unit tests."""
    return BinsScheeme(
        radial_bins=_RADIAL_BINS,
        mu_s_bins=_MU_S_BINS,
        sigma_pi_bins=_SIGMA_PI_BINS,
    )


@pytest.fixture(scope="module")
def bins_properties():
    """BinsProperties with radius and denv consistent with the synthetic voids."""
    return BinsProperties(
        radius=_RADIUS_PROP_BINS,
        denv=_DENV_PROP_BINS,
    )


@pytest.fixture(scope="module")
def synthetic_voids():
    """Small but realistic synthetic Voids object.

    Box: 5 000 tracers in a 500 Mpc cube.
    Voids: 30 centers with radii in [15, 50] Mpc.
    Properties: Radius from extra_, DeltaEnv drawn at random.
    """
    rng = np.random.default_rng(_SEED)

    coords = rng.uniform(0, _BOX_SIZE, (_N_TRACERS, 3))
    vels = rng.uniform(-220, 220, (_N_TRACERS, 3))
    masses = rng.uniform(1e10, 1e12, _N_TRACERS)

    box = Box(
        size=_BOX_SIZE,
        x=coords[:, 0],
        y=coords[:, 1],
        z=coords[:, 2],
        vx=vels[:, 0],
        vy=vels[:, 1],
        vz=vels[:, 2],
        mass=masses,
    )

    centers = rng.uniform(60, _BOX_SIZE - 60, (_N_VOIDS, 3))
    radii = rng.uniform(_R_MIN, _R_MAX, _N_VOIDS)
    denv_values = rng.uniform(-1.0, 0.0, _N_VOIDS)

    voids = Voids(
        method="synthetic",
        box=box,
        centers_=centers,
        extra_={"radius": radii},
    )

    # Attach properties — Voids is frozen but GlobalProperties is mutable
    vol = _BOX_SIZE ** 3
    voids.properties_.radius = Radius(radii, catalogue_volume=vol)
    voids.properties_.denv = DeltaEnv(denv_values, catalogue_volume=vol)

    return voids


@pytest.fixture(scope="module")
def vs_updated(bins, bins_properties, synthetic_voids):
    """VoidStatistics after a single update() call with a prefilter.

    prefilter: keep only voids with radius >= _R_MIN (all 30 in the fixture,
    since they were generated with radii >= _R_MIN; the filter is kept to
    verify that the filtering path is exercised).
    """
    vs = VoidStatistics(bins_scheeme=bins, bins_properties=bins_properties)
    prefilter = synthetic_voids.properties_.radius.filter_by_range(
        (_R_MIN, np.inf)
    )
    vs.update(voids=synthetic_voids, batches=3, prefilter_index=prefilter)
    return vs


@pytest.fixture(scope="module")
def vs_updated_no_binsp(bins, synthetic_voids):
    """VoidStatistics without bins_properties, after update()."""
    vs = VoidStatistics(bins_scheeme=bins)
    vs.update(voids=synthetic_voids, batches=3)
    return vs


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
# TestBinsProperties
# =============================================================================


class TestBinsProperties:
    """Construction and dict interface for BinsProperties."""

    def test_construction_with_radius_and_denv(self, bins_properties):
        assert bins_properties is not None

    def test_radius_stored_as_bin_array(self, bins_properties):
        assert isinstance(bins_properties.radius, BinArray)

    def test_denv_stored_as_bin_array(self, bins_properties):
        assert isinstance(bins_properties.denv, BinArray)

    def test_to_dict_has_radius_key(self, bins_properties):
        assert "radius" in bins_properties.to_dict

    def test_to_dict_has_denv_key(self, bins_properties):
        assert "denv" in bins_properties.to_dict

    def test_radius_values_match_input(self, bins_properties):
        np.testing.assert_array_equal(
            bins_properties.radius.values, _RADIUS_PROP_BINS.values
        )


    def test_non_bin_array_raises(self):
        with pytest.raises(TypeError):
            BinsProperties(radius=np.array([0.0, 10.0, 20.0]))


# =============================================================================
# TestVoidStatisticsConstruction
# =============================================================================


class TestVoidStatisticsConstruction:
    """VoidStatistics initial state right after construction."""

    def test_construction_without_bins_properties(self, bins):
        vs = VoidStatistics(bins_scheeme=bins)
        assert vs is not None

    def test_construction_with_bins_properties(self, bins, bins_properties):
        vs = VoidStatistics(bins_scheeme=bins, bins_properties=bins_properties)
        assert vs is not None

    def test_initial_n_voids_is_zero(self, bins):
        vs = VoidStatistics(bins_scheeme=bins)
        assert vs.n_voids == 0

    def test_initial_volume_is_zero(self, bins):
        vs = VoidStatistics(bins_scheeme=bins)
        assert vs.volume == 0.0

    def test_initial_n_tracers_is_zero(self, bins):
        vs = VoidStatistics(bins_scheeme=bins)
        assert vs.n_tracers == 0

    def test_bins_scheeme_accessible(self, bins):
        vs = VoidStatistics(bins_scheeme=bins)
        assert vs.bins_scheeme is bins

    def test_globalp_is_empty_on_init(self, bins):
        vs = VoidStatistics(bins_scheeme=bins)
        assert len(vs.globalp.to_dict) == 0


# =============================================================================
# TestVoidStatisticsUpdate
# =============================================================================


class TestVoidStatisticsUpdate:
    """Verify that update() correctly accumulates catalogue-level counters."""

    def test_n_voids_positive_after_update(self, vs_updated):
        assert vs_updated.n_voids > 0

    def test_n_voids_equals_filtered_count(self, bins, bins_properties, synthetic_voids):
        """n_voids must equal the number of voids that passed the prefilter."""
        vs = VoidStatistics(bins_scheeme=bins, bins_properties=bins_properties)
        prefilter = synthetic_voids.properties_.radius.filter_by_range(
            (_R_MIN, np.inf)
        )
        expected = int(len(prefilter))
        vs.update(voids=synthetic_voids, batches=3, prefilter_index=prefilter)
        assert vs.n_voids == expected

    def test_n_voids_without_prefilter_equals_total(
        self, bins, bins_properties, synthetic_voids
    ):
        vs = VoidStatistics(bins_scheeme=bins, bins_properties=bins_properties)
        vs.update(voids=synthetic_voids, batches=3)
        assert vs.n_voids == _N_VOIDS

    def test_volume_equals_box_size_cubed(self, vs_updated):
        assert vs_updated.volume == pytest.approx(_BOX_SIZE ** 3)

    def test_n_tracers_equals_len_box(self, vs_updated):
        assert vs_updated.n_tracers == _N_TRACERS

    def test_two_updates_double_n_voids(
        self, bins, bins_properties, synthetic_voids
    ):
        vs = VoidStatistics(bins_scheeme=bins, bins_properties=bins_properties)
        vs.update(voids=synthetic_voids, batches=3)
        vs.update(voids=synthetic_voids, batches=3)
        assert vs.n_voids == 2 * _N_VOIDS

    def test_two_updates_double_volume(
        self, bins, bins_properties, synthetic_voids
    ):
        vs = VoidStatistics(bins_scheeme=bins, bins_properties=bins_properties)
        vs.update(voids=synthetic_voids, batches=3)
        vs.update(voids=synthetic_voids, batches=3)
        assert vs.volume == pytest.approx(2 * _BOX_SIZE ** 3)

    def test_two_updates_double_n_tracers(
        self, bins, bins_properties, synthetic_voids
    ):
        vs = VoidStatistics(bins_scheeme=bins, bins_properties=bins_properties)
        vs.update(voids=synthetic_voids, batches=3)
        vs.update(voids=synthetic_voids, batches=3)
        assert vs.n_tracers == 2 * _N_TRACERS

    def test_strict_prefilter_gives_fewer_voids(
        self, bins, bins_properties, synthetic_voids
    ):
        """A tighter radius cut must yield fewer accumulated voids."""
        vs_all = VoidStatistics(bins_scheeme=bins, bins_properties=bins_properties)
        vs_all.update(voids=synthetic_voids, batches=3)

        # Cut at the midpoint — roughly half the voids should pass
        mid_radius = (_R_MIN + _R_MAX) / 2
        vs_cut = VoidStatistics(bins_scheeme=bins, bins_properties=bins_properties)
        prefilter = synthetic_voids.properties_.radius.filter_by_range(
            (mid_radius, np.inf)
        )
        vs_cut.update(
            voids=synthetic_voids, batches=3, prefilter_index=prefilter
        )
        assert vs_cut.n_voids <= vs_all.n_voids

    @pytest.mark.parametrize("batches", [0, _N_VOIDS + 1])
    def test_invalid_batches_raises_and_keeps_state(
        self, bins, bins_properties, synthetic_voids, batches
    ):
        """batches outside [1, n_voids] must raise before any accumulation."""
        vs = VoidStatistics(bins_scheeme=bins, bins_properties=bins_properties)
        with pytest.raises(ValueError, match="batches"):
            vs.update(voids=synthetic_voids, batches=batches)
        assert vs.n_voids == 0
        assert vs.volume == 0
        assert vs.n_tracers == 0
        assert vs.globalp.to_dict == {}

    def test_prefilter_leaving_fewer_voids_than_batches_raises(
        self, bins, bins_properties, synthetic_voids
    ):
        vs = VoidStatistics(bins_scheeme=bins, bins_properties=bins_properties)
        prefilter = synthetic_voids.properties_.radius.filter_by_range(
            (_R_MAX + 1.0, np.inf)
        )
        with pytest.raises(ValueError, match="prefilter_index"):
            vs.update(voids=synthetic_voids, batches=3, prefilter_index=prefilter)
        assert vs.n_voids == 0

    def test_globalp_has_radius_after_update(self, vs_updated):
        assert "radius" in vs_updated.globalp.to_dict

    def test_globalp_has_denv_after_update(self, vs_updated):
        assert "denv" in vs_updated.globalp.to_dict

    def test_globalp_radius_length_matches_n_voids(self, vs_updated):
        assert len(vs_updated.globalp.radius) == vs_updated.n_voids

    def test_globalp_denv_length_matches_n_voids(self, vs_updated):
        assert len(vs_updated.globalp.denv) == vs_updated.n_voids


# =============================================================================
# TestVoidStatisticsProfiles
# =============================================================================


class TestVoidStatisticsProfiles:
    """Verify the structure returned by profiles()."""

    def test_profiles_returns_namespace(self, vs_updated):
        result = vs_updated.profiles()
        assert hasattr(result, "to_dict")

    def test_profiles_has_single_key(self, vs_updated):
        result = vs_updated.profiles()
        assert hasattr(result, "single")

    def test_profiles_has_stacked_key_when_bins_properties_set(
        self, vs_updated
    ):
        result = vs_updated.profiles()
        assert hasattr(result, "stacked")

    def test_profiles_no_stacked_key_without_bins_properties(
        self, vs_updated_no_binsp
    ):
        result = vs_updated_no_binsp.profiles()
        assert not hasattr(result, "stacked")

    def test_profiles_stacked_has_radius_key(self, vs_updated):
        result = vs_updated.profiles()
        assert hasattr(result.stacked, "radius")

    def test_profiles_stacked_has_denv_key(self, vs_updated):
        result = vs_updated.profiles()
        assert hasattr(result.stacked, "denv")

    def test_profiles_single_is_not_none(self, vs_updated):
        result = vs_updated.profiles()
        assert result.single is not None

    def test_profiles_stacked_radius_is_not_none(self, vs_updated):
        result = vs_updated.profiles()
        assert result.stacked.radius is not None

    def test_profiles_stacked_denv_is_not_none(self, vs_updated):
        result = vs_updated.profiles()
        assert result.stacked.denv is not None


# =============================================================================
# TestRadiusProperty — isolated checks for Radius as used in the workflow
# =============================================================================


class TestRadiusProperty:

    def test_radius_construction(self):
        radii = np.linspace(10, 50, 20)
        r = Radius(radius=radii, catalogue_volume=_BOX_SIZE ** 3)
        assert len(r) == 20

    def test_filter_by_range_returns_indices(self):
        radii = np.array([10.0, 25.0, 35.0, 50.0])
        r = Radius(radius=radii, catalogue_volume=_BOX_SIZE ** 3)
        idx = r.filter_by_range((24.0, np.inf))
        assert set(idx) == {1, 2, 3}

    def test_filter_by_range_all_pass(self):
        radii = np.linspace(_R_MIN, _R_MAX, _N_VOIDS)
        r = Radius(radius=radii, catalogue_volume=_BOX_SIZE ** 3)
        idx = r.filter_by_range((0.0, np.inf))
        assert len(idx) == _N_VOIDS

    def test_filter_by_range_none_pass(self):
        radii = np.linspace(_R_MIN, _R_MAX, _N_VOIDS)
        r = Radius(radius=radii, catalogue_volume=_BOX_SIZE ** 3)
        idx = r.filter_by_range((1000.0, np.inf))
        assert len(idx) == 0

    def test_filter_by_bins_returns_list(self):
        radii = np.linspace(_R_MIN, _R_MAX, _N_VOIDS)
        r = Radius(radius=radii, catalogue_volume=_BOX_SIZE ** 3)
        result = r.filter_by_bins(_RADIUS_PROP_BINS)
        assert isinstance(result, list)
        assert len(result) == len(_RADIUS_PROP_BINS) - 1


# =============================================================================
# TestDeltaEnvProperty — isolated checks for DeltaEnv as used in the workflow
# =============================================================================


class TestDeltaEnvProperty:

    def test_denv_construction(self):
        denv = np.random.default_rng(_SEED).uniform(-1, 0, _N_VOIDS)
        d = DeltaEnv(denv=denv, catalogue_volume=_BOX_SIZE ** 3)
        assert len(d) == _N_VOIDS

    def test_denv_values_accessible(self):
        denv = np.array([-0.9, -0.5, -0.1])
        d = DeltaEnv(denv=denv, catalogue_volume=_BOX_SIZE ** 3)
        np.testing.assert_array_equal(d.denv, denv)

    def test_filter_by_bins_partitions_correctly(self):
        # 10 values uniformly distributed in [-1, 0]
        denv = np.linspace(-1.0, 0.0, 10)
        d = DeltaEnv(denv=denv, catalogue_volume=_BOX_SIZE ** 3)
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
                catalogue_volume=_BOX_SIZE ** 3,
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
    voids = sparkling_voids()

    # Bins matching the user's reference workflow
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
    binsp = BinsProperties(
        radius=BinArray(np.linspace(0, 100, 3)),
        denv=BinArray(np.linspace(-1, 1, 20)),
    )

    vol = voids.box.size ** 3
    voids.properties_.radius = Radius(
        radius=voids.extra_.radius, catalogue_volume=vol
    )
    voids.properties_.denv = DeltaEnv(
        denv=np.random.default_rng(_SEED).uniform(-1, 0, len(voids)),
        catalogue_volume=vol,
    )

    vs = VoidStatistics(bins_scheeme=bins, bins_properties=binsp)

    prefilter = voids.properties_.radius.filter_by_range((8.0, np.inf))
    vs.update(voids=voids, batches=10, prefilter_index=prefilter)

    # Basic sanity on accumulated counters
    assert vs.n_voids == len(prefilter)
    assert vs.volume == pytest.approx(voids.box.size ** 3)
    assert vs.n_tracers == len(voids.box)

    # profiles() must return single and stacked
    result = vs.profiles()
    assert hasattr(result, "single")
    assert hasattr(result, "stacked")
    assert hasattr(result.stacked, "radius")
    assert hasattr(result.stacked, "denv")
