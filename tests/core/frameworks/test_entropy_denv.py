#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# =============================================================================
# DOCS
# =============================================================================

"""Tests for the EntropyDenv strategy."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

import pytest

from voidfindertk.core.binning import BinArray, BinsScheeme
from voidfindertk.core.catalogue import Box
from voidfindertk.core.frameworks.strategies.denv.entropy import (
    DeltaEnvCalculator,
)
from voidfindertk.core.frameworks.strategies.denv.entropy_denv import (
    EntropyDenv,
    _get_normalized_profiles,
)
from voidfindertk.core.frameworks.strategies.radius import (
    IntegratedDeltaRadius,
)
from voidfindertk.core.voids.periodic import VoidsEnsemble, VoidsSingle
from voidfindertk.core.voids.properties import (
    DeltaEnv,
    GlobalProperties,
    Radius,
)
from voidfindertk.core.voids.stats import VoidStatistics


# =============================================================================
# HELPERS
# =============================================================================

_L = 200.0


def voids_with_environments(seed=11, n_tracers=150_000, n_voids=40):
    """Empty spheres surrounded by shells of different densities."""
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, _L, (n_tracers, 3))
    centers = rng.uniform(0, _L, (n_voids, 3))
    radii = rng.uniform(8, 14, n_voids)
    keep_shell = rng.uniform(0.4, 1.0, n_voids)
    keep = np.ones(len(xyz), bool)
    for c, r, f in zip(centers, radii, keep_shell):
        d = xyz - c
        d -= _L * np.round(d / _L)
        d = np.linalg.norm(d, axis=1)
        keep &= d >= r
        shell = (d > 1.2 * r) & (d < 2.5 * r)
        keep &= ~(shell & (rng.uniform(size=len(xyz)) > f))
    xyz = xyz[keep]
    box = Box(
        size=_L, x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2],
        vx=None, vy=None, vz=None, mass=None,
    )
    return VoidsSingle(method="env", box=box, centers_=centers)


def with_radius(voids, radius):
    """The sample with only the given radius as property."""
    props = GlobalProperties()
    props.radius = Radius(radius=radius)
    return attrs.evolve(voids, properties_=props)


@attrs.define
class Source:
    voids: VoidsSingle

    def load(self):
        return self.voids


@pytest.fixture(scope="module")
def sample():
    voids = voids_with_environments()
    radius = np.asarray(IntegratedDeltaRadius(r_max=40)(voids, batches=3))
    return with_radius(voids, radius)


def old_entropy_method(sample, radial_bins):
    """The method used until now: binned integrated density profiles,
    interpolated in r / R (DeltaEnvCalculator.entropy_pipeline)."""
    bins = BinsScheeme(radial_bins=radial_bins)
    profiles = VoidStatistics(bins)(sample, batches=3).single()
    calculator = DeltaEnvCalculator(
        integrated_delta=profiles.integrated_density, dist=radial_bins.mids
    )
    denv = calculator.entropy_pipeline(
        threshold_radius=np.asarray(sample.properties_.radius)
    )
    return denv, calculator.entropy_analysis


# =============================================================================
# TESTS
# =============================================================================


def test_normalized_profiles_match_counting(sample):
    """Delta(<k R) = N(<k R) / (n_mean 4/3 pi (k R)^3) - 1, with N counted by
    brute force (periodic distances)."""
    k_bins = np.array([0.5, 1.0, 1.5, 2.0])
    voids = sample.filter_by_index(np.arange(5))
    profiles = _get_normalized_profiles(voids, batches=2, k_bins=k_bins)
    xyz = voids.box.xyz_
    radius = np.asarray(voids.properties_.radius)
    for i, (center, r) in enumerate(zip(np.asarray(voids.centers_), radius)):
        d = xyz - center
        d -= _L * np.round(d / _L)
        d = np.linalg.norm(d, axis=1)
        n_within = np.array([(d < k * r).sum() for k in k_bins])
        volume = 4 / 3 * np.pi * (k_bins * r) ** 3
        np.testing.assert_allclose(
            profiles[i], n_within / (sample.mean_density * volume) - 1
        )


def test_matches_the_previous_method(sample):
    """Exact contrasts instead of binned + interpolated profiles: the same
    Delta(k) of every void, so the same denv at a given scale. (kmax itself
    may move by a few k steps: with few voids the entropy is flat near its
    maximum.)"""
    old_denv, old = old_entropy_method(
        sample, BinArray(np.arange(0, 40.5, 0.5))
    )
    new = EntropyDenv()(sample, batches=3).entropy_analysis
    k_bins = new.k_bins
    old_delta = np.vstack([p(k_bins) for p in old.norm_profiles])
    assert np.mean(np.abs(new.integrated_delta - old_delta)) < 0.015
    at_old_kmax = np.argmin(np.abs(k_bins - old.kmax))
    difference = np.abs(new.integrated_delta[:, at_old_kmax] - old_denv)
    # The old profiles are interpolated between bins: they differ most where
    # a profile changes sharply (the edge of a shell around a small void).
    assert np.median(difference) < 0.01
    assert difference.max() < 0.1


def test_analysis_is_in_units_of_the_radius(sample):
    k_bins = np.arange(1, 2.5, 0.05)
    denv = EntropyDenv(k_bins=k_bins)(sample)
    assert isinstance(denv, DeltaEnv)
    analysis = denv.entropy_analysis
    np.testing.assert_array_equal(analysis.dist, k_bins)
    assert analysis.integrated_delta.shape == (len(sample), len(k_bins))
    assert np.all(analysis.threshold_radius == 1)
    # Delta(<R) is the radius threshold, -0.8
    np.testing.assert_allclose(
        analysis.integrated_delta[:, 0], -0.8, atol=0.05
    )


def test_voids_without_radius_get_nan(sample):
    radius = np.asarray(sample.properties_.radius).copy()
    radius[[0, 3]] = np.nan
    denv = np.asarray(EntropyDenv()(with_radius(sample, radius)))
    assert np.isnan(denv[[0, 3]]).all()
    assert np.isfinite(np.delete(denv, [0, 3])).all()


def test_no_void_with_radius_gives_nan_kmax(sample):
    calculator = DeltaEnvCalculator(integrated_delta=[[0.0]], dist=[1.0])
    best = calculator.find_kmax(np.full(3, np.nan), np.array([1.0, 1.1, 1.2]))
    assert np.isnan(best.kmax) and np.isnan(best.entropymax)

    no_radius = with_radius(sample, np.full(len(sample), np.nan))
    denv = EntropyDenv()(no_radius)
    assert np.isnan(np.asarray(denv)).all()
    assert np.isnan(denv.entropy_analysis.kmax)


def test_find_kmax_ignores_undefined_entropy():
    calculator = DeltaEnvCalculator(integrated_delta=[[0.0]], dist=[1.0])
    best = calculator.find_kmax(
        np.array([np.nan, 0.5, 1.2, 0.9]), np.array([1.0, 1.1, 1.2, 1.3])
    )
    assert best.kmax == 1.2 and best.entropymax == 1.2


def test_parameters():
    params = EntropyDenv(k_bins=[1.0, 1.5]).parameters()
    assert params["k_bins"] == [1.0, 1.5]
    assert "discretization_bins" in params


def test_filtering_keeps_the_sample_analysis(sample):
    denv = EntropyDenv()(sample)
    assert denv.filter_by_index([0, 1]).entropy_analysis is (
        denv.entropy_analysis
    )


def test_an_ensemble_uses_the_whole_sample():
    """One kmax for every void of every catalogue (the same as for the
    catalogues joined in one sample)."""
    members = [voids_with_environments(seed=s, n_tracers=60_000, n_voids=10)
               for s in (1, 2)]
    with_radii = [
        with_radius(m, np.asarray(IntegratedDeltaRadius(r_max=40)(m)))
        for m in members
    ]
    ensemble = VoidsEnsemble.from_sources([Source(m) for m in with_radii])
    denv = EntropyDenv()(ensemble, batches=2)
    analysis = denv.entropy_analysis
    assert analysis.integrated_delta.shape == (20, len(analysis.k_bins))
    assert np.isfinite(analysis.kmax)
    # denv of every void is its contrast at the single kmax
    at_kmax = np.flatnonzero(analysis.k_bins == analysis.kmax)[0]
    np.testing.assert_array_equal(
        np.asarray(denv), analysis.integrated_delta[:, at_kmax]
    )

