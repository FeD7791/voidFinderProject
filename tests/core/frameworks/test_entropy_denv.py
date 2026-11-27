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

"""Tests for the entropy strategy of denv."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.core.frameworks.strategies.denv import _entropy
from voidfindertk.core.frameworks.strategies.denv import entropy
from voidfindertk.core.frameworks.strategies.radius import integrated_delta
from voidfindertk.core.voids.periodic import VoidsEnsemble, VoidsSingle
from voidfindertk.core.voids.properties import (
    DeltaEnv,
    GlobalProperties,
    Radius,
)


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
    radius = np.asarray(integrated_delta(voids, batches=3, r_max=40))
    return with_radius(voids, radius)


# =============================================================================
# TESTS
# =============================================================================


def test_normalized_profiles_match_counting(sample):
    """Delta(<k R) = N(<k R) / (n_mean 4/3 pi (k R)^3) - 1, with N counted by
    brute force (periodic distances)."""
    k_bins = np.array([0.5, 1.0, 1.5, 2.0])
    voids = sample.filter_by_index(np.arange(5))
    profiles = _entropy.integrated_delta_at_scales(
        voids, batches=2, k_bins=k_bins
    )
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


def test_analysis_is_in_units_of_the_radius(sample):
    k_bins = np.arange(1, 2.5, 0.05)
    denv = entropy(sample, k_bins=k_bins)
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
    denv = np.asarray(entropy(with_radius(sample, radius)))
    assert np.isnan(denv[[0, 3]]).all()
    assert np.isfinite(np.delete(denv, [0, 3])).all()


def test_no_void_with_radius_gives_nan_kmax(sample):
    kmax, entropymax = _entropy.find_kmax(
        np.full(3, np.nan), np.array([1.0, 1.1, 1.2])
    )
    assert np.isnan(kmax) and np.isnan(entropymax)

    no_radius = with_radius(sample, np.full(len(sample), np.nan))
    denv = entropy(no_radius)
    assert np.isnan(np.asarray(denv)).all()
    assert np.isnan(denv.entropy_analysis.kmax)


def test_find_kmax_ignores_undefined_entropy():
    kmax, entropymax = _entropy.find_kmax(
        np.array([np.nan, 0.5, 1.2, 0.9]), np.array([1.0, 1.1, 1.2, 1.3])
    )
    assert kmax == 1.2 and entropymax == 1.2


def test_parameters_are_recorded(sample):
    out = sample.to_framework(denv="entropy", k_bins=[1.0, 1.5])
    params = out.framework.parameters["denv"]["parameters"]
    assert params["k_bins"] == [1.0, 1.5]
    assert "discretization_bins" in params


def test_filtering_keeps_the_sample_analysis(sample):
    denv = entropy(sample)
    assert denv.filter_by_index([0, 1]).entropy_analysis is (
        denv.entropy_analysis
    )


def test_an_ensemble_uses_the_whole_sample():
    """One kmax for every void of every catalogue (the same as for the
    catalogues joined in one sample)."""
    members = [voids_with_environments(seed=s, n_tracers=60_000, n_voids=10)
               for s in (1, 2)]
    with_radii = [
        with_radius(m, np.asarray(integrated_delta(m, r_max=40)))
        for m in members
    ]
    ensemble = VoidsEnsemble.from_sources([Source(m) for m in with_radii])
    denv = entropy(ensemble, batches=2)
    analysis = denv.entropy_analysis
    assert analysis.integrated_delta.shape == (20, len(analysis.k_bins))
    assert np.isfinite(analysis.kmax)
    # denv of every void is its contrast at the single kmax
    at_kmax = np.flatnonzero(analysis.k_bins == analysis.kmax)[0]
    np.testing.assert_array_equal(
        np.asarray(denv), analysis.integrated_delta[:, at_kmax]
    )

