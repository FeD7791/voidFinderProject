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

"""Tests for voidfindertk.core.frameworks.

The integrated density framework is checked on boxes with carved voids: an
empty sphere of radius R in a uniform field has an integrated density
contrast -(R/r)^3 outside it, so the radius defined by delta = -0.8 is
R / 0.8**(1/3) (up to shot noise).
"""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

import pytest

from voidfindertk.core.binning import BinArray, BinsScheeme
from voidfindertk.core.catalogue import Box
from voidfindertk.core.frameworks import (
    DefaultFramework,
    IntegratedDensityFramework,
)
from voidfindertk.core.frameworks import SharedCounts
from voidfindertk.core.frameworks.framework_abc import FrameworksABC, _to_json
from voidfindertk.core.frameworks.integrated_density_framework import (
    IntegratedDensityCounts,
)
from voidfindertk.core.frameworks.strategies.denv import (
    EntropyAnalysis,
)
from voidfindertk.core.frameworks.strategies.tracers import find_tracers
from voidfindertk.core.frameworks.strategies.velocity import (
    check_radius_range,
    mean_velocity_within_radius_range,
)
from voidfindertk.core.voids.periodic import VoidsEnsemble, VoidsSingle
from voidfindertk.core.voids.properties import (
    DeltaEnv,
    GlobalProperties,
    Radius,
    Tracers,
    Velocity,
)
from voidfindertk.core.voids.properties.geometry import Geometry
from voidfindertk.core.voids.voids_abc import FrameworkInfo


# =============================================================================
# HELPERS
# =============================================================================

_L = 300.0
_DELTA = -0.8
_EXPECTED_FACTOR = 1 / 0.8 ** (1 / 3)  # radius / carved R for delta = -0.8
_BINS = BinsScheeme(radial_bins=BinArray(np.linspace(0, 60, 31)))


def carved_voids(seed, n_tracers=150_000, n_voids=12):
    """Uniform box with n_voids empty spheres of radius in [10, 20)."""
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, _L, (n_tracers, 3))
    centers = rng.uniform(40, _L - 40, (n_voids, 3))
    carved_r = rng.uniform(10, 20, n_voids)
    keep = np.ones(n_tracers, bool)
    for c, r in zip(centers, carved_r):
        d = xyz - c
        d -= _L * np.round(d / _L)
        keep &= np.linalg.norm(d, axis=1) > r
    xyz = xyz[keep]
    box = Box(
        size=_L, x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2],
        vx=None, vy=None, vz=None, mass=None,
    )
    return VoidsSingle(method="carved", box=box, centers_=centers), carved_r


def periodic_dist(xyz, center):
    d = xyz - center
    d -= _L * np.round(d / _L)
    return np.linalg.norm(d, axis=1)


@attrs.define
class Source:
    voids: VoidsSingle

    def load(self):
        return self.voids


@attrs.define
class NothingFramework(FrameworksABC):
    """Computes nothing: every property keeps its default."""


@attrs.define
class ConstantFramework(FrameworksABC):
    """Constant radius, to check parameters."""

    scale: float = 2.0

    def radius(self, voids, batches=1):
        return Radius(radius=np.full(len(voids), self.scale))


# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture(scope="module")
def carved():
    return carved_voids(seed=0)


@pytest.fixture(scope="module")
def framework():
    return IntegratedDensityFramework(bins_scheeme=_BINS, delta=_DELTA)


@pytest.fixture(scope="module")
def processed(carved, framework):
    voids, _ = carved
    return framework(voids, batches=3)


# =============================================================================
# FrameworksABC
# =============================================================================


class TestFrameworksABC:

    def test_defaults_are_not_available_values(self, carved):
        voids, _ = carved
        out = NothingFramework()(voids)
        assert np.isnan(np.asarray(out.properties_.radius)).all()
        assert np.isnan(np.asarray(out.properties_.denv)).all()
        assert isinstance(out.properties_.radius, Radius)
        assert isinstance(out.properties_.denv, DeltaEnv)
        tracers = out.properties_.tracers
        assert isinstance(tracers, Tracers)
        assert len(tracers) == len(voids)
        assert all(t.size == 0 and t.dtype == np.int64 for t in tracers.tracers)

    def test_records_framework_and_keeps_input(self, carved):
        voids, _ = carved
        out = NothingFramework()(voids)
        assert out.framework == FrameworkInfo(name="NothingFramework")
        assert voids.framework.name == "DefaultFramework"  # input untouched
        assert out.properties_ is not voids.properties_
        assert out.box is voids.box

    def test_keeps_other_input_properties(self, carved):
        voids, _ = carved
        props = GlobalProperties()
        props.ellipticity = Radius(
            radius=np.ones(len(voids))
        )
        voids = attrs.evolve(voids, properties_=props, framework=None)
        out = NothingFramework()(voids)
        assert set(out.properties_.to_dict) == {
            "ellipticity", "radius", "denv", "tracers", "velocity",
            "geometry",
        }
        assert set(props.to_dict) == {"ellipticity"}  # caller's registry

    def test_parameters(self, carved):
        voids, _ = carved
        out = ConstantFramework(scale=3.0)(voids)
        assert out.framework.parameters == {"scale": 3.0}
        np.testing.assert_array_equal(
            np.asarray(out.properties_.radius), 3.0
        )

    def test_returns_same_kind_for_an_ensemble(self, carved):
        voids, _ = carved
        ensemble = VoidsEnsemble.from_sources([Source(voids)])
        out = NothingFramework()(ensemble)
        assert isinstance(out, VoidsEnsemble)
        assert out.framework.name == "NothingFramework"
        assert len(out.load_member(0).properties_.tracers) == len(voids)

    def test_rejects_non_voids(self):
        with pytest.raises(TypeError):
            NothingFramework()("voids")

    def test_to_json(self):
        assert _to_json(np.float64(1.5)) == 1.5
        assert _to_json(BinArray([0, 1])) == [0, 1]
        assert _to_json(_BINS)["mu_s_bins"] is None
        with pytest.raises(TypeError):
            _to_json(object())


# =============================================================================
# IntegratedDensityFramework
# =============================================================================


class TestIntegratedDensityFramework:

    def test_needs_radial_bins(self):
        with pytest.raises(ValueError):
            IntegratedDensityFramework(
                bins_scheeme=BinsScheeme(
                    mu_s_bins=(BinArray([-1, 0, 1]), BinArray([0, 1, 2]))
                )
            )
        with pytest.raises(TypeError):
            IntegratedDensityFramework(bins_scheeme="bins")

    def test_parameters_are_recorded(self, processed, framework):
        params = processed.framework.parameters
        assert processed.framework.name == "IntegratedDensityFramework"
        assert params["delta"] == _DELTA
        assert params["bins_scheeme"]["radial_bins"] == list(
            np.linspace(0, 60, 31)
        )
        assert framework.delta == _DELTA

    def test_radius_of_carved_voids(self, carved, processed):
        _, carved_r = carved
        radius = np.asarray(processed.properties_.radius)
        np.testing.assert_allclose(
            radius, carved_r * _EXPECTED_FACTOR, rtol=0.1
        )

    def test_radius_does_not_depend_on_batches(self, carved, framework):
        voids, _ = carved
        one = framework.radius(voids, batches=1)
        many = framework.radius(voids, batches=4)
        np.testing.assert_array_equal(np.asarray(one), np.asarray(many))

    def test_tracers_are_those_within_the_radius(self, carved, processed):
        voids, _ = carved
        radius = np.asarray(processed.properties_.radius)
        xyz = voids.box.xyz_
        for i, tracers in enumerate(processed.properties_.tracers.tracers):
            expected = np.flatnonzero(
                periodic_dist(xyz, voids.centers_[i]) <= radius[i]
            )
            np.testing.assert_array_equal(np.sort(tracers), expected)

    def test_voids_without_radius_have_no_tracers(self, framework):
        # A void centred on a dense clump never reaches delta = -0.8:
        # its radius is NaN and it gets no tracers.
        rng = np.random.default_rng(5)
        xyz = np.vstack([
            rng.uniform(0, _L, (100_000, 3)),
            150.0 + rng.normal(0, 2.0, (3_000, 3)),
        ])
        box = Box(
            size=_L, x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2],
            vx=None, vy=None, vz=None, mass=None,
        )
        voids = VoidsSingle(
            method="clump", box=box, centers_=np.array([[150.0] * 3]),
        )
        out = framework(voids)
        assert np.isnan(np.asarray(out.properties_.radius)[0])
        assert out.properties_.tracers.tracers[0].size == 0

    def test_denv_and_analysis(self, processed, framework):
        denv = np.asarray(processed.properties_.denv)
        assert denv.shape == (len(processed),)
        assert np.isfinite(denv).all()
        analysis = processed.properties_.denv.entropy_analysis
        assert isinstance(analysis, EntropyAnalysis)
        assert analysis.kmax in framework._k_bins
        assert len(analysis.entropy) == len(framework._k_bins)
        np.testing.assert_array_equal(
            analysis.threshold_radius, np.asarray(processed.properties_.radius)
        )
        # the individual (not interpolated) profiles and their binning
        n_bins = len(_BINS.radial_bins) - 1
        assert analysis.integrated_delta.shape == (len(processed), n_bins)
        np.testing.assert_allclose(analysis.dist, _BINS.radial_bins.mids)

    def test_norm_profiles_are_rebuilt(self, processed):
        analysis = processed.properties_.denv.entropy_analysis
        splines = analysis.norm_profiles
        assert len(splines) == len(processed)
        i = 2
        x = analysis.dist / analysis.threshold_radius[i]
        np.testing.assert_allclose(splines[i](x), analysis.integrated_delta[i])
        # denv is each normalised profile at kmax
        np.testing.assert_allclose(
            [s(analysis.kmax) for s in splines],
            np.asarray(processed.properties_.denv),
        )

    def test_filtering_keeps_the_sample_analysis(self, processed):
        analysis = processed.properties_.denv.entropy_analysis
        sub = processed.filter_by_index([0, 1])
        assert sub.properties_.denv.entropy_analysis is analysis

    def test_ensemble_of_one_equals_single(self, carved, framework, processed):
        voids, _ = carved
        ensemble = VoidsEnsemble.from_sources([Source(voids)])
        out = framework(ensemble, batches=2)
        for name in ("radius", "denv"):
            np.testing.assert_allclose(
                np.asarray(getattr(out.properties_, name)),
                np.asarray(getattr(processed.properties_, name)),
            )
        assert out.framework == processed.framework

    def test_ensemble_uses_the_whole_sample(self, framework):
        members = [carved_voids(seed=s, n_voids=6) for s in (1, 2)]
        ensemble = VoidsEnsemble.from_sources([Source(v) for v, _ in members])
        out = framework(ensemble)

        carved_r = np.concatenate([r for _, r in members])
        np.testing.assert_allclose(
            np.asarray(out.properties_.radius),
            carved_r * _EXPECTED_FACTOR, rtol=0.1,
        )
        analysis = out.properties_.denv.entropy_analysis
        assert len(analysis.threshold_radius) == 12  # one kmax for all voids
        member = out.load_member(1)
        np.testing.assert_array_equal(
            np.asarray(member.properties_.denv),
            np.asarray(out.properties_.denv)[6:],
        )
        assert member.properties_.denv.entropy_analysis is not None


# =============================================================================
# DefaultFramework
# =============================================================================


def _voids_with_extra(extra, n_voids=4, seed=0, **kwargs):
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, 100, (500, 3))
    box = Box(
        size=100.0, x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2],
        vx=None, vy=None, vz=None, mass=None,
    )
    return VoidsSingle(
        method="finder", box=box,
        centers_=rng.uniform(0, 100, (n_voids, 3)), extra_=extra, **kwargs,
    )


class TestTracersStrategies:

    def test_shared_and_own_search_agree(self, processed):
        """Filtering the shared counts gives the same tracers as an own
        search with the framework radius."""
        own = find_tracers(processed, batches=3)
        shared = processed.properties_.tracers
        assert len(own) == len(shared)
        for a, b in zip(own, shared):
            np.testing.assert_array_equal(np.sort(a), np.sort(b))


def moving_carved_voids(seed, n_tracers=100_000, n_voids=10):
    """carved_voids with random tracer velocities."""
    voids, _ = carved_voids(seed, n_tracers=n_tracers, n_voids=n_voids)
    xyz = voids.box.xyz_
    v = np.random.default_rng(seed + 1).normal(0, 300, xyz.shape)
    box = Box(
        size=_L, x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2],
        vx=v[:, 0], vy=v[:, 1], vz=v[:, 2], mass=None,
    )
    return VoidsSingle(method="moving", box=box, centers_=voids.centers_)


def brute_force_velocity(voids, radius, radius_range):
    xyz, v = voids.box.xyz_, voids.box.v_xyz_
    out = np.full((len(voids), 3), np.nan)
    for i, (c, r) in enumerate(zip(voids.centers_, radius)):
        d = periodic_dist(xyz, c)
        sel = (d > radius_range[0] * r) & (d <= radius_range[1] * r)
        if sel.any():
            out[i] = v[sel].mean(axis=0)
    return out


class TestVelocityStrategy:

    def test_shell_limits(self):
        v_xyz = np.arange(15, dtype=float).reshape(5, 3)
        index = [np.arange(5)]
        dist = [np.array([0.5, 0.8, 1.0, 1.2, 1.3])]
        # shell (0.8, 1.2] of R = 1: tracers at 1.0 and 1.2
        got = mean_velocity_within_radius_range(
            v_xyz, index, dist, [1.0], (0.8, 1.2)
        )
        np.testing.assert_array_equal(got, [v_xyz[[2, 3]].mean(axis=0)])

    def test_nan_radius_and_empty_shell(self):
        v_xyz = np.ones((3, 3))
        index = [np.arange(3), np.arange(3)]
        dist = [np.array([1.0, 2.0, 3.0])] * 2
        got = mean_velocity_within_radius_range(
            v_xyz, index, dist, [np.nan, 10.0], (0.8, 1.2)
        )
        assert np.isnan(got).all() and got.shape == (2, 3)

    @pytest.mark.parametrize("value", [(1.2, 0.8), (-0.1, 1.0), (1.0, 1.0)])
    def test_check_radius_range(self, value):
        with pytest.raises(ValueError):
            check_radius_range(value)


@pytest.fixture(scope="module")
def moving():
    return moving_carved_voids(seed=7)


class TestIntegratedDensityVelocity:

    def _framework(self, r_max, radius_range=(0.8, 1.6)):
        return IntegratedDensityFramework(
            bins_scheeme=BinsScheeme(
                radial_bins=BinArray(np.linspace(0, r_max, 21))
            ),
            velocity_range=radius_range,
        )

    @pytest.mark.parametrize("r_max", [24.0, 60.0])
    def test_matches_brute_force(self, moving, r_max):
        """With r_max = 24 most shells go beyond the first search and are
        completed with the shell search; with 60 none does."""
        out = self._framework(r_max)(moving, batches=3)
        radius = np.asarray(out.properties_.radius)
        if r_max == 24.0:
            assert np.sum(1.6 * radius > r_max) > 0
        expected = brute_force_velocity(moving, radius, (0.8, 1.6))
        np.testing.assert_allclose(
            np.asarray(out.properties_.velocity), expected,
            rtol=1e-10, atol=1e-8, equal_nan=True,
        )

    def test_radius_does_not_depend_on_velocity(self, moving):
        with_v = self._framework(24.0)(moving)
        without = IntegratedDensityFramework(
            bins_scheeme=BinsScheeme(
                radial_bins=BinArray(np.linspace(0, 24.0, 21))
            )
        )(moving)
        np.testing.assert_array_equal(
            np.asarray(with_v.properties_.radius),
            np.asarray(without.properties_.radius),
        )

    def test_without_velocity_range_is_nan(self, carved):
        voids, _ = carved
        out = IntegratedDensityFramework(
            bins_scheeme=BinsScheeme(
                radial_bins=BinArray(np.linspace(0, 40, 21))
            )
        )(voids)
        velocity = np.asarray(out.properties_.velocity)
        assert velocity.shape == (len(voids), 3)
        assert np.isnan(velocity).all()
        assert out.framework.parameters["velocity_range"] is None

    def test_needs_tracer_velocities(self, carved):
        voids, _ = carved
        with pytest.raises(ValueError, match="tracer velocities"):
            self._framework(40.0)(voids)

    def test_parameter_is_recorded(self, moving):
        out = self._framework(60.0)(moving)
        assert out.framework.parameters["velocity_range"] == [0.8, 1.6]
        assert isinstance(out.properties_.velocity, Velocity)

    def test_invalid_range(self):
        with pytest.raises(ValueError):
            self._framework(40.0, radius_range=(1.2, 0.8))


class TestIntegratedDensityGeometry:

    def test_sphere_of_the_radius(self, processed):
        radius = np.asarray(processed.properties_.radius)
        geometry = processed.properties_.geometry
        assert isinstance(geometry, Geometry)
        # 200 points inscribed in the sphere: 97 % of its volume
        np.testing.assert_allclose(
            geometry.volume(), 4 / 3 * np.pi * radius ** 3 * 0.9704,
            rtol=1e-3,
        )
        assert all(len(v) == 200 for v in geometry.vertices)

    def test_default_geometry_is_not_available(self, carved):
        voids, _ = carved
        geometry = voids.properties_.geometry
        assert np.isnan(geometry.volume()).all()
        assert all(v.shape == (0, 3) for v in geometry.vertices)


class TestDefaultFramework:

    def test_applied_on_construction(self):
        voids = _voids_with_extra({
            "radius": [1.0, 2.0, 3.0, 4.0],
            "tracers": [[1, 2], [], [3], [4, 5, 6]],
            "other": "kept in extra_ only",
        })
        assert voids.framework == FrameworkInfo(name="DefaultFramework")
        np.testing.assert_array_equal(
            np.asarray(voids.properties_.radius), [1, 2, 3, 4]
        )
        assert np.isnan(np.asarray(voids.properties_.denv)).all()
        tracers = voids.properties_.tracers.tracers
        assert [t.tolist() for t in tracers] == [[1, 2], [], [3], [4, 5, 6]]
        assert all(t.dtype == np.int64 for t in tracers)
        assert set(voids.properties_.to_dict) == {
            "radius", "denv", "tracers", "velocity", "geometry"
        }
        assert np.isnan(np.asarray(voids.properties_.velocity)).all()
        assert np.asarray(voids.properties_.velocity).shape == (4, 3)

    def test_missing_properties_are_not_available(self):
        voids = _voids_with_extra({})
        assert np.isnan(np.asarray(voids.properties_.radius)).all()
        assert all(t.size == 0 for t in voids.properties_.tracers.tracers)

    def test_given_properties_are_kept(self):
        props = GlobalProperties()
        props.radius = Radius(radius=np.full(4, 9.0))
        voids = _voids_with_extra({"radius": [1.0] * 4}, properties_=props)
        np.testing.assert_array_equal(np.asarray(voids.properties_.radius), 9)
        assert set(props.to_dict) == {"radius"}  # caller's registry intact

    def test_not_applied_with_an_explicit_framework(self):
        voids = _voids_with_extra({"radius": [1.0] * 4}, framework="Other")
        assert voids.framework.name == "Other"
        assert len(voids.properties_.to_dict) == 0

    @pytest.mark.parametrize(
        "extra",
        [{"radius": [1.0, 2.0]}, {"denv": np.ones((4, 2))},
         {"tracers": [[1]] * 3}],
    )
    def test_invalid_extra(self, extra):
        with pytest.raises(ValueError):
            _voids_with_extra(extra)

    def test_explicit_call_on_an_ensemble(self):
        members = [
            _voids_with_extra({"radius": [float(s)] * 4}, seed=s)
            for s in (1, 2)
        ]
        ensemble = VoidsEnsemble.from_sources([Source(m) for m in members])
        np.testing.assert_array_equal(
            np.asarray(ensemble.properties_.radius), [1] * 4 + [2] * 4
        )
        out = DefaultFramework()(ensemble.filter_by_index([0, 5]), batches=2)
        np.testing.assert_array_equal(
            np.asarray(out.properties_.radius), [1.0, 2.0]
        )
        assert out.framework == FrameworkInfo(name="DefaultFramework")

    def test_reapplies_after_another_framework(self, carved, processed):
        voids, _ = carved
        back = DefaultFramework()(processed)
        assert back.framework.name == "DefaultFramework"
        assert np.isnan(np.asarray(back.properties_.radius)).all()


# =============================================================================
# Shared counts
# =============================================================================


def _count_searches(monkeypatch, voids):
    calls = []
    original = type(voids).search_batches

    def counting(self, *args, **kwargs):
        calls.append(kwargs)
        return original(self, *args, **kwargs)

    monkeypatch.setattr(type(voids), "search_batches", counting)
    return calls


class TestSharedCounts:

    def test_one_search_per_application(self, carved, monkeypatch):
        voids, _ = carved
        calls = _count_searches(monkeypatch, voids)
        IntegratedDensityFramework(bins_scheeme=_BINS)(voids, batches=2)
        assert len(calls) == 1

    def test_property_alone_runs_its_own_search(self, carved, monkeypatch):
        voids, _ = carved
        fw = IntegratedDensityFramework(bins_scheeme=_BINS)
        calls = _count_searches(monkeypatch, voids)
        fw.radius(voids)
        fw.tracers(voids)
        assert len(calls) == 2

    def test_properties_alone_can_share(self, carved, processed, monkeypatch):
        voids, _ = carved
        fw = IntegratedDensityFramework(bins_scheeme=_BINS)
        calls = _count_searches(monkeypatch, voids)
        shared = fw.shared_counts(voids, batches=2)
        assert not shared.done  # lazy: nothing searched yet
        radius = fw.radius(voids, shared=shared)
        tracers = fw.tracers(voids, shared=shared)
        assert len(calls) == 1 and shared.done
        np.testing.assert_array_equal(
            np.asarray(radius), np.asarray(processed.properties_.radius)
        )
        for got, expected in zip(
            tracers.tracers, processed.properties_.tracers.tracers
        ):
            np.testing.assert_array_equal(got, expected)

    def test_rejects_counts_of_another_sample(self, carved):
        voids, _ = carved
        other, _ = carved_voids(seed=3, n_voids=4)
        fw = IntegratedDensityFramework(bins_scheeme=_BINS)
        shared = fw.shared_counts(other, batches=1)
        with pytest.raises(ValueError, match="another sample"):
            fw.radius(voids, shared=shared)

    def test_framework_keeps_no_state(self, framework):
        first, _ = carved_voids(seed=1, n_voids=6)
        second, _ = carved_voids(seed=2, n_voids=6)
        framework(first)
        reused = framework(second)
        fresh = IntegratedDensityFramework(bins_scheeme=_BINS)(second)
        for name in ("radius", "denv"):
            np.testing.assert_array_equal(
                np.asarray(getattr(reused.properties_, name)),
                np.asarray(getattr(fresh.properties_, name)),
            )
        sub = framework(first.filter_by_index([0, 1, 2]))
        assert len(sub.properties_.radius) == 3

    def test_frameworks_without_shared_counts_are_not_given_one(self, carved):
        voids, _ = carved

        @attrs.define
        class NoSharedArgument(FrameworksABC):
            def radius(self, voids, batches=1):  # no 'shared' parameter
                return Radius(radius=np.ones(len(voids)))

        out = NoSharedArgument()(voids)
        np.testing.assert_array_equal(np.asarray(out.properties_.radius), 1)

    def test_shared_counts_runs_once(self):
        voids, _ = carved_voids(seed=4, n_voids=2)
        with pytest.raises(NotImplementedError):
            SharedCounts(voids).results()
        counts = IntegratedDensityCounts(
            voids, radial_bins=_BINS.radial_bins, delta=-0.8
        )
        assert counts.results() is counts.results()  # computed once

    def test_progress_bar(self, framework, capsys):
        members = [carved_voids(seed=s, n_voids=6)[0] for s in (1, 2)]
        ensemble = VoidsEnsemble.from_sources([Source(m) for m in members])
        with_bar = framework(ensemble, batches=2, progress=True)
        err = capsys.readouterr().err
        assert "IntegratedDensityFramework" in err and "4/4" in err

        without = framework(ensemble, batches=2)
        assert capsys.readouterr().err == ""
        np.testing.assert_array_equal(
            np.asarray(with_bar.properties_.radius),
            np.asarray(without.properties_.radius),
        )

    def test_progress_with_counts_built_by_hand(self, carved, capsys):
        voids, _ = carved
        fw = IntegratedDensityFramework(bins_scheeme=_BINS)
        shared = IntegratedDensityCounts(
            voids, 3, radial_bins=_BINS.radial_bins, delta=-0.8, progress=True,
        )
        fw.radius(voids, shared=shared)
        assert "3/3" in capsys.readouterr().err

    def test_progress_ignored_without_shared_counts(self, carved, capsys):
        voids, _ = carved
        out = NothingFramework()(voids, progress=True)
        assert out.framework.name == "NothingFramework"
        assert capsys.readouterr().err == ""
