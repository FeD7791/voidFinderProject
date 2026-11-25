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

"""Tests for the strategies and the Framework made of them."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.core.frameworks.framework import Framework
from voidfindertk.core.frameworks.strategies.denv import EntropyDenv
from voidfindertk.core.frameworks.strategies.from_extra import FromExtra
from voidfindertk.core.frameworks.strategies.geometry import (
    SphereGeometry,
    VoronoiHullGeometry,
    voronoi_hull_geometry,
)
from voidfindertk.core.frameworks.strategies.not_available import (
    NotAvailable,
)
from voidfindertk.core.frameworks.strategies.radius import (
    IntegratedDeltaRadius,
)
from voidfindertk.core.frameworks.strategies.tracers import (
    TracersWithinRadius,
)
from voidfindertk.core.frameworks.strategies.velocity import (
    MeanVelocityInShell,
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


# =============================================================================
# HELPERS
# =============================================================================

_L = 200.0


def carved_voids(seed=3, n_tracers=150_000, n_voids=10, velocities=True):
    """Uniform box with empty spheres of radius in [10, 16) and random
    tracer velocities; the finder radius goes to ``extra_``."""
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, _L, (n_tracers, 3))
    centers = rng.uniform(0, _L, (n_voids, 3))
    carved = rng.uniform(10, 16, n_voids)
    keep = np.ones(len(xyz), bool)
    for c, r in zip(centers, carved):
        keep &= periodic_dist(xyz, c) > r
    xyz = xyz[keep]
    v = rng.normal(0, 300, xyz.shape) if velocities else None
    box = Box(
        size=_L, x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2],
        vx=None if v is None else v[:, 0],
        vy=None if v is None else v[:, 1],
        vz=None if v is None else v[:, 2],
        mass=None,
    )
    return VoidsSingle(
        method="carved", box=box, centers_=centers,
        extra_={"radius": carved},
    )


def periodic_dist(xyz, center):
    d = xyz - center
    d -= _L * np.round(d / _L)
    return np.linalg.norm(d, axis=1)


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
def voids():
    return carved_voids()


@pytest.fixture(scope="module")
def radius(voids):
    return np.asarray(IntegratedDeltaRadius(r_max=40)(voids, batches=3))


# =============================================================================
# STRATEGIES
# =============================================================================


@pytest.mark.parametrize(
    "name, kind, shape",
    [
        ("radius", Radius, (4,)),
        ("denv", DeltaEnv, (4,)),
        ("velocity", Velocity, (4, 3)),
    ],
)
def test_not_available_numeric(voids, name, kind, shape):
    prop = NotAvailable(name)(voids.filter_by_index(np.arange(4)))
    assert isinstance(prop, kind)
    assert np.asarray(prop).shape == shape
    assert np.isnan(np.asarray(prop)).all()


def test_not_available_tracers_and_geometry(voids):
    tracers = NotAvailable("tracers")(voids)
    assert isinstance(tracers, Tracers)
    assert all(len(t) == 0 for t in tracers.tracers)
    geometry = NotAvailable("geometry")(voids)
    assert isinstance(geometry, Geometry)
    assert np.isnan(geometry.volume()).all()


def test_from_extra(voids):
    radius = FromExtra("radius")(voids, batches=3)
    np.testing.assert_array_equal(np.asarray(radius), voids.extra_.radius)
    assert np.isnan(np.asarray(FromExtra("denv")(voids))).all()


def test_from_extra_on_an_ensemble():
    members = [carved_voids(seed=s, n_tracers=20_000, n_voids=3)
               for s in (1, 2)]
    ensemble = VoidsEnsemble.from_sources([Source(m) for m in members])
    radius = FromExtra("radius")(ensemble, batches=2)
    np.testing.assert_array_equal(
        np.asarray(radius),
        np.concatenate([m.extra_.radius for m in members]),
    )


def test_integrated_delta_radius(voids, radius):
    # Empty spheres in a uniform box: Delta(<r) = (r^3 - R^3)/r^3 - 1 reaches
    # -0.8 at r = R / 0.8^(1/3) (within the tracer noise).
    np.testing.assert_allclose(
        radius, voids.extra_.radius / 0.8 ** (1 / 3), rtol=0.1
    )
    one_batch = IntegratedDeltaRadius(r_max=40)(voids, batches=1)
    np.testing.assert_array_equal(np.asarray(one_batch), radius)


def test_tracers_within_radius_match_brute_force(voids, radius):
    tracers = TracersWithinRadius()(with_radius(voids, radius), batches=3)
    xyz = voids.box.xyz_
    for i, (c, r) in enumerate(zip(voids.centers_, radius)):
        expected = np.flatnonzero(periodic_dist(xyz, c) <= r)
        np.testing.assert_array_equal(np.sort(tracers.tracers[i]), expected)


def test_tracers_of_voids_without_radius_are_empty(voids, radius):
    radius = radius.copy()
    radius[[0, 2]] = [np.nan, 0.0]
    tracers = TracersWithinRadius()(with_radius(voids, radius)).tracers
    assert len(tracers[0]) == 0 and len(tracers[2]) == 0
    assert tracers[0].dtype == np.int64
    xyz = voids.box.xyz_
    distance = periodic_dist(xyz, voids.centers_[1])
    expected = np.flatnonzero(distance <= radius[1])
    np.testing.assert_array_equal(np.sort(tracers[1]), expected)


def test_mean_velocity_in_shell_matches_brute_force(voids, radius):
    radius = radius.copy()
    radius[0] = np.nan
    velocity = MeanVelocityInShell(radius_range=(0.8, 1.6))(
        with_radius(voids, radius), batches=3
    )
    xyz, v = voids.box.xyz_, voids.box.v_xyz_
    expected = np.full((len(voids), 3), np.nan)
    for i, (c, r) in enumerate(zip(voids.centers_, radius)):
        d = periodic_dist(xyz, c)
        shell = (d > 0.8 * r) & (d <= 1.6 * r)
        if shell.any():
            expected[i] = v[shell].mean(axis=0)
    np.testing.assert_allclose(
        np.asarray(velocity), expected, rtol=1e-10, atol=1e-8,
        equal_nan=True,
    )
    assert np.isnan(np.asarray(velocity)[0]).all()


def test_mean_velocity_invalid_range(voids, radius):
    with pytest.raises(ValueError, match="r_min"):
        MeanVelocityInShell(radius_range=(1.2, 0.8))(
            with_radius(voids, radius)
        )


def test_sphere_geometry(voids, radius):
    geometry = SphereGeometry()(with_radius(voids, radius))
    np.testing.assert_allclose(
        geometry.volume(), 0.9704 * 4 / 3 * np.pi * radius ** 3, rtol=1e-3
    )


def test_voronoi_hull_geometry(voids, radius):
    sample = attrs.evolve(with_radius(voids, radius))
    sample.properties_.tracers = TracersWithinRadius()(sample)
    geometry = VoronoiHullGeometry()(sample, batches=2)
    vertices, faces = voronoi_hull_geometry(sample, batches=1)
    for got, expected in zip(geometry.vertices, vertices):
        np.testing.assert_array_equal(got, expected)


def test_parameters():
    assert IntegratedDeltaRadius(r_max=40, delta=-0.7).parameters() == {
        "r_max": 40.0, "delta": -0.7,
    }
    assert MeanVelocityInShell(radius_range=(0.8, 1.2)).parameters() == {
        "radius_range": [0.8, 1.2],
    }


def test_strategies_validate_their_input(voids):
    with pytest.raises(TypeError):
        SphereGeometry()("not voids")
    with pytest.raises(TypeError):
        SphereGeometry()(voids, batches=2.0)


# =============================================================================
# FRAMEWORK
# =============================================================================


def _framework():
    return Framework(
        radius=IntegratedDeltaRadius(r_max=40),
        denv=EntropyDenv(),
        tracers=TracersWithinRadius(),
        velocity=MeanVelocityInShell(radius_range=(0.8, 1.2)),
        geometry=SphereGeometry(),
    )


def test_framework_applies_its_strategies_in_order(voids, radius):
    out = _framework()(voids, batches=3)
    props = out.properties_
    np.testing.assert_array_equal(np.asarray(props.radius), radius)
    # later strategies use the new radius, not the finder one in extra_
    expected = TracersWithinRadius()(with_radius(voids, radius))
    for got, exp in zip(props.tracers.tracers, expected.tracers):
        np.testing.assert_array_equal(np.sort(got), np.sort(exp))
    np.testing.assert_allclose(
        props.geometry.effective_radius(), radius * 0.9704 ** (1 / 3),
        rtol=1e-3,
    )
    assert set(props.to_dict) == {
        "radius", "denv", "tracers", "velocity", "geometry",
    }
    assert out.box is voids.box


def test_framework_does_not_modify_the_input(voids):
    before = np.asarray(voids.properties_.radius).copy()
    _framework()(voids)
    np.testing.assert_array_equal(np.asarray(voids.properties_.radius), before)
    assert voids.framework.name == "DefaultFramework"


def test_framework_name_and_info(voids):
    framework = _framework()
    assert framework.name == (
        "IntegratedDeltaRadius+EntropyDenv+TracersWithinRadius"
        "+MeanVelocityInShell+SphereGeometry"
    )
    info = framework(voids).framework
    assert info.name == framework.name
    assert info.parameters["radius"] == {
        "strategy": "IntegratedDeltaRadius",
        "parameters": {"r_max": 40.0, "delta": -0.8},
    }


def test_framework_defaults_are_not_available(voids):
    out = Framework(radius=IntegratedDeltaRadius(r_max=40))(voids)
    assert np.isnan(np.asarray(out.properties_.denv)).all()
    assert np.isnan(out.properties_.geometry.volume()).all()
    assert Framework().name == "+".join(["NotAvailable"] * 5)


def test_framework_on_an_ensemble():
    members = [carved_voids(seed=s, n_tracers=40_000, n_voids=4)
               for s in (1, 2)]
    ensemble = VoidsEnsemble.from_sources([Source(m) for m in members])
    framework = Framework(
        radius=IntegratedDeltaRadius(r_max=40),
        tracers=TracersWithinRadius(),
        geometry=SphereGeometry(),
    )
    out = framework(ensemble, batches=2)
    assert isinstance(out, VoidsEnsemble)
    expected = np.concatenate([
        np.asarray(IntegratedDeltaRadius(r_max=40)(m)) for m in members
    ])
    np.testing.assert_array_equal(np.asarray(out.properties_.radius), expected)
    member = out.load_member(1)
    assert len(member.properties_.geometry) == 4
