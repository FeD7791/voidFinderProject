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

"""Tests for voidfindertk.core.frameworks._framework."""

# =============================================================================
# IMPORTS
# =============================================================================

import inspect

import attrs

import numpy as np

import pytest

from voidfindertk.core import frameworks
from voidfindertk.core.binning import BinArray, BinsScheeme
from voidfindertk.core.catalogue import Box
from voidfindertk.core.frameworks import _framework
from voidfindertk.core.frameworks._framework import PRESETS, STRATEGIES
from voidfindertk.core.frameworks.strategies import (
    from_extra,
    integrated_delta,
    not_available,
    radius_tracers,
    shell_velocity,
    sphere,
    voronoi_hull,
)
from voidfindertk.core.voids.framework_info import FrameworkInfo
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
        size=_L,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None if v is None else v[:, 0],
        vy=None if v is None else v[:, 1],
        vz=None if v is None else v[:, 2],
        mass=None,
    )
    return VoidsSingle(
        method="carved",
        box=box,
        centers_=centers,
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
    return np.asarray(integrated_delta(voids, batches=3, r_max=40))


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
    sample = voids.filter_by_index(np.arange(4))
    prop = not_available(sample, property_name=name)
    assert isinstance(prop, kind)
    assert np.asarray(prop).shape == shape
    assert np.isnan(np.asarray(prop)).all()


def test_not_available_tracers_and_geometry(voids):
    tracers = not_available(voids, property_name="tracers")
    assert isinstance(tracers, Tracers)
    assert all(len(t) == 0 for t in tracers.tracers)
    geometry = not_available(voids, property_name="geometry")
    assert isinstance(geometry, Geometry)
    assert np.isnan(geometry.volume()).all()


def test_from_extra(voids):
    radius = from_extra(voids, batches=3, property_name="radius")
    np.testing.assert_array_equal(np.asarray(radius), voids.extra_.radius)
    denv = from_extra(voids, property_name="denv")
    assert np.isnan(np.asarray(denv)).all()


def test_from_extra_on_an_ensemble():
    members = [
        carved_voids(seed=s, n_tracers=20_000, n_voids=3) for s in (1, 2)
    ]
    ensemble = VoidsEnsemble.from_sources([Source(m) for m in members])
    radius = from_extra(ensemble, batches=2, property_name="radius")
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
    one_batch = integrated_delta(voids, batches=1, r_max=40)
    np.testing.assert_array_equal(np.asarray(one_batch), radius)


def test_radius_tracers_match_brute_force(voids, radius):
    tracers = radius_tracers(with_radius(voids, radius), batches=3)
    xyz = voids.box.xyz_
    for i, (c, r) in enumerate(zip(voids.centers_, radius)):
        expected = np.flatnonzero(periodic_dist(xyz, c) <= r)
        np.testing.assert_array_equal(np.sort(tracers.tracers[i]), expected)


def test_tracers_of_voids_without_radius_are_empty(voids, radius):
    radius = radius.copy()
    radius[[0, 2]] = [np.nan, 0.0]
    tracers = radius_tracers(with_radius(voids, radius)).tracers
    assert len(tracers[0]) == 0 and len(tracers[2]) == 0
    assert tracers[0].dtype == np.int64
    xyz = voids.box.xyz_
    distance = periodic_dist(xyz, voids.centers_[1])
    expected = np.flatnonzero(distance <= radius[1])
    np.testing.assert_array_equal(np.sort(tracers[1]), expected)


def test_shell_velocity_matches_brute_force(voids, radius):
    radius = radius.copy()
    radius[0] = np.nan
    velocity = shell_velocity(
        with_radius(voids, radius), batches=3, radius_range=(0.8, 1.6)
    )
    xyz, v = voids.box.xyz_, voids.box.v_xyz_
    expected = np.full((len(voids), 3), np.nan)
    for i, (c, r) in enumerate(zip(voids.centers_, radius)):
        d = periodic_dist(xyz, c)
        shell = (d > 0.8 * r) & (d <= 1.6 * r)
        if shell.any():
            expected[i] = v[shell].mean(axis=0)
    np.testing.assert_allclose(
        np.asarray(velocity),
        expected,
        rtol=1e-10,
        atol=1e-8,
        equal_nan=True,
    )
    assert np.isnan(np.asarray(velocity)[0]).all()


def test_shell_velocity_invalid_range(voids, radius):
    with pytest.raises(ValueError, match="r_min"):
        shell_velocity(with_radius(voids, radius), radius_range=(1.2, 0.8))


def test_sphere_geometry(voids, radius):
    geometry = sphere(with_radius(voids, radius))
    np.testing.assert_allclose(
        geometry.volume(), 0.9704 * 4 / 3 * np.pi * radius**3, rtol=1e-3
    )


def test_voronoi_hull_geometry(voids, radius):
    sample = attrs.evolve(with_radius(voids, radius))
    sample.properties_.tracers = radius_tracers(sample)
    geometry = voronoi_hull(sample, batches=2)
    one_batch = voronoi_hull(sample, batches=1)
    for got, expected in zip(geometry.vertices, one_batch.vertices):
        np.testing.assert_array_equal(got, expected)


def test_strategies_ignore_unknown_settings(voids, radius):
    sample = with_radius(voids, radius)
    got = sphere(sample, n_points=100, r_max=40, unknown=1)
    expected = sphere(sample, n_points=100)
    for a, b in zip(got.vertices, expected.vertices):
        np.testing.assert_array_equal(a, b)


def test_every_registered_strategy_shares_the_signature():
    for prop, available in STRATEGIES.items():
        for name, strategy in available.items():
            assert strategy.__name__ == name
            params = list(inspect.signature(strategy).parameters.values())
            assert [p.name for p in params[:2]] == ["voids", "batches"]
            assert params[-1].kind is inspect.Parameter.VAR_KEYWORD


# =============================================================================
# FRAMEWORK
# =============================================================================


_STRATEGIES = {
    "radius": "integrated_delta",
    "denv": "entropy",
    "tracers": "radius_tracers",
    "velocity": "shell_velocity",
    "geometry": "sphere",
}


def apply(voids, batches=1):
    return voids.to_framework(
        batches, **_STRATEGIES, r_max=40, radius_range=(0.8, 1.2)
    )


def test_framework_applies_its_strategies_in_order(voids, radius):
    out = apply(voids, batches=3)
    props = out.properties_
    np.testing.assert_array_equal(np.asarray(props.radius), radius)
    # later strategies use the new radius, not the finder one in extra_
    expected = radius_tracers(with_radius(voids, radius))
    for got, exp in zip(props.tracers.tracers, expected.tracers):
        np.testing.assert_array_equal(np.sort(got), np.sort(exp))
    np.testing.assert_allclose(
        props.geometry.effective_radius(),
        radius * 0.9704 ** (1 / 3),
        rtol=1e-3,
    )
    assert set(props.to_dict) == {
        "radius",
        "denv",
        "tracers",
        "velocity",
        "geometry",
    }
    assert out.box is voids.box


def test_framework_does_not_modify_the_input(voids):
    before = np.asarray(voids.properties_.radius).copy()
    apply(voids)
    np.testing.assert_array_equal(np.asarray(voids.properties_.radius), before)
    assert voids.framework.name == "DefaultFramework"


def test_framework_name_and_info(voids):
    info = apply(voids).framework
    assert info.name == (
        "integrated_delta+entropy+radius_tracers+shell_velocity+sphere"
    )
    assert info.parameters["radius"] == {
        "strategy": "integrated_delta",
        "parameters": {"r_max": 40, "delta": -0.8},
    }
    assert info.parameters["velocity"] == {
        "strategy": "shell_velocity",
        "parameters": {"radius_range": [0.8, 1.2]},
    }
    assert info.parameters["geometry"]["parameters"] == {"n_points": 200}


def test_framework_unknown_strategy(voids):
    with pytest.raises(ValueError, match="Unknown denv strategy 'entropia'"):
        voids.to_framework(denv="entropia")


def test_framework_validates_batches(voids):
    with pytest.raises(TypeError):
        voids.to_framework(batches=2.0)


def test_framework_defaults_are_not_available(voids):
    out = voids.to_framework(radius="integrated_delta", r_max=40)
    assert np.isnan(np.asarray(out.properties_.denv)).all()
    assert np.isnan(out.properties_.geometry.volume()).all()
    name = voids.to_framework().framework.name
    assert name == "+".join(["not_available"] * 5)


def test_framework_from_extra(voids):
    out = voids.to_framework(radius="from_extra")
    np.testing.assert_array_equal(
        np.asarray(out.properties_.radius), voids.extra_.radius
    )


def test_framework_on_an_ensemble():
    members = [
        carved_voids(seed=s, n_tracers=40_000, n_voids=4) for s in (1, 2)
    ]
    ensemble = VoidsEnsemble.from_sources([Source(m) for m in members])
    out = ensemble.to_framework(
        2,
        radius="integrated_delta",
        tracers="radius_tracers",
        geometry="sphere",
        r_max=40,
    )
    assert isinstance(out, VoidsEnsemble)
    expected = np.concatenate(
        [np.asarray(integrated_delta(m, r_max=40)) for m in members]
    )
    np.testing.assert_array_equal(np.asarray(out.properties_.radius), expected)
    member = out.load_member(1)
    assert len(member.properties_.geometry) == 4


# =============================================================================
# PRESETS
# =============================================================================


def same_properties(a, b):
    for prop in ("radius", "denv", "velocity"):
        np.testing.assert_array_equal(
            np.asarray(getattr(a, prop)), np.asarray(getattr(b, prop))
        )
    for x, y in zip(a.tracers.tracers, b.tracers.tracers):
        np.testing.assert_array_equal(x, y)


def test_presets_name_registered_strategies():
    for preset in PRESETS.values():
        for prop, name in preset["strategies"].items():
            assert name in STRATEGIES[prop]


def test_preset_is_its_strategies_and_settings(voids):
    out = voids.to_framework(preset="spherical_integrated_density")
    explicit = voids.to_framework(
        radius="integrated_delta",
        denv="entropy",
        tracers="radius_tracers",
        velocity="shell_velocity",
        geometry="sphere",
        r_max=100,
    )
    same_properties(out.properties_, explicit.properties_)
    assert out.framework == explicit.framework


def test_preset_strategies_and_settings_can_be_replaced(voids):
    out = voids.to_framework(
        preset="spherical_integrated_density",
        velocity="not_available",
        r_max=40,
    )
    info = out.framework
    assert info.parameters["velocity"]["strategy"] == "not_available"
    assert info.parameters["radius"]["parameters"]["r_max"] == 40
    assert info.parameters["denv"]["strategy"] == "entropy"  # from preset
    assert np.isnan(np.asarray(out.properties_.velocity)).all()


def test_unknown_preset(voids):
    with pytest.raises(ValueError, match="Unknown framework preset 'nope'"):
        voids.to_framework(preset="nope")


# =============================================================================
# SELECTION
# =============================================================================


def test_public_api():
    assert frameworks.framework is _framework.framework
    assert frameworks.STRATEGIES is STRATEGIES
    assert list(STRATEGIES) == [
        "radius",
        "denv",
        "tracers",
        "velocity",
        "geometry",
    ]


def test_select_preset():
    assert _framework.select_preset(None) == {
        "strategies": {},
        "settings": {},
    }
    preset = _framework.select_preset("spherical_integrated_density")
    assert preset is PRESETS["spherical_integrated_density"]
    with pytest.raises(ValueError, match="available: spherical_integrated"):
        _framework.select_preset("missing")


@pytest.mark.parametrize("prop", list(STRATEGIES))
def test_select_strategy(prop):
    for name, strategy in STRATEGIES[prop].items():
        assert _framework.select_strategy(prop, name) is strategy
    with pytest.raises(ValueError, match=f"Unknown {prop} strategy 'x'"):
        _framework.select_strategy(prop, "x")


def test_framework_passes_names_and_settings(monkeypatch):
    calls = {}

    def fake(voids, batches, **kwargs):
        calls.update(voids=voids, batches=batches, **kwargs)
        return "done"

    monkeypatch.setattr(_framework, "_framework", fake)
    out = _framework.framework(
        "sample",
        3,
        preset="spherical_integrated_density",
        geometry="voronoi_hull",
        r_max=7,
        extra=1,
    )
    assert out == "done"
    assert calls["voids"] == "sample" and calls["batches"] == 3
    assert calls["radius"] is STRATEGIES["radius"]["integrated_delta"]
    assert calls["geometry"] is STRATEGIES["geometry"]["voronoi_hull"]
    assert calls["r_max"] == 7 and calls["extra"] == 1


def test_framework_without_preset_is_not_available(monkeypatch):
    calls = {}
    monkeypatch.setattr(
        _framework, "_framework", lambda v, b, **kw: calls.update(kw)
    )
    _framework.framework("sample", velocity="from_extra")
    not_avail = STRATEGIES["radius"]["not_available"]
    for prop in ("radius", "denv", "tracers", "geometry"):
        assert calls[prop] is not_avail
    assert calls["velocity"] is STRATEGIES["velocity"]["from_extra"]


def test_private_framework_calls_strategies_in_order(voids):
    sample = voids.filter_by_index(np.arange(3))
    order = []

    def recorder(value, kind):
        def strategy(current, batches=1, *, property_name, k=0, **kwargs):
            order.append((property_name, batches, k))
            # earlier properties are visible to later strategies
            if property_name == "denv":
                np.testing.assert_array_equal(
                    np.asarray(current.properties_.radius), 1.0
                )
            return kind(np.full(len(current), value))

        strategy.__name__ = f"s{value}"
        return strategy

    out = _framework._framework(
        sample,
        2,
        radius=recorder(1.0, Radius),
        denv=recorder(2.0, DeltaEnv),
        k=5,
    )
    assert order == [("radius", 2, 5), ("denv", 2, 5)]
    np.testing.assert_array_equal(np.asarray(out.properties_.radius), 1.0)
    np.testing.assert_array_equal(np.asarray(out.properties_.denv), 2.0)
    assert out.framework.name == "s1.0+s2.0+" + "+".join(["not_available"] * 3)
    assert out.framework.parameters["radius"] == {
        "strategy": "s1.0",
        "parameters": {"property_name": "radius", "k": 5},
    }


def test_private_framework_validates_batches(voids):
    with pytest.raises(TypeError):
        _framework._framework(voids, "2")


# =============================================================================
# DESCRIPTION
# =============================================================================


def test_strategy_settings_uses_given_or_default():
    def strategy(voids, batches=1, *, a, b=2.0, c=np.arange(2), **kwargs):
        return None

    got = _framework.strategy_settings(strategy, "radius", {"a": 1, "z": 9})
    assert got == {"a": 1, "b": 2.0, "c": [0, 1]}
    # property_name is passed as a setting when the strategy takes it
    got = _framework.strategy_settings(not_available, "denv", {})
    assert got == {"property_name": "denv"}


def test_framework_info():
    strategies = {"radius": not_available, "geometry": sphere}
    info = _framework.framework_info(strategies, {"n_points": 10})
    assert isinstance(info, FrameworkInfo)
    assert info.name == "not_available+sphere"
    assert info.parameters == {
        "radius": {
            "strategy": "not_available",
            "parameters": {"property_name": "radius"},
        },
        "geometry": {"strategy": "sphere", "parameters": {"n_points": 10}},
    }


@pytest.mark.parametrize(
    "value, expected",
    [
        (None, None),
        (True, True),
        (3, 3),
        (2.5, 2.5),
        ("txt", "txt"),
        (np.float32(1.5), 1.5),
        (np.int64(4), 4),
        (np.array([1, 2]), [1, 2]),
        (BinArray([0.0, 1.0, 2.0]), [0.0, 1.0, 2.0]),
        ((1, np.int64(2), (3,)), [1, 2, [3]]),
        ([np.array([0.5])], [[0.5]]),
    ],
)
def test_to_json(value, expected):
    got = _framework._to_json(value)
    assert got == expected
    assert type(got) is type(expected)


def test_to_json_bins_scheme():
    scheme = BinsScheeme(
        radial_bins=[0, 1, 2], mu_s_bins=([0, 0.5, 1], [0, 10])
    )
    assert _framework._to_json(scheme) == {
        "radial_bins": [0, 1, 2],
        "mu_s_bins": [[0.0, 0.5, 1.0], [0, 10]],
        "sigma_pi_bins": None,
    }


def test_to_json_unknown_type():
    with pytest.raises(TypeError, match="Cannot describe .* object"):
        _framework._to_json(object())
