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

"""Tests for voidfindertk.core.frameworks.default_framework.

The properties a VoidsSingle takes from ``extra_`` when it is built
(apply_default_framework), and re-reading them with from_extra.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.core.frameworks import default_framework as dfw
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


def voids_with_extra(extra, n_voids=4, seed=0, **kwargs):
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, 100, (500, 3))
    box = Box(
        size=100.0,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )
    return VoidsSingle(
        method="finder",
        box=box,
        centers_=rng.uniform(0, 100, (n_voids, 3)),
        extra_=extra,
        **kwargs,
    )


@attrs.define
class Source:
    voids: VoidsSingle

    def load(self):
        return self.voids


# =============================================================================
# ON CONSTRUCTION
# =============================================================================


def test_extra_becomes_properties_on_construction():
    voids = voids_with_extra(
        {
            "radius": [1.0, 2.0, 3.0, 4.0],
            "tracers": [[1, 2], [], [3], [4, 5, 6]],
            "other": "kept in extra_ only",
        }
    )
    assert voids.framework == FrameworkInfo(name="DefaultFramework")
    np.testing.assert_array_equal(
        np.asarray(voids.properties_.radius), [1, 2, 3, 4]
    )
    assert np.isnan(np.asarray(voids.properties_.denv)).all()
    tracers = voids.properties_.tracers.tracers
    assert [t.tolist() for t in tracers] == [[1, 2], [], [3], [4, 5, 6]]
    assert all(t.dtype == np.int64 for t in tracers)
    assert set(voids.properties_.to_dict) == {
        "radius",
        "denv",
        "tracers",
        "velocity",
        "geometry",
    }
    assert np.asarray(voids.properties_.velocity).shape == (4, 3)
    assert np.isnan(voids.properties_.geometry.volume()).all()


def test_missing_entries_are_not_available():
    voids = voids_with_extra({})
    assert np.isnan(np.asarray(voids.properties_.radius)).all()
    assert all(t.size == 0 for t in voids.properties_.tracers.tracers)


def test_given_properties_are_kept():
    props = GlobalProperties()
    props.radius = Radius(radius=np.full(4, 9.0))
    voids = voids_with_extra({"radius": [1.0] * 4}, properties_=props)
    np.testing.assert_array_equal(np.asarray(voids.properties_.radius), 9)
    assert set(props.to_dict) == {"radius"}  # caller's registry intact


def test_not_applied_with_an_explicit_framework():
    voids = voids_with_extra({"radius": [1.0] * 4}, framework="Other")
    assert voids.framework.name == "Other"
    assert len(voids.properties_.to_dict) == 0


@pytest.mark.parametrize(
    "extra",
    [
        {"radius": [1.0, 2.0]},
        {"denv": np.ones((4, 2))},
        {"tracers": [[1]] * 3},
    ],
)
def test_invalid_extra(extra):
    with pytest.raises(ValueError):
        voids_with_extra(extra)


# =============================================================================
# FROMEXTRA IN A FRAMEWORK
# =============================================================================


def test_framework_of_from_extra_on_an_ensemble():
    members = [
        voids_with_extra({"radius": [float(s)] * 4}, seed=s) for s in (1, 2)
    ]
    ensemble = VoidsEnsemble.from_sources([Source(m) for m in members])
    np.testing.assert_array_equal(
        np.asarray(ensemble.properties_.radius), [1] * 4 + [2] * 4
    )
    out = ensemble.filter_by_index([0, 5]).to_framework(2, radius="from_extra")
    np.testing.assert_array_equal(
        np.asarray(out.properties_.radius), [1.0, 2.0]
    )


# =============================================================================
# HELPERS OF THE MODULE
# =============================================================================


def test_default_properties():
    assert dfw.DEFAULT_PROPERTIES == (
        "radius",
        "denv",
        "tracers",
        "velocity",
        "geometry",
    )


def test_values_from_extra_present():
    extra = voids_with_extra(
        {
            "radius": [1, 2, 3, 4],
            "velocity": np.arange(12).reshape(4, 3),
            "tracers": [[1], [2, 3], [], [4]],
        }
    ).extra_
    radius = dfw.values_from_extra("radius", extra, 4)
    assert radius.dtype == float
    np.testing.assert_array_equal(radius, [1, 2, 3, 4])
    velocity = dfw.values_from_extra("velocity", extra, 4)
    np.testing.assert_array_equal(velocity, np.arange(12).reshape(4, 3))
    tracers = dfw.values_from_extra("tracers", extra, 4)
    assert [t.tolist() for t in tracers] == [[1], [2, 3], [], [4]]
    assert all(t.dtype == np.int64 for t in tracers)


def test_values_from_extra_missing():
    extra = voids_with_extra({}).extra_
    assert dfw.values_from_extra("geometry", extra, 3) == [None] * 3
    assert np.isnan(dfw.values_from_extra("denv", extra, 3)).all()
    velocity = dfw.values_from_extra("velocity", extra, 3)
    assert velocity.shape == (3, 3) and np.isnan(velocity).all()
    tracers = dfw.values_from_extra("tracers", extra, 3)
    assert len(tracers) == 3
    assert all(t.size == 0 and t.dtype == np.int64 for t in tracers)


def test_values_from_extra_bad_velocity_shape():
    voids = voids_with_extra({})
    object.__setattr__(voids.extra_, "velocity", np.zeros((4, 2)))
    with pytest.raises(ValueError, match=r"extra_.velocity must have shape"):
        dfw.values_from_extra("velocity", voids.extra_, 4)


@pytest.mark.parametrize(
    "name, values, kind",
    [
        ("radius", np.array([1.0, 2.0]), Radius),
        ("denv", np.array([-0.5, 0.1]), DeltaEnv),
        ("velocity", np.ones((2, 3)), Velocity),
    ],
)
def test_make_property_numeric(name, values, kind):
    prop = dfw.make_property(name, values)
    assert isinstance(prop, kind)
    np.testing.assert_array_equal(np.asarray(prop), values)


def test_make_property_tracers_and_geometry():
    rows = (np.array([1, 2]), np.array([], dtype=np.int64))
    tracers = dfw.make_property("tracers", rows)
    assert isinstance(tracers, Tracers)
    assert [t.tolist() for t in tracers.tracers] == [[1, 2], []]
    geometry = dfw.make_property("geometry", [None, None, None])
    assert isinstance(geometry, Geometry)
    assert len(geometry) == 3
    assert np.isnan(geometry.volume()).all()


def test_make_property_unknown():
    with pytest.raises(ValueError, match="Unknown framework property 'mass'"):
        dfw.make_property("mass", np.ones(2))


def test_apply_default_framework_in_place():
    voids = voids_with_extra({"denv": [0.1, 0.2, 0.3, 0.4]})
    props = GlobalProperties()
    props.radius = Radius(radius=np.full(4, 5.0))
    object.__setattr__(voids, "_properties", props)
    object.__setattr__(voids, "framework", FrameworkInfo(name="X"))
    assert dfw.apply_default_framework(voids) is None
    assert voids.framework == FrameworkInfo(name="DefaultFramework")
    assert voids.properties_ is not props
    np.testing.assert_array_equal(np.asarray(voids.properties_.radius), 5.0)
    np.testing.assert_array_equal(
        np.asarray(voids.properties_.denv), [0.1, 0.2, 0.3, 0.4]
    )
    assert set(props.to_dict) == {"radius"}
