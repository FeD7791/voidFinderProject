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

"""Tests for the properties a VoidsSingle takes from ``extra_`` when it is
built (apply_default_framework), and for re-reading them with FromExtra."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.core.frameworks.framework import Framework
from voidfindertk.core.frameworks.strategies.from_extra import FromExtra
from voidfindertk.core.voids.periodic import VoidsEnsemble, VoidsSingle
from voidfindertk.core.voids.properties import GlobalProperties, Radius
from voidfindertk.core.voids.voids_abc import FrameworkInfo


# =============================================================================
# HELPERS
# =============================================================================


def voids_with_extra(extra, n_voids=4, seed=0, **kwargs):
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


@attrs.define
class Source:
    voids: VoidsSingle

    def load(self):
        return self.voids


# =============================================================================
# ON CONSTRUCTION
# =============================================================================


def test_extra_becomes_properties_on_construction():
    voids = voids_with_extra({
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
    [{"radius": [1.0, 2.0]}, {"denv": np.ones((4, 2))},
     {"tracers": [[1]] * 3}],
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
    framework = Framework(radius=FromExtra("radius"))
    out = framework(ensemble.filter_by_index([0, 5]), batches=2)
    np.testing.assert_array_equal(
        np.asarray(out.properties_.radius), [1.0, 2.0]
    )
