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

"""Tests for voidfindertk.core.frameworks.strategies._from_extra."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.frameworks import strategies
from voidfindertk.core.frameworks.strategies import _from_extra
from voidfindertk.core.voids.properties import (
    DeltaEnv,
    Radius,
    Tracers,
    Velocity,
)
from voidfindertk.core.voids.properties.geometry import Geometry

# =============================================================================
# TESTS
# =============================================================================


def test_exported():
    assert strategies.from_extra is _from_extra.from_extra


@pytest.mark.parametrize("batches", [1, 2, 6])
def test_radius_is_read_in_batches(small_voids, batches):
    radius = _from_extra.from_extra(
        small_voids, batches, property_name="radius", r_max=10
    )
    assert isinstance(radius, Radius)
    np.testing.assert_array_equal(
        np.asarray(radius), small_voids.extra_.radius
    )


@pytest.mark.parametrize(
    "name, kind, shape",
    [("denv", DeltaEnv, (6,)), ("velocity", Velocity, (6, 3))],
)
def test_missing_numeric_entries_are_nan(small_voids, name, kind, shape):
    prop = _from_extra.from_extra(small_voids, 3, property_name=name)
    assert isinstance(prop, kind)
    assert np.asarray(prop).shape == shape
    assert np.isnan(np.asarray(prop)).all()


def test_missing_tracers_and_geometry(small_voids):
    tracers = _from_extra.from_extra(small_voids, 2, property_name="tracers")
    assert isinstance(tracers, Tracers)
    assert len(tracers.tracers) == 6
    assert all(t.size == 0 for t in tracers.tracers)
    geometry = _from_extra.from_extra(small_voids, 2, property_name="geometry")
    assert isinstance(geometry, Geometry)
    assert len(geometry) == 6
    assert np.isnan(geometry.volume()).all()


def test_on_an_ensemble(carved_voids, make_ensemble):
    members = [carved_voids(seed=s, n_tracers=3000, n_voids=3) for s in (1, 2)]
    ensemble = make_ensemble(members)
    radius = _from_extra.from_extra(ensemble, 2, property_name="radius")
    np.testing.assert_array_equal(
        np.asarray(radius),
        np.concatenate([m.extra_.radius for m in members]),
    )


def test_join_properties_concatenates_in_order():
    parts = [Radius(radius=np.array([1.0, 2.0])), Radius(radius=[3.0])]
    joined = _from_extra.join_properties(parts)
    np.testing.assert_array_equal(np.asarray(joined), [1.0, 2.0, 3.0])


def test_join_properties_single_part_is_returned():
    part = Radius(radius=np.array([1.0]))
    assert _from_extra.join_properties([part]) is part
