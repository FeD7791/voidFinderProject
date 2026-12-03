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

"""Tests for voidfindertk.core.frameworks.strategies._not_available."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.frameworks import strategies
from voidfindertk.core.frameworks.strategies import _not_available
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
    assert strategies.not_available is _not_available.not_available


@pytest.mark.parametrize(
    "name, kind, shape",
    [
        ("radius", Radius, (6,)),
        ("denv", DeltaEnv, (6,)),
        ("velocity", Velocity, (6, 3)),
    ],
)
def test_numeric_properties_are_nan(small_voids, name, kind, shape):
    prop = _not_available.not_available(
        small_voids, 4, property_name=name, r_max=3, other="ignored"
    )
    assert isinstance(prop, kind)
    assert np.asarray(prop).shape == shape
    assert np.isnan(np.asarray(prop)).all()


def test_tracers_are_empty(small_voids):
    prop = _not_available.not_available(small_voids, property_name="tracers")
    assert isinstance(prop, Tracers)
    assert len(prop.tracers) == len(small_voids)
    assert all(t.size == 0 and t.dtype == np.int64 for t in prop.tracers)
    # one independent array per void
    assert prop.tracers[0] is not prop.tracers[1]


def test_geometry_is_empty(small_voids):
    prop = _not_available.not_available(small_voids, property_name="geometry")
    assert isinstance(prop, Geometry)
    assert len(prop) == len(small_voids)
    assert np.isnan(prop.volume()).all()


@pytest.mark.parametrize("n_voids", [0, 1, 5])
def test_empty_property_sizes(n_voids):
    radius = _not_available.empty_property("radius", n_voids)
    assert np.asarray(radius).shape == (n_voids,)
    velocity = _not_available.empty_property("velocity", n_voids)
    assert np.asarray(velocity).shape == (n_voids, 3)
    tracers = _not_available.empty_property("tracers", n_voids)
    assert len(tracers.tracers) == n_voids


def test_empty_property_unknown_name():
    with pytest.raises(KeyError):
        _not_available.empty_property("mass", 3)


def test_property_name_is_required(small_voids):
    with pytest.raises(TypeError):
        _not_available.not_available(small_voids)
