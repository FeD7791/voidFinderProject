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

"""Tests for voidfindertk.core.voids.properties.velocity.velocity."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.voids.properties.properties_abc import (
    VectorPropertiesABC,
)
from voidfindertk.core.voids.properties.velocity import velocity as vmod
from voidfindertk.core.voids.properties.velocity.velocity import Velocity

# =============================================================================
# TESTS
# =============================================================================


@pytest.fixture
def values():
    rng = np.random.default_rng(7)
    vel = rng.normal(0, 300, size=(5, 3))
    vel[3] = np.nan
    return vel


def test_as_velocity():
    out = vmod._as_velocity([[1, 2, 3]])
    assert out.dtype == float
    with pytest.raises(ValueError, match="velocity must have shape"):
        vmod._as_velocity([[1, 2]])
    with pytest.raises(ValueError):
        vmod._as_velocity([1, 2, 3])


def test_velocity_property(values):
    vel = Velocity(velocity=values)
    assert isinstance(vel, VectorPropertiesABC)
    assert vel.velocity is vel.property
    np.testing.assert_array_equal(vel.velocity, values)
    assert len(vel) == 5


def test_velocity_vector_methods(values):
    vel = Velocity(velocity=values)
    norm = vel.norm
    np.testing.assert_allclose(
        norm[[0, 1, 2, 4]], np.linalg.norm(values[[0, 1, 2, 4]], axis=1)
    )
    assert np.isnan(norm[3])
    np.testing.assert_allclose(vel.project("y")[0], values[0, 1])
    cos = vel.cos_angle("z")
    np.testing.assert_allclose(cos[0], values[0, 2] / norm[0])
    # the NaN void falls in no bin
    bins = [0.0, 1e6]
    assert 3 not in vel.filter_by_modulus(bins)[0]
    assert 3 not in vel.filter_by_direction([-1.0, 1.0001], "z")[0]


def test_velocity_filter_and_update(values):
    vel = Velocity(velocity=values)
    sub = vel.filter_by_index([0, 3])
    assert isinstance(sub, Velocity)
    assert sub.velocity.shape == (2, 3)
    sub.update(vel)
    assert sub.velocity.shape == (7, 3)


def test_velocity_repr(values):
    assert repr(Velocity(velocity=values)).startswith("Velocity(")
