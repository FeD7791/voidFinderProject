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

"""Tests for the Velocity property."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.binning import BinArray
from voidfindertk.core.voids.properties import Velocity


# =============================================================================
# TESTS
# =============================================================================


def test_velocity_is_a_float_n_by_3_array():
    velocity = Velocity(velocity=[[1, 2, 3], [4, 5, 6]])
    assert velocity.velocity.dtype == float
    assert np.asarray(velocity).shape == (2, 3)
    assert len(velocity) == 2


@pytest.mark.parametrize(
    "value", [np.zeros(4), np.zeros((4, 2)), np.zeros((2, 3, 1))]
)
def test_velocity_rejects_other_shapes(value):
    with pytest.raises(ValueError, match="shape"):
        Velocity(velocity=value)


def test_velocity_filter_and_update():
    values = np.arange(12, dtype=float).reshape(4, 3)
    velocity = Velocity(velocity=values)
    np.testing.assert_array_equal(
        np.asarray(velocity.filter_by_index([0, 2])), values[[0, 2]]
    )
    velocity.update(Velocity(velocity=values[:1]))
    np.testing.assert_array_equal(
        np.asarray(velocity), np.vstack([values, values[:1]])
    )


# =============================================================================
# VECTOR METHODS
# =============================================================================


@pytest.fixture
def velocity():
    return Velocity(
        velocity=[[3.0, 4.0, 0.0], [0.0, 0.0, -2.0], [np.nan] * 3, [1, 1, 0]]
    )


def test_norm_project_and_cos_angle(velocity):
    np.testing.assert_allclose(velocity.norm, [5, 2, np.nan, np.sqrt(2)])
    np.testing.assert_allclose(velocity.project("z"), [0, -2, np.nan, 0])
    # the direction need not be a unit vector
    np.testing.assert_allclose(velocity.project([0, 0, 5]), [0, -2, np.nan, 0])
    np.testing.assert_allclose(
        velocity.cos_angle("x"), [0.6, 0, np.nan, 1 / np.sqrt(2)]
    )


def test_one_direction_per_void(velocity):
    directions = np.array([[1, 0, 0], [0, 0, 1], [1, 0, 0], [0, 1, 0]])
    np.testing.assert_allclose(
        velocity.cos_angle(directions), [0.6, -1, np.nan, 1 / np.sqrt(2)]
    )


def test_filter_by_modulus(velocity):
    groups = velocity.filter_by_modulus(BinArray([0, 2, 6]))
    assert [g.tolist() for g in groups] == [[3], [0, 1]]  # NaN in no bin
    groups = velocity.filter_by_modulus(BinArray([-3, 0, 1]), direction="z")
    assert [g.tolist() for g in groups] == [[1], [0, 3]]


def test_filter_by_direction(velocity):
    groups = velocity.filter_by_direction(BinArray([-1, 0, 1]), "z")
    assert [g.tolist() for g in groups] == [[1], [0, 3]]


def test_filter_by_bins_uses_the_modulus(velocity):
    bins = BinArray([0, 2, 6])
    assert [g.tolist() for g in velocity.filter_by_bins(bins)] == [
        g.tolist() for g in velocity.filter_by_modulus(bins)
    ]
