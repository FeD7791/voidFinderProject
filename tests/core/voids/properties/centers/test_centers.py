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

"""Tests for voidfindertk.core.voids.properties.centers.centers."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.voids.properties.centers import centers as cmod
from voidfindertk.core.voids.properties.centers.centers import Centers
from voidfindertk.core.voids.properties.properties_abc import (
    VectorPropertiesABC,
)

# =============================================================================
# TESTS
# =============================================================================


@pytest.fixture
def positions():
    return np.random.default_rng(42).uniform(0, 100, size=(6, 3))


def test_as_positions_converts_to_float():
    out = cmod._as_positions([[1, 2, 3], [4, 5, 6]])
    assert out.dtype == float
    assert out.shape == (2, 3)


@pytest.mark.parametrize(
    "value", [[1.0, 2.0, 3.0], [[1.0, 2.0]], np.zeros((2, 3, 1))]
)
def test_as_positions_rejects_other_shapes(value):
    with pytest.raises(ValueError, match=r"\(n_voids, 3\)"):
        cmod._as_positions(value)


def test_centers_stores_the_array(positions):
    centers = Centers(centers=positions)
    assert isinstance(centers, VectorPropertiesABC)
    np.testing.assert_array_equal(centers.centers, positions)
    assert centers.centers is centers.property
    assert len(centers) == 6
    assert centers.shape == (6, 3)


def test_centers_behave_like_an_array(positions):
    centers = Centers(centers=positions)
    np.testing.assert_array_equal(np.asarray(centers), positions)
    np.testing.assert_array_equal(centers[1], positions[1])
    np.testing.assert_allclose(centers.project("z"), positions[:, 2])
    np.testing.assert_allclose(centers.norm, np.linalg.norm(positions, axis=1))


def test_centers_filter_and_update(positions):
    centers = Centers(centers=positions)
    sub = centers.filter_by_index([4, 1])
    assert isinstance(sub, Centers)
    np.testing.assert_array_equal(sub.centers, positions[[4, 1]])
    sub.update(Centers(centers=positions[:2]))
    assert sub.centers.shape == (4, 3)
    np.testing.assert_array_equal(sub.centers[2:], positions[:2])


def test_centers_repr(positions):
    text = repr(Centers(centers=positions))
    assert text.startswith("Centers(")
    assert "77.3956" in text  # the values are shown


def test_centers_reject_bad_input():
    with pytest.raises(ValueError):
        Centers(centers=np.zeros(3))
