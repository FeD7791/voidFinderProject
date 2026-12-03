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

"""Tests for voidfindertk.core.voids.properties.radius.radius."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.voids.properties.properties_abc import (
    NumericPropertiesABC,
)
from voidfindertk.core.voids.properties.radius.radius import Radius

# =============================================================================
# TESTS
# =============================================================================


@pytest.fixture
def values():
    return np.random.default_rng(9).uniform(5.0, 30.0, size=10)


def test_radius_converts_to_array(values):
    radius = Radius(radius=list(values))
    assert isinstance(radius, NumericPropertiesABC)
    assert isinstance(radius.radius, np.ndarray)
    assert radius.radius is radius.property
    np.testing.assert_array_equal(radius.radius, values)


def test_radius_behaves_like_an_array(values):
    radius = Radius(radius=values)
    assert radius.shape == (10,)
    assert radius.max() == values.max()
    np.testing.assert_allclose(np.log10(radius), np.log10(values))
    assert radius[3] == values[3]


def test_radius_filters(values):
    radius = Radius(radius=values)
    idx = radius.filter_by_range([10.0, 20.0])
    np.testing.assert_array_equal(
        idx, np.flatnonzero((values >= 10) & (values <= 20))
    )
    by_bins = radius.filter_by_bins([5.0, 15.0, 30.0])
    assert sorted(np.concatenate(by_bins)) == list(range(10))
    sub = radius.filter_by_index(idx)
    assert isinstance(sub, Radius)
    np.testing.assert_array_equal(sub.radius, values[idx])


def test_radius_update(values):
    radius = Radius(radius=values[:4])
    radius.update(Radius(radius=values[4:]))
    np.testing.assert_array_equal(radius.radius, values)


def test_radius_repr(values):
    assert repr(Radius(radius=values)) == repr(values)
