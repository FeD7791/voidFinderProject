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

"""Tests for voidfindertk.core.voids.properties.tracers.tracers."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.voids.properties.properties_abc import PropertiesABC
from voidfindertk.core.voids.properties.tracers.tracers import Tracers

# =============================================================================
# TESTS
# =============================================================================


@pytest.fixture
def rows():
    return [np.array([0, 1, 2]), np.array([5]), np.array([], dtype=int)]


def test_tracers_stores_the_list(rows):
    tracers = Tracers(tracers=rows)
    assert isinstance(tracers, PropertiesABC)
    assert tracers.tracers is rows
    assert len(tracers) == 3


def test_tracers_indexing(rows):
    tracers = Tracers(tracers=rows)
    np.testing.assert_array_equal(tracers[0], [0, 1, 2])
    picked = tracers[[2, 1]]
    assert isinstance(picked, list)
    np.testing.assert_array_equal(picked[1], [5])


def test_tracers_filter_by_index(rows):
    sub = Tracers(tracers=rows).filter_by_index([1, 0])
    assert isinstance(sub, Tracers)
    assert len(sub) == 2
    np.testing.assert_array_equal(sub.tracers[0], [5])
    np.testing.assert_array_equal(sub.tracers[1], [0, 1, 2])


def test_tracers_update_concatenates_lists(rows):
    tracers = Tracers(tracers=list(rows))
    tracers.update(Tracers(tracers=[np.array([9, 8])]))
    assert len(tracers) == 4
    np.testing.assert_array_equal(tracers.tracers[-1], [9, 8])
    assert len(rows) == 3


def test_tracers_repr(rows):
    text = repr(Tracers(tracers=rows))
    assert text.startswith("<Tracers")
    assert "tracers" in text
