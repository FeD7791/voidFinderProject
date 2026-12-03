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

"""Tests for voidfindertk.core.voids.properties.denv.denv."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.voids.properties.denv.denv import DeltaEnv
from voidfindertk.core.voids.properties.properties_abc import (
    NumericPropertiesABC,
)

# =============================================================================
# TESTS
# =============================================================================


@pytest.fixture
def values():
    return np.random.default_rng(3).uniform(-0.9, 0.5, size=8)


def test_denv_stores_an_array(values):
    denv = DeltaEnv(denv=list(values))
    assert isinstance(denv, NumericPropertiesABC)
    assert isinstance(denv.denv, np.ndarray)
    np.testing.assert_array_equal(denv.denv, values)
    assert denv.entropy_analysis is None
    assert len(denv) == 8


def test_denv_filters(values):
    denv = DeltaEnv(denv=values)
    np.testing.assert_array_equal(
        denv.filter_by_range([-0.5, 0.0]),
        np.flatnonzero((values >= -0.5) & (values <= 0.0)),
    )
    bins = denv.filter_by_bins([-1.0, 0.0, 1.0])
    assert sum(len(b) for b in bins) == 8
    assert np.all(values[bins[0]] < 0)


def test_filter_by_index_keeps_the_entropy_analysis(values):
    analysis = object()
    denv = DeltaEnv(denv=values, entropy_analysis=analysis)
    sub = denv.filter_by_index([0, 2])
    assert isinstance(sub, DeltaEnv)
    np.testing.assert_array_equal(sub.denv, values[[0, 2]])
    assert sub.entropy_analysis is analysis


def test_update_concatenates_and_drops_the_analysis(values):
    denv = DeltaEnv(denv=values[:3], entropy_analysis=object())
    denv.update(DeltaEnv(denv=values[3:], entropy_analysis=object()))
    np.testing.assert_array_equal(denv.denv, values)
    assert denv.entropy_analysis is None


def test_repr_is_the_array_repr(values):
    assert repr(DeltaEnv(denv=values)) == repr(values)
