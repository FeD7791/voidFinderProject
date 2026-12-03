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

"""Tests for a framework strategy.

Module: voidfindertk.core.frameworks.strategies.tracers._radius_tracers
"""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.frameworks.strategies import tracers
from voidfindertk.core.frameworks.strategies.tracers import _radius_tracers
from voidfindertk.core.voids.properties import Tracers

# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture(scope="module")
def grown(small_voids):
    """Radius 1.3 times the carved one: every void has some tracers."""
    return np.asarray(small_voids.extra_.radius) * 1.3


def brute_force(voids, radius, periodic_dist):
    xyz = voids.box.xyz_
    return [
        np.flatnonzero(periodic_dist(xyz, c) <= r) if r > 0 else []
        for c, r in zip(voids.centers_, radius)
    ]


# =============================================================================
# TESTS
# =============================================================================


def test_exported():
    assert tracers.radius_tracers is _radius_tracers.radius_tracers


@pytest.mark.parametrize("batches", [1, 2, 6])
def test_match_brute_force(
    small_voids, grown, with_radius, periodic_dist, batches
):
    got = _radius_tracers.radius_tracers(
        with_radius(small_voids, grown), batches, r_max=3
    )
    assert isinstance(got, Tracers)
    expected = brute_force(small_voids, grown, periodic_dist)
    assert all(len(e) > 0 for e in expected)
    for g, e in zip(got.tracers, expected):
        np.testing.assert_array_equal(np.sort(g), e)


def test_carved_radius_holds_no_tracers(small_voids_carved_radius):
    got = _radius_tracers.radius_tracers(small_voids_carved_radius)
    assert all(len(t) == 0 for t in got.tracers)


def test_voids_without_radius_get_no_tracers(
    small_voids, grown, with_radius, periodic_dist
):
    radius = grown.copy()
    radius[[0, 3]] = [np.nan, 0.0]
    got = _radius_tracers.radius_tracers(with_radius(small_voids, radius), 2)
    assert len(got.tracers) == len(small_voids)
    for i in (0, 3):
        assert got.tracers[i].size == 0
        assert got.tracers[i].dtype == np.int64
    expected = brute_force(small_voids, radius, periodic_dist)
    for i in (1, 2, 4, 5):
        np.testing.assert_array_equal(np.sort(got.tracers[i]), expected[i])


@pytest.mark.xfail(
    reason=(
        "radius_tracers raises 'Cannot split 0 voids into 1 batches' when "
        "no void has a valid radius, instead of empty tracers"
    ),
    strict=True,
)
def test_no_void_with_radius(small_voids, with_radius):
    nan = with_radius(small_voids, np.full(len(small_voids), np.nan))
    got = _radius_tracers.radius_tracers(nan)
    assert all(len(t) == 0 for t in got.tracers)


def test_tracers_within_radius_in_order(
    small_voids, grown, with_radius, periodic_dist
):
    sample = with_radius(small_voids, grown)
    got = _radius_tracers.tracers_within_radius(sample, batches=4)
    assert len(got) == len(small_voids)
    expected = brute_force(small_voids, grown, periodic_dist)
    for g, e in zip(got, expected):
        np.testing.assert_array_equal(np.sort(g), e)
