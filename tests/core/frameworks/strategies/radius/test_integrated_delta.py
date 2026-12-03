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

Module: voidfindertk.core.frameworks.strategies.radius._integrated_delta
"""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.frameworks.strategies import radius
from voidfindertk.core.frameworks.strategies.radius import _integrated_delta
from voidfindertk.core.voids.properties import Radius

# =============================================================================
# METHODS
# =============================================================================


def test_exported():
    assert radius.integrated_delta is _integrated_delta.integrated_delta


def test_integrated_delta_radius_by_hand():
    # tracers at 1, 2, 3, 4: mid points 1.5, 2.5, 3.5 hold 1, 2, 3 tracers
    dist = np.array([3.0, 1.0, 4.0, 2.0])
    mids = np.array([1.5, 2.5, 3.5])
    mean_dens = 0.1
    delta = np.arange(1, 4) / (4 / 3 * np.pi * mids**3) / mean_dens - 1
    threshold = (delta[1] + delta[2]) / 2  # between the 2nd and 3rd values
    assert delta[2] < threshold < delta[1]
    got = _integrated_delta.integrated_delta_radius(
        [dist], threshold, mean_dens
    )
    np.testing.assert_allclose(got, [3.5])


def test_integrated_delta_radius_largest_below():
    # contrast decreasing then increasing: the LAST mid point below wins
    dist = np.array([0.1, 0.2, 5.0, 6.0, 6.1, 6.2, 6.3, 6.4])
    got = _integrated_delta.integrated_delta_radius([dist], 10.0, 0.01)
    sorted_dist = np.sort(dist)
    mids = (sorted_dist[1:] + sorted_dist[:-1]) / 2
    delta = np.arange(1, 8) / (4 / 3 * np.pi * mids**3) / 0.01 - 1
    np.testing.assert_allclose(got, [mids[delta < 10.0][-1]])


@pytest.mark.parametrize("dist", [np.array([]), np.array([1.0])])
def test_integrated_delta_radius_too_few_tracers(dist):
    got = _integrated_delta.integrated_delta_radius([dist], -0.8, 1.0)
    assert np.isnan(got).all()


def test_integrated_delta_radius_never_below():
    # dense neighbours: contrast always above the threshold
    dist = np.linspace(0.01, 0.1, 50)
    got = _integrated_delta.integrated_delta_radius([dist], -0.8, 1.0)
    assert np.isnan(got[0])


def test_integrated_delta_radius_one_per_void():
    rng = np.random.default_rng(0)
    distances = [np.sort(rng.uniform(0, 10, n)) for n in (5, 50, 500)]
    got = _integrated_delta.integrated_delta_radius(distances, -0.5, 0.1)
    assert got.shape == (3,)


# =============================================================================
# STRATEGY
# =============================================================================


def test_radius_of_carved_spheres(small_voids):
    got = _integrated_delta.integrated_delta(small_voids, r_max=24)
    assert isinstance(got, Radius)
    # empty sphere of radius R in a uniform box: Delta(<r) = -R^3 / r^3,
    # which is -0.8 at r = R / 0.8^(1/3)
    np.testing.assert_allclose(
        np.asarray(got), small_voids.extra_.radius / 0.8 ** (1 / 3), rtol=0.1
    )


def test_radius_independent_of_batches(small_voids):
    one = _integrated_delta.integrated_delta(small_voids, 1, r_max=24)
    three = _integrated_delta.integrated_delta(
        small_voids, 3, r_max=24, unknown="ignored"
    )
    np.testing.assert_array_equal(np.asarray(one), np.asarray(three))


def test_radius_larger_delta_gives_larger_radius(small_voids):
    low = np.asarray(
        _integrated_delta.integrated_delta(small_voids, r_max=24, delta=-0.9)
    )
    high = np.asarray(
        _integrated_delta.integrated_delta(small_voids, r_max=24, delta=-0.5)
    )
    assert np.all(high > low)


def test_radius_nan_when_search_too_short(small_voids):
    # within the carved sphere there are no tracers at all
    got = _integrated_delta.integrated_delta(small_voids, r_max=5)
    assert np.isnan(np.asarray(got)).all()


def test_r_max_is_required(small_voids):
    with pytest.raises(TypeError):
        _integrated_delta.integrated_delta(small_voids)
