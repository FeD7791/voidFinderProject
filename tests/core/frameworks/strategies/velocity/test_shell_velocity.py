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

Module: voidfindertk.core.frameworks.strategies.velocity._shell_velocity
"""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.frameworks.strategies import velocity
from voidfindertk.core.frameworks.strategies.velocity import _shell_velocity
from voidfindertk.core.voids.properties import Velocity

# =============================================================================
# HELPERS
# =============================================================================


def brute_force(voids, radius, k_min, k_max, periodic_dist):
    xyz, v = voids.box.xyz_, voids.box.v_xyz_
    out = np.full((len(voids), 3), np.nan)
    for i, (c, r) in enumerate(zip(voids.centers_, radius)):
        d = periodic_dist(xyz, c)
        shell = (d > k_min * r) & (d <= k_max * r)
        if shell.any():
            out[i] = v[shell].mean(axis=0)
    return out


# =============================================================================
# TESTS
# =============================================================================


def test_exported():
    assert velocity.shell_velocity is _shell_velocity.shell_velocity


@pytest.mark.parametrize("batches", [1, 3])
@pytest.mark.parametrize("radius_range", [(0.8, 1.2), (1.0, 1.5)])
def test_match_brute_force(
    small_voids_carved_radius, periodic_dist, batches, radius_range
):
    sample = small_voids_carved_radius
    radius = np.asarray(sample.properties_.radius)
    got = _shell_velocity.shell_velocity(
        sample, batches, radius_range=radius_range, r_max=99
    )
    assert isinstance(got, Velocity)
    expected = brute_force(sample, radius, *radius_range, periodic_dist)
    assert np.isfinite(expected).all()
    np.testing.assert_allclose(np.asarray(got), expected, rtol=1e-10)


def test_default_range(small_voids_carved_radius, periodic_dist):
    sample = small_voids_carved_radius
    radius = np.asarray(sample.properties_.radius)
    got = _shell_velocity.shell_velocity(sample)
    expected = brute_force(sample, radius, 0.8, 1.2, periodic_dist)
    np.testing.assert_allclose(np.asarray(got), expected, rtol=1e-10)


def test_voids_without_radius_get_nan(small_voids, with_radius, periodic_dist):
    radius = np.asarray(small_voids.extra_.radius).copy()
    radius[[1, 2]] = [np.nan, -1.0]
    got = np.asarray(
        _shell_velocity.shell_velocity(with_radius(small_voids, radius), 2)
    )
    assert got.shape == (len(small_voids), 3)
    assert np.isnan(got[[1, 2]]).all()
    keep = [0, 3, 4, 5]
    expected = brute_force(small_voids, radius, 0.8, 1.2, periodic_dist)
    np.testing.assert_allclose(got[keep], expected[keep], rtol=1e-10)


@pytest.mark.xfail(
    reason=(
        "shell_velocity raises 'Cannot split 0 voids into 1 batches' when "
        "no void has a valid radius, instead of NaN velocities"
    ),
    strict=True,
)
def test_no_void_with_radius(small_voids, with_radius):
    nan = with_radius(small_voids, np.full(len(small_voids), np.nan))
    got = _shell_velocity.shell_velocity(nan)
    assert np.isnan(np.asarray(got)).all()


def test_mean_shell_velocity_list(small_voids_carved_radius, periodic_dist):
    sample = small_voids_carved_radius
    got = _shell_velocity.mean_shell_velocity(sample, 2, 0.9, 1.4)
    assert isinstance(got, list) and len(got) == len(sample)
    assert all(v.shape == (3,) for v in got)
    radius = np.asarray(sample.properties_.radius)
    expected = brute_force(sample, radius, 0.9, 1.4, periodic_dist)
    np.testing.assert_allclose(np.vstack(got), expected, rtol=1e-10)


def test_invalid_range(small_voids_carved_radius):
    with pytest.raises(ValueError, match="r_min"):
        _shell_velocity.shell_velocity(
            small_voids_carved_radius, radius_range=(1.2, 0.8)
        )
