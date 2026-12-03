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

"""Tests for voidfindertk.core.voids.counters.counter_tools."""

# =============================================================================
# IMPORTS
# =============================================================================

from types import SimpleNamespace

import numpy as np

import pytest

from voidfindertk.core.voids.counters import counter_tools

# =============================================================================
# TESTS
# =============================================================================


def test_void_radius_dist():
    counts = SimpleNamespace(
        dist=[np.array([1.0, 2.0, 4.0]), np.array([3.0, 9.0])]
    )
    out = counter_tools.void_radius_dist(counts, np.array([2.0, 3.0]))
    assert len(out) == 2
    np.testing.assert_allclose(out[0], [0.5, 1.0, 2.0])
    np.testing.assert_allclose(out[1], [1.0, 3.0])


def test_mean_velocity():
    rng = np.random.default_rng(4)
    v_xyz = rng.normal(size=(6, 3))
    counts = SimpleNamespace(
        dist=[np.array([0.5, 1.0, 1.5, 3.0]), np.array([2.0, 6.0])],
        index=[np.array([0, 1, 2, 3]), np.array([4, 5])],
    )
    radius = np.array([1.0, 4.0])
    out = counter_tools.mean_velocity(
        v_xyz, counts, range=(0.8, 1.6), radius=radius
    )
    assert out.shape == (2, 3)
    # void 0: d in (0.8, 1.6] -> tracers 1, 2
    np.testing.assert_allclose(out[0], v_xyz[[1, 2]].mean(axis=0))
    # void 1: d in (3.2, 6.4] -> tracer 5
    np.testing.assert_allclose(out[1], v_xyz[5])


def test_min_image_convention_explicit_ref():
    arr = np.array([[99.0, 50.0, 1.0], [1.0, 50.0, 99.0], [40.0, 50.0, 70.0]])
    out = counter_tools.min_image_convention(
        arr=arr, box_length=100.0, ref=np.array([0.0, 50.0, 0.0])
    )
    np.testing.assert_allclose(
        out, [[-1.0, 50.0, 1.0], [1.0, 50.0, -1.0], [40.0, 50.0, -30.0]]
    )


def test_min_image_convention_default_ref():
    arr = np.array([[99.0, 0.5, 50.0], [1.0, 99.5, 52.0], [98.0, 2.0, 48.0]])
    out = counter_tools.min_image_convention(
        arr=arr, box_length=100.0, ref=None
    )
    np.testing.assert_allclose(
        out, [[99.0, 0.5, 50.0], [101.0, -0.5, 52.0], [98.0, 2.0, 48.0]]
    )
    # Inputs are not modified
    assert arr[1, 0] == 1.0


def test_min_image_convention_no_wrap_needed():
    rng = np.random.default_rng(0)
    arr = rng.uniform(40.0, 60.0, size=(20, 3))
    out = counter_tools.min_image_convention(
        arr=arr, box_length=100.0, ref=None
    )
    np.testing.assert_allclose(out, arr)


def test_find_barycenter_across_boundary():
    arr = np.array([[99.0, 10.0, 10.0], [3.0, 10.0, 10.0]])
    out = counter_tools.find_barycenter(
        arr=arr, box_length=100.0, ref=None, weights=None
    )
    np.testing.assert_allclose(out, [1.0, 10.0, 10.0])


def test_find_barycenter_weights():
    arr = np.array([[96.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
    out = counter_tools.find_barycenter(
        arr=arr, box_length=100.0, ref=None, weights=np.array([1.0, 3.0])
    )
    # cluster coords: 96 and 102 -> weighted mean 100.5 -> 0.5
    np.testing.assert_allclose(out, [0.5, 0.0, 0.0])


def test_find_barycenter_inside_box():
    rng = np.random.default_rng(2)
    arr = rng.uniform(20.0, 30.0, size=(50, 3))
    out = counter_tools.find_barycenter(
        arr=arr, box_length=100.0, ref=arr[3], weights=None
    )
    np.testing.assert_allclose(out, arr.mean(axis=0))
    assert np.all((out >= 0) & (out < 100.0))


def test_find_barycenter_bad_weights():
    with pytest.raises((ValueError, TypeError)):
        counter_tools.find_barycenter(
            arr=np.ones((3, 3)),
            box_length=10.0,
            ref=None,
            weights=np.ones(2),
        )
