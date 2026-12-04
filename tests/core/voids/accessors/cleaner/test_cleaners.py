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

"""Tests for voidfindertk.core.voids.accessors.cleaner.cleaners."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.voids.accessors.cleaner import cleaners

# =============================================================================
# GET CLEANER
# =============================================================================


def test_get_cleaner():
    assert (
        cleaners.get_cleaner(cleaner_method="overlap")
        is cleaners._overlap_cleaner
    )


@pytest.mark.parametrize("cleaner_method", ["<fake_method>", "cbl"])
def test_get_cleaner_invalid(cleaner_method):
    with pytest.raises(
        ValueError, match=f"{cleaner_method} in not a valid cleaner method"
    ):
        cleaners.get_cleaner(cleaner_method=cleaner_method)


def test_get_cleaner_keyword_only():
    with pytest.raises(TypeError):
        cleaners.get_cleaner("overlap")


# =============================================================================
# OVERLAP CLEANER
# =============================================================================


def test_overlap_cleaner():

    radius1 = np.array([30.0, 20.0, 40.0, 30.0, 20.0, 40.0, 5, 10, 2])
    centers1 = np.array(
        [
            [50.0, 50.0, 50.0],
            [60.0, 60.0, 60.0],
            [55.0, 55.0, 55.0],
            [150.0, 150.0, 150.0],
            [160.0, 160.0, 160.0],
            [155.0, 155.0, 155.0],
            [1500.0, 1500.0, 1500.0],
            [1501.0, 1501.0, 1501.0],
            [1502.0, 1502.0, 1502.0],
        ]
    )
    index = cleaners._overlap_cleaner(
        center=centers1, radius=radius1, boxsize=1510
    )
    np.testing.assert_array_equal(index, [2, 5, 7])
    np.testing.assert_array_equal(
        centers1[index],
        [
            [55.0, 55.0, 55.0],
            [155.0, 155.0, 155.0],
            [1501.0, 1501.0, 1501.0],
        ],
    )
    np.testing.assert_array_equal(radius1[index], [40.0, 40.0, 10.0])


def test_overlap_cleaner_no_overlap():
    radius2 = np.array([30.0, 30.0, 30.0])
    centers2 = np.array(
        [
            [500.0, 500.0, 500.0],
            [600.0, 600.0, 600.0],
            [700.0, 700.0, 700.0],
        ]
    )
    index2 = cleaners._overlap_cleaner(
        center=centers2, radius=radius2, boxsize=800
    )
    np.testing.assert_array_equal(index2, [0, 1, 2])


def test_overlap_cleaner_periodic_boundary():
    # Two voids close only through the periodic boundary
    centers = np.array([[2.0, 50.0, 50.0], [98.0, 50.0, 50.0]])
    radius = np.array([5.0, 3.0])
    index = cleaners._overlap_cleaner(
        center=centers, radius=radius, boxsize=100.0
    )
    np.testing.assert_array_equal(index, [0])

    # Without the periodic image they do not overlap
    index_big = cleaners._overlap_cleaner(
        center=centers, radius=radius, boxsize=1000.0
    )
    np.testing.assert_array_equal(index_big, [0, 1])


def test_overlap_cleaner_result_has_no_overlaps():
    rng = np.random.default_rng(7)
    boxsize = 100.0
    centers = rng.uniform(0, boxsize, size=(60, 3))
    radius = rng.uniform(2.0, 10.0, size=60)
    index = cleaners._overlap_cleaner(
        center=centers, radius=radius, boxsize=boxsize
    )
    assert np.all(np.diff(index) > 0)
    # The biggest void is always kept
    assert np.argmax(radius) in index
    c, r = centers[index], radius[index]
    delta = c[:, None, :] - c[None, :, :]
    delta -= boxsize * np.round(delta / boxsize)
    dist = np.linalg.norm(delta, axis=-1)
    sum_r = r[:, None] + r[None, :]
    np.fill_diagonal(dist, np.inf)
    assert np.all(dist >= sum_r)
