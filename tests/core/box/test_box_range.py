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

"""Tests for the coordinate range check of Box."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.catalogue.catalogue import Box

# =============================================================================
# HELPERS
# =============================================================================


def make_box(xyz, size=100.0):
    x, y, z = np.asarray(xyz, dtype=float).T
    return Box(
        size=size,
        x=x,
        y=y,
        z=z,
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )


# =============================================================================
# TESTS
# =============================================================================


def test_box_inside_range_is_valid():
    xyz = np.random.default_rng(0).uniform(0, 100.0, (500, 3))
    xyz[0] = [0.0, 0.0, 0.0]
    xyz[1] = np.nextafter(100.0, 0)
    assert len(make_box(xyz)) == 500


@pytest.mark.parametrize(
    "bad, expected",
    [
        ([100.0, 1.0, 1.0], [0.0, 1.0, 1.0]),  # on the upper face
        ([1.0, 100.03, 1.0], [1.0, 0.03, 1.0]),  # slightly beyond size
        ([1.0, 1.0, -0.2], [1.0, 1.0, 99.8]),  # negative
        ([1.0, 1.0, -1e-15], [1.0, 1.0, 0.0]),  # mod rounds to size itself
    ],
)
def test_box_outside_range_is_shifted_with_warning(bad, expected):
    xyz = np.random.default_rng(0).uniform(0, 100.0, (50, 3))
    xyz[7] = bad
    with pytest.warns(UserWarning, match=r"1 tracers outside \[0, 100.0\)"):
        box = make_box(xyz)
    np.testing.assert_allclose(box.xyz_[7], expected, atol=1e-12)
    others = np.arange(50) != 7
    np.testing.assert_array_equal(box.xyz_[others], xyz[others])
    assert np.all((box.xyz_ >= 0) & (box.xyz_ < 100.0))


def test_box_inside_range_no_warning(recwarn):
    make_box(np.random.default_rng(0).uniform(0, 100.0, (50, 3)))
    assert not [w for w in recwarn if "outside" in str(w.message)]


def test_box_with_size_from_data_is_not_checked():
    xyz = np.random.default_rng(0).uniform(-50, 150, (50, 3))
    box = make_box(xyz, size="auto")
    assert len(box) == 50
