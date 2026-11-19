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
        size=size, x=x, y=y, z=z, vx=None, vy=None, vz=None, mass=None,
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
    "bad",
    [
        [100.0, 1.0, 1.0],     # on the upper face: same point as 0
        [1.0, 100.03, 1.0],    # slightly beyond the declared size
        [1.0, 1.0, -1e-9],     # slightly negative
    ],
)
def test_box_outside_range_raises(bad):
    xyz = np.random.default_rng(0).uniform(0, 100.0, (50, 3))
    xyz[7] = bad
    with pytest.raises(ValueError, match=r"outside \[0, 100.0\)"):
        make_box(xyz)


def test_box_with_size_from_data_is_not_checked():
    xyz = np.random.default_rng(0).uniform(-50, 150, (50, 3))
    box = make_box(xyz, size="auto")
    assert len(box) == 50
