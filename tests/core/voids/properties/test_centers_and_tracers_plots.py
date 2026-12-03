#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.
# =============================================================================
# =============================================================================
# DOCS
# =============================================================================

"""Tests for the Centers property and the slab plots of centers and
tracers."""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.core.voids.periodic import VoidsSingle
from voidfindertk.core.voids.properties import (
    Centers,
    GlobalProperties,
    Tracers,
)
from voidfindertk.core.voids.properties.tracers.plots import (
    slab_tracers,
)
from voidfindertk.utils.plot_utils import slab_frame

# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture
def voids():
    """Three voids: two in the slab (100, 110), one outside."""
    xyz = np.array(
        [
            [10.0, 10.0, 105.0],  # 0: void 0, in slab
            [12.0, 10.0, 130.0],  # 1: void 0, out of slab
            [50.0, 50.0, 101.0],  # 2: void 1, in slab
            [80.0, 80.0, 102.0],  # 3: void 2 (center out of slab), in slab
            [1.0, 1.0, 1.0],  # 4: not a void tracer
        ]
    )
    box = Box(
        size=200.0,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )
    props = GlobalProperties()
    props.tracers = Tracers(
        tracers=[
            np.array([0, 1]),
            np.array([2]),
            np.array([3]),
        ]
    )
    centers = [[10.0, 10.0, 104.0], [50.0, 50.0, 109.0], [80.0, 80.0, 60.0]]
    return VoidsSingle(
        method="t", box=box, centers_=centers, properties_=props
    )


# =============================================================================
# CENTERS
# =============================================================================


def test_voids_hold_centers_as_a_vector_property(voids):
    assert isinstance(voids.centers_, Centers)
    np.testing.assert_array_equal(voids.centers_[:, 2], [104, 109, 60])
    np.testing.assert_array_equal(voids.centers_.project("z"), [104, 109, 60])
    filtered = voids.filter_by_index(np.array([2, 0]))
    assert isinstance(filtered.centers_, Centers)
    np.testing.assert_array_equal(filtered.centers_[:, 2], [60, 104])


def test_centers_reject_other_shapes():
    with pytest.raises(ValueError, match="shape"):
        Centers(centers=np.zeros(3))


def test_centers_plot_slice(voids):
    fig, ax = plt.subplots()
    out = voids.plot.centers.slice(100, 110, ax=ax)
    assert out is ax
    (points,) = ax.collections
    np.testing.assert_array_equal(points.get_offsets(), [[10, 10], [50, 50]])
    plt.close(fig)


# =============================================================================
# TRACERS
# =============================================================================


def test_slab_tracers(voids):
    xy = slab_tracers(
        voids.properties_.tracers,
        voids.centers_,
        voids.box.xyz_,
        100,
        110,
        slab_frame("z"),
    )
    # void 0: tracer 0 (tracer 1 is out of the slab); void 1: tracer 2;
    # void 2 is left out (center out of the slab) although tracer 3 is in it
    np.testing.assert_array_equal(xy, [[10, 10], [50, 50]])


def test_tracers_plot_slice(voids):
    fig, ax = plt.subplots()
    out = voids.plot.tracers.slice(100, 110, ax=ax, color="tab:blue")
    assert out is ax
    (points,) = ax.collections
    assert len(points.get_offsets()) == 2
    plt.close(fig)
