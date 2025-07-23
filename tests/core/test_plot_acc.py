#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================

"""Test for voidfindertk.plot_acc."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core import plot_acc
from voidfindertk.core import voids
from voidfindertk.datasets import spherical_cloud

rng = np.random.default_rng(seed=50)


def test_hist2d(mkbox):
    box = mkbox(seed=42, size=1000)
    plotter = plot_acc.BoxPlotter(box)

    ax = plotter.hist2d("x", "y")

    # Assert that the plot was created and labels are set correctly
    assert ax.get_xlabel() == f"x ({box.x.unit})"
    assert ax.get_ylabel() == f"y ({box.y.unit})"


def test_invalid_kind(mkbox):
    box = mkbox(seed=42, size=1000)
    plotter = plot_acc.BoxPlotter(box)

    # Test that a ValueError is raised for an invalid kind
    with pytest.raises(ValueError):
        plotter(kind="_private_method")


@pytest.mark.parametrize("bins", [10, np.arange(5, 50, 1)])
def test_void_size_function(generic_void_builder, bins):

    radius = rng.normal(loc=30, scale=15, size=(1000, 1))
    voids = generic_void_builder(rad=30)

    # Change radius for a meaningfull calculation
    voids.extra_.radius = radius
    ax = voids.plot.void_size_function(bins=bins)
    unit = voids.box.x.unit

    assert ax.get_xlabel() == rf"$log_{10}(R{unit})$"
    assert ax.get_ylabel() == r"$\frac{1}{V} \frac{dN_v}{dlnR_v}$"


def test_invalid_kind_void(build_box_with_eq_voids, find_bubble_neighbors):
    rad = 30
    cloud = spherical_cloud.build_cloud(n_points=100**3)
    box, threshold, centers, cloud_with_voids = build_box_with_eq_voids(
        cloud=cloud, rad=rad
    )
    tracers_dist, tracers_ind = find_bubble_neighbors(
        box=box, cloud_with_voids=cloud_with_voids, centers=centers, rad=rad
    )
    v = voids.Voids(
        method="generic_method",
        box=box,
        tracers_in_voids_=tracers_ind,
        centers_=centers,
        extra_={"extra": ["extra_elements"]},
    )

    plotter = plot_acc.VoidPlotter(v)

    # Test that a ValueError is raised for an invalid kind
    with pytest.raises(ValueError):
        plotter(kind="_private_method")
