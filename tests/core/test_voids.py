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

"""Tests for the voidfindertk.core."""

# =============================================================================
# IMPORTS
# =============================================================================

import os
import tempfile

import numpy as np

import pytest


from voidfindertk.core import Voids
from voidfindertk.datasets import spherical_cloud


# =============================================================================
# TESTS
# =============================================================================


# @pytest.mark.parametrize("cleaner_method", ["overlap", "cbl"])
@pytest.mark.parametrize("cleaner_method", ["overlap"])
@pytest.mark.parametrize("radius_method", ["density", "extra", "volume"])
def test_find_radius_and_clean(
    cleaner_method,
    radius_method,
    build_box_with_eq_voids,
    find_bubble_neighbors,
):

    rad = 30.0
    cloud = spherical_cloud.build_cloud()
    box, threshold, centers, cloud_with_voids = build_box_with_eq_voids(
        cloud=cloud, rad=rad
    )

    dist, idx = find_bubble_neighbors(
        box=box,
        cloud_with_voids=cloud_with_voids,
        centers=centers,
        rad=rad * np.ones(len(centers)),
    )

    vds = Voids(
        method="VoidFinderMethod",
        box=box,
        tracers_in_voids_=tuple(idx),
        centers_=centers,
        extra_={
            "radius": rad * np.ones(len(centers)),
            "volume": (4 / 3) * np.pi * (rad * np.ones(len(centers))) ** 3,
        },
    )

    with tempfile.TemporaryDirectory() as tempdir:

        vds.find_radius_and_clean(
            cleaner_method=cleaner_method,
            radius_method=radius_method,
            temporal_dir_path=os.path.abspath(tempdir),
        )


def test_voids_create_new_instance(
    build_box_with_eq_voids, find_bubble_neighbors
):
    rad = 30.0
    cloud = spherical_cloud.build_cloud()
    box, threshold, centers, cloud_with_voids = build_box_with_eq_voids(
        cloud=cloud, rad=rad
    )

    dist, idx = find_bubble_neighbors(
        box=box,
        cloud_with_voids=cloud_with_voids,
        centers=centers,
        rad=rad * np.ones(len(centers)),
    )

    vds = Voids(
        method="VoidFinderMethod",
        box=box,
        tracers_in_voids_=tuple(idx),
        centers_=centers,
        extra_={"radius": rad * np.ones(len(centers))},
    )
    parameters = {
        "method": "VoidFinderMethod",
        "box": box,
        "tracers_in_voids_": tuple(idx),
        "centers_": centers,
        "extra_": {"radius": rad * np.ones(len(centers))},
    }
    vds._create_new_instance(parameters=parameters)


@pytest.mark.parametrize("max_rad", [10, 30, 60, 70])
@pytest.mark.parametrize("delta_r", [1, 5, 10, 20])
@pytest.mark.parametrize("n_jobs", [1, 4, 8])
def test_void_galaxy_corr(max_rad, delta_r, n_jobs, generic_void_builder):
    vds = generic_void_builder(rad=30.0)
    vds.void_galaxy_corr(max_rad=max_rad, delta_r=delta_r, n_jobs=n_jobs)


@pytest.mark.parametrize("wrong_n_jobs", [-11, 12.1, 0])
def test_void_galaxy_corr_wrong_n_jobs(wrong_n_jobs, generic_void_builder):
    vds = generic_void_builder(rad=30.0)
    with pytest.raises(ValueError, match="Invalid n_jobs value"):
        vds.void_galaxy_corr(max_rad=40, delta_r=5, n_jobs=wrong_n_jobs)


@pytest.mark.parametrize("wrong_rad_search", [-1, 0])
def test_void_galaxy_corr_wrong_max_rad(
    wrong_rad_search, generic_void_builder
):
    vds = generic_void_builder(rad=30.0)
    with pytest.raises(ValueError, match="Invalid max_rad value"):
        vds.void_galaxy_corr(max_rad=wrong_rad_search, delta_r=5, n_jobs=2)


@pytest.mark.parametrize("wrong_delta", [-1, 0])
def test_void_galaxy_corr_wrong_delta_r(wrong_delta, generic_void_builder):
    vds = generic_void_builder(rad=30.0)
    with pytest.raises(ValueError, match="Invalid delta_r value"):
        vds.void_galaxy_corr(max_rad=40, delta_r=wrong_delta, n_jobs=2)


def test_find_centers(build_box_with_eq_voids, find_bubble_neighbors):
    rad = 30.0
    cloud = spherical_cloud.build_cloud()
    box, threshold, centers, cloud_with_voids = build_box_with_eq_voids(
        cloud=cloud, rad=rad
    )

    dist, idx = find_bubble_neighbors(
        box=box,
        cloud_with_voids=cloud_with_voids,
        centers=centers,
        rad=rad * np.ones(len(centers)),
    )

    vds = Voids(
        method="VoidFinderMethod",
        box=box,
        tracers_in_voids_=tuple(idx),
        centers_=centers,
        extra_={"radius": rad * np.ones(len(centers))},
    )

    vds.find_centers()


def test_voids_chain_methods(build_box_with_eq_voids, find_bubble_neighbors):
    rad = 30.0
    cloud = spherical_cloud.build_cloud()
    box, threshold, centers, cloud_with_voids = build_box_with_eq_voids(
        cloud=cloud, rad=rad
    )

    dist, idx = find_bubble_neighbors(
        box=box,
        cloud_with_voids=cloud_with_voids,
        centers=centers,
        rad=rad * np.ones(len(centers)),
    )

    vds = Voids(
        method="VoidFinderMethod",
        box=box,
        tracers_in_voids_=tuple(idx),
        centers_=centers,
        extra_={"radius": rad * np.ones(len(centers))},
    )

    vds.find_centers()
    vds3 = vds.find_radius_and_clean(eventual_parameter="param")
    vds3.find_radius_and_clean(rad_min_max=[0.0, 20.0])
    # This should work for any eventual parameter a radius finder and cleaner
    # could have.
    vds3.void_galaxy_corr()
    vds3.void_size_function(radius=vds3.extra_.radius)


def test_void_of(
    build_box_with_eq_voids,
    find_bubble_neighbors,
):
    rad = 30.0
    cloud = spherical_cloud.build_cloud()
    box, threshold, centers, cloud_with_voids = build_box_with_eq_voids(
        cloud=cloud, rad=rad
    )

    dist, idx = find_bubble_neighbors(
        box=box,
        cloud_with_voids=cloud_with_voids,
        centers=centers,
        rad=rad * np.ones(len(centers)),
    )

    # Build void
    vds = Voids(
        method="VoidFinderMethod",
        box=box,
        tracers_in_voids_=tuple(idx),
        centers_=centers,
        extra_={},
    )

    # Get the first tracer index within a void
    idx_first_element = np.array([i[0] for i in idx])

    # Sort randomply
    rng = np.random.default_rng(seed=42)

    idx_first_element_shuffled = rng.permutation(len(idx_first_element))

    # Take the first tracer in void and ask to which void belongs to.
    void_index = np.array(
        [vds.void_of(i) for i in idx_first_element[idx_first_element_shuffled]]
    )
    assert np.all(idx_first_element_shuffled == void_index.ravel())


def test_filter_by_index(build_box_with_eq_voids, find_bubble_neighbors):
    # Build void
    rad = 30.0
    cloud = spherical_cloud.build_cloud()
    box, threshold, centers, cloud_with_voids = build_box_with_eq_voids(
        cloud=cloud, rad=rad
    )

    dist, idx = find_bubble_neighbors(
        box=box,
        cloud_with_voids=cloud_with_voids,
        centers=centers,
        rad=rad * np.ones(len(centers)),
    )

    # Build void
    vds = Voids(
        method="VoidFinderMethod",
        box=box,
        tracers_in_voids_=tuple(idx),
        centers_=centers,
        extra_={},
    )

    vds2 = Voids(
        method="VoidFinderMethod",
        box=box,
        tracers_in_voids_=tuple(idx),
        centers_=centers,
        extra_={
            "radius": rad * np.ones(len(centers)),
            "volume": (4 / 3) * np.pi * (rad * np.ones(len(centers))) ** 3,
        },
    )

    # Get some integer values
    idx = np.arange(0, 15, 4)

    vds3 = vds.filter_by_index(idx)
    vds4 = vds2.filter_by_index(idx)

    assert np.all(vds.centers_[idx] == vds3.centers_)
    assert np.all(vds2.centers_[idx] == vds4.centers_)
    assert np.all(vds2.extra_.radius[idx] == vds4.extra_.radius)
    assert np.all(
        np.array(vds.tracers).ravel() == np.array(vds2.tracers).ravel()
    )
