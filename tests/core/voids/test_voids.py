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
import pathlib
import pickle
import tempfile

import numpy as np

import pytest


from voidfindertk.core import Voids
from voidfindertk.datasets import spherical_cloud


# =============================================================================
# TESTS
# =============================================================================


@pytest.mark.parametrize("param", ["radius", "volume"])
def test_filter_by(generic_void_builder, param):

    dummy_void_ = generic_void_builder(rad=30.0)

    values = np.arange(0, 1000, 1)

    extra = {"radius": values, "volume": values}

    voids = Voids(
        method="dummy_void",
        box=dummy_void_.box,
        tracers_in_voids_=dummy_void_.tracers,
        centers_=dummy_void_.centers,
        extra_=extra,
    )

    idx = voids.filter_by(param, min_=0, max_=20)
    voids_ = voids.filter_by_index(index=idx)

    assert np.all(
        voids_.extra_[param]
        == np.where((extra[param] >= 0) & (extra[param] <= 20))
    )


def test_to_pickle(generic_void_builder):
    void = generic_void_builder(rad=30.0)
    with tempfile.TemporaryDirectory() as tempdir:
        path = pathlib.Path(tempdir) / "void.pkl"
        void.to_pickle(path)

        with open(path, "rb") as f:
            void_loaded = pickle.load(f)
        assert dir(void) == dir(void_loaded)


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


def test_void_galaxy_corr(generic_void_builder):
    rad = 30
    mu_bins = 10
    s_bins = 9
    sigma_bins = 7
    pi_bins = 8
    voids = generic_void_builder(rad=rad)
    vgcf = voids.void_galaxy_corr(
        mu_bins=mu_bins,
        s_bins=s_bins,
        sigma_bins=sigma_bins,
        pi_bins=pi_bins,
        max_rad=rad + 10,
    )
    xi_sigma_pi = vgcf.xi_sigma_pi_
    xi_mu_s = vgcf.xi_mu_s_
    assert xi_sigma_pi[0].shape == (7, 8)
    assert xi_mu_s[0].shape == (10, 9)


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
    mu_bins = 10
    s_bins = 9
    sigma_bins = 7
    pi_bins = 8
    vds3.void_galaxy_corr(
        max_rad=rad + 10,
        mu_bins=mu_bins,
        s_bins=s_bins,
        sigma_bins=sigma_bins,
        pi_bins=pi_bins,
    )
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
