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

"""Tests for voidfindertk.utils.void_finder_utils."""

# =============================================================================
# IMPORTS
# =============================================================================

from unittest import mock

import numpy as np

import pytest

from voidfindertk.core.catalogue.catalogue import Box
from voidfindertk.utils import void_finder_utils as vfu

# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture
def box_and_points():
    rng = np.random.default_rng(42)
    xyz = rng.uniform(0, 100, (600, 3))
    zeros = np.zeros(len(xyz))
    box = Box(
        size=100.0,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=zeros,
        vy=zeros,
        vz=zeros,
        mass=zeros + 1,
    )
    return box, xyz


def _periodic_within(xyz, center, radius, size=100.0):
    delta = np.abs(xyz - center)
    delta = np.minimum(delta, size - delta)
    return np.flatnonzero(np.linalg.norm(delta, axis=1) <= radius)


# =============================================================================
# find_tracers_on_radius_based_void
# =============================================================================


@pytest.mark.parametrize("method", ["kdtree_point_bubble", "grispy_bubble"])
def test_find_tracers_matches_brute_force(box_and_points, method):
    box, xyz = box_and_points
    centers = np.array(
        [[50.0, 50.0, 50.0], [20.0, 70.0, 40.0], [2.0, 98.0, 50.0]]
    )
    radius = np.array([15.0, 10.0, 12.0])

    index = vfu.find_tracers_on_radius_based_void(
        void_radius=radius,
        counter_method=method,
        box=box,
        centers=centers,
    )

    assert len(index) == len(centers)
    for found, center, r in zip(index, centers, radius):
        expected = _periodic_within(xyz, center, r)
        np.testing.assert_array_equal(np.sort(found), expected)


def test_find_tracers_calls_counter(capsys):
    counter = mock.MagicMock()
    counter.get_counts.return_value.index = ["idx"]
    counter_cls = mock.MagicMock(return_value=counter)
    with mock.patch.object(
        vfu, "select_counter", return_value=counter_cls
    ) as select:
        out = vfu.find_tracers_on_radius_based_void(
            void_radius=[1.0], counter_method="m", box="box", centers="c"
        )
    select.assert_called_once_with(name="m")
    counter_cls.assert_called_once_with(tracers="box", centers="c")
    counter.get_counts.assert_called_once_with(
        max_rad=[1.0], min_image_conv=True, radial=False, filter_unique=True
    )
    assert out == ["idx"]
    assert "Searching for tracers" in capsys.readouterr().out


def test_find_tracers_unknown_counter(box_and_points):
    box, _ = box_and_points
    with pytest.raises(ValueError, match="Unknown counter"):
        vfu.find_tracers_on_radius_based_void(
            void_radius=[1.0],
            counter_method="nope",
            box=box,
            centers=np.zeros((1, 3)),
        )


# =============================================================================
# compute_density_on_spherical_voids
# =============================================================================


def test_compute_density_on_spherical_voids():
    tracers = [np.arange(10), np.arange(0), np.arange(3)]
    radius = [1.0, 2.0, 0.5]
    density = vfu.compute_density_on_spherical_voids(tracers, radius)
    volume = 4 / 3 * np.pi * np.array(radius) ** 3
    expected = np.array([10, 0, 3]) / volume - 1
    np.testing.assert_allclose(density, expected)
    assert density[1] == -1.0
    assert density.shape == (3,)


def test_compute_density_empty():
    out = vfu.compute_density_on_spherical_voids([], [])
    assert out.shape == (0,)


# =============================================================================
# group_tracers_by_label
# =============================================================================


def test_group_tracers_by_label():
    labels = np.array([0, 3, 1, 3, 0, 1, 1, 5])
    groups = vfu.group_tracers_by_label(labels, [1, 3, 5])
    assert isinstance(groups, tuple)
    np.testing.assert_array_equal(groups[0], [2, 5, 6])
    np.testing.assert_array_equal(groups[1], [1, 3])
    np.testing.assert_array_equal(groups[2], [7])


def test_group_tracers_by_label_order_and_missing():
    labels = np.array([2, 2, 1, 0])
    groups = vfu.group_tracers_by_label(labels, [2, 7, 1, 0])
    np.testing.assert_array_equal(groups[0], [0, 1])
    assert groups[1].size == 0  # unknown void id
    np.testing.assert_array_equal(groups[2], [2])
    np.testing.assert_array_equal(groups[3], [3])


def test_group_tracers_by_label_random_consistency():
    rng = np.random.default_rng(7)
    labels = rng.integers(0, 20, 1000)
    void_ids = np.arange(1, 20)
    groups = vfu.group_tracers_by_label(labels, void_ids)
    for vid, idx in zip(void_ids, groups):
        np.testing.assert_array_equal(idx, np.flatnonzero(labels == vid))
    total = sum(len(g) for g in groups)
    assert total == np.count_nonzero(labels)
