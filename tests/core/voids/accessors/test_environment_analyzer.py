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

"""Tests for voidfindertk.core.voids.accessors.environment_analyzer."""

# =============================================================================
# IMPORTS
# =============================================================================

from unittest import mock

import numpy as np

import pytest

from voidfindertk.core.voids.accessors import env_plot
from voidfindertk.core.voids.accessors import environment_analyzer as ea
from voidfindertk.utils import format_outputs

# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture
def radius_density():
    rng = np.random.default_rng(2024)
    radius = rng.uniform(10.0, 30.0, size=200)
    density = rng.uniform(-0.5, 0.5, size=200)
    return radius, density


@pytest.fixture
def grid(radius_density):
    radius, density = radius_density
    setter = ea.GridSetter(void_radius=radius, void_mean_density=density)
    return setter.get_analysis_grid(
        void_radius_bins=np.array([10.0, 20.0, 30.0]),
        mean_density_bins=np.array([-0.5, 0.0, 0.5]),
        catalog_volume=1000.0,
    )


# =============================================================================
# HELPERS
# =============================================================================


def test_arr_filter_is_inclusive():
    arr = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    np.testing.assert_array_equal(ea._arr_filter(arr, 1.0, 3.0), [1, 2, 3])
    assert len(ea._arr_filter(arr, 5.0, 6.0)) == 0


def test_build_combinations():
    combs = ea._build_combinations([1.0, 2.0, 3.0], [0.0, 0.5])
    assert len(combs) == 2
    np.testing.assert_allclose(combs[0][0], [1.0, 2.0])
    np.testing.assert_allclose(combs[0][1], [0.0, 0.5])
    np.testing.assert_allclose(combs[1][0], [2.0, 3.0])
    combs = ea._build_combinations([1.0, 2.0, 3.0], [0.0, 0.5, 1.0])
    assert len(combs) == 4


def test_filter_based_on_density_and_radius():
    radius = np.array([1.0, 2.0, 3.0, 4.0])
    density = np.array([0.1, 0.9, 0.2, 0.3])
    idx = ea._filter_based_on_density_and_radius(
        radius_arr=radius,
        dens_arr=density,
        radius_range=(1.5, 4.0),
        density_range=(0.0, 0.5),
    )
    assert sorted(idx) == [2, 3]
    assert all(isinstance(i, int) for i in idx)


def test_find_index():
    values = np.array([0.5, 1.5, 2.5, 1.0, 3.0])
    out = ea.find_index(
        parameter_bins=np.array([0.0, 1.0, 2.0, 3.0]),
        parameter_values=values,
    )
    assert out.bin_ranges == [(0.0, 1.0), (1.0, 2.0), (2.0, 3.0)]
    np.testing.assert_array_equal(out.index[0], [0, 3])
    np.testing.assert_array_equal(out.index[1], [1, 3])
    np.testing.assert_array_equal(out.index[2], [2, 4])


def test_find_index_empty_raises():
    with pytest.raises(ValueError, match="empty profiles"):
        ea.find_index(
            parameter_bins=np.array([1.0]), parameter_values=np.ones(3)
        )


def test_mids_helpers():
    np.testing.assert_allclose(ea._mids(np.array([0.0, 2.0, 6.0])), [1, 4])
    assert ea._mids(np.array([0.0, 2.0])) == [1.0]
    arr = np.array([0.0, 2.0, 6.0, 8.0])
    assert ea._get_mids_on_index(arr, 1) == 4.0
    np.testing.assert_allclose(ea._get_mids_on_index(arr, [0, 2]), [1, 7])
    assert ea._get_mids_on_index(np.array([0.0, 2.0]), 0) == 1.0


def test_filter_index():
    index = ["a", "b", "c", "d"]
    assert ea._filter_index(index=index, item_index=[3, 1]) == ["d", "b"]


def test_index_list_array_handler():
    lst = [np.array([1])]
    assert ea.index_list_array_handler(lst) is lst
    arr = np.array([1, 2])
    assert ea.index_list_array_handler(arr)[0] is arr
    with pytest.raises(ValueError):
        ea.index_list_array_handler(3)


def test_apply_smoothing():
    rng = np.random.default_rng(3)
    matrices = rng.normal(size=(3, 8))
    np.testing.assert_allclose(ea.apply_smoothing(matrices, sigma=0), matrices)
    smoothed = ea.apply_smoothing(matrices, sigma=1.0)
    assert smoothed.shape == (3, 8)
    assert smoothed.std() < matrices.std()


# =============================================================================
# GRID SETTER
# =============================================================================


def test_grid_setter_properties(radius_density):
    radius, density = radius_density
    setter = ea.GridSetter(void_radius=radius, void_mean_density=density)
    assert setter.void_radius is radius
    assert setter.void_mean_density is density
    assert repr(setter).startswith("<GridSetter")


def test_grid_setter_int_bins(radius_density):
    radius, density = radius_density
    setter = ea.GridSetter(void_radius=radius, void_mean_density=density)
    rbins = setter._void_radius_bins(4)
    np.testing.assert_allclose(
        rbins, np.linspace(radius.min(), radius.max(), 4)
    )
    dbins = setter._void_mean_density_bins(3)
    np.testing.assert_allclose(
        dbins, np.linspace(density.min(), density.max(), 3)
    )
    explicit = [1.0, 2.0]
    assert setter._void_radius_bins(explicit) is explicit
    assert setter._void_mean_density_bins(explicit) is explicit
    with pytest.raises(ValueError):
        setter._void_radius_bins(2.5)
    with pytest.raises(ValueError):
        setter._void_mean_density_bins(None)


def test_get_analysis_grid(grid, radius_density):
    radius, density = radius_density
    assert isinstance(grid, ea.RadiusDensityGrid)
    assert grid.void_radius_references == ["(10.0, 20.0)", "(20.0, 30.0)"]
    assert grid.mean_density_references == ["(-0.5, 0.0)", "(0.0, 0.5)"]
    np.testing.assert_array_equal(
        grid.void_radius_index[0], np.where(radius <= 20.0)[0]
    )
    np.testing.assert_array_equal(
        grid.mean_density_index[1], np.where(density >= 0.0)[0]
    )
    np.testing.assert_allclose(grid.void_radius_bins, [10.0, 20.0, 30.0])
    np.testing.assert_allclose(grid.mean_density_bins, [-0.5, 0.0, 0.5])
    assert grid.void_radius is radius
    assert grid.void_mean_density is density
    assert isinstance(grid.plot, env_plot.RadiusDensityGridPlotter)
    assert repr(grid).startswith("<RadiusDensityGrid")


def test_get_analysis_grid_reference_precision():
    radius = np.array([1.0, 2.0, 3.0])
    density = np.array([0.101, 0.105, 0.115])
    setter = ea.GridSetter(void_radius=radius, void_mean_density=density)
    grid = setter.get_analysis_grid(
        void_radius_bins=2,
        mean_density_bins=np.array([0.10, 0.11, 0.12]),
        catalog_volume=1.0,
    )
    # One decimal would give (0.1, 0.1): two decimals are needed
    assert grid.mean_density_references == ["(0.1, 0.11)", "(0.11, 0.12)"]
    assert grid.void_radius_references == ["(1.0, 3.0)"]


def test_grid_interface():
    radius = np.array([10.0, 12.0, 20.0, 25.0])
    density = np.array([-0.3, -0.1, 0.1, 0.4])
    vdp = mock.Mock()
    vdp.set_mean_density.return_value = density
    grid = ea.grid_interface(
        void_radius_bins=np.array([10.0, 15.0, 25.0]),
        mean_density_bins=3,
        catalog_volume=8.0,
        vdp=vdp,
        void_radius=radius,
        mean_dens_void_radius_range=[1, 2],
        mean_dens_n_examination_bins=5,
        profile_type="differential",
    )
    vdp.set_mean_density.assert_called_once_with(
        n_examination_bins=5, rv_range=[1, 2], profile_type="differential"
    )
    np.testing.assert_array_equal(grid.void_radius_index[0], [0, 1])
    np.testing.assert_array_equal(grid.void_radius_index[1], [2, 3])
    np.testing.assert_allclose(grid.mean_density_bins, [-0.3, 0.05, 0.4])
    assert grid._catalog_volume == 8.0


# =============================================================================
# RADIUS DENSITY GRID
# =============================================================================


def test_get_index(grid, radius_density):
    radius, density = radius_density
    out = grid.get_index(
        radius_bins=[10.0, 20.0, 30.0],
        delta_bins=[-0.5, 0.0, 0.5],
        n_min_elements=1,
    )
    assert len(out) == 4
    first = (radius <= 20.0) & (density <= 0.0)
    assert sorted(out[0]) == list(np.where(first)[0])
    assert sum(map(len, out)) >= len(radius)


def test_get_index_min_elements(grid):
    out = grid.get_index(
        radius_bins=[10.0, 10.5, 30.0],
        delta_bins=[-0.5, 0.5],
        n_min_elements=20,
    )
    # The thin [10, 10.5] radius bin has few voids and is dropped
    assert len(out) == 1
    assert len(out[0]) >= 20


@pytest.mark.filterwarnings("ignore:divide by zero")
def test_env_map():
    radius = np.array([1.5, 1.5, 5.0, 9.0])
    density = np.array([-0.5, -0.5, 0.5, 0.5])
    rbins = np.array([1.0, 3.0, 10.0])
    dbins = np.array([-1.0, 0.0, 1.0])
    grid = ea.GridSetter(
        void_radius=radius, void_mean_density=density
    ).get_analysis_grid(
        void_radius_bins=rbins, mean_density_bins=dbins, catalog_volume=10.0
    )
    out = grid.env_map()
    dlog = np.diff(np.log10(rbins))
    expected = np.array(
        [
            [2 / (10.0 * dlog[0] * 1.0), np.nan],
            [np.nan, 2 / (10.0 * dlog[1] * 1.0)],
        ]
    )
    np.testing.assert_allclose(out.env_map, np.log10(expected))
    np.testing.assert_allclose(out.rad_bins, rbins)
    np.testing.assert_allclose(out.dens_bins, dbins)


@pytest.mark.xfail(
    reason=(
        "RadiusDensityGrid fields use attrs.define() instead of "
        "attrs.field(), so they get a bogus default and are not mandatory"
    ),
    strict=True,
)
def test_radius_density_grid_fields_are_mandatory():
    with pytest.raises(TypeError):
        ea.RadiusDensityGrid()


# =============================================================================
# GRID PROFILE
# =============================================================================


def test_grid_profile_get_profiles(grid):
    rng = np.random.default_rng(8)
    single = rng.normal(size=(200, 6))
    bins = np.linspace(0, 3, 7)
    gp = ea.GridProfile(grid=grid, bins=bins, profile=single)
    assert gp.grid is grid
    assert gp.bins is bins
    assert isinstance(gp.plot, env_plot.GridProfilePlotter)

    index = [np.array([0, 1, 2]), np.array([10, 20])]
    params = format_outputs.Namespace(
        index=index,
        radius_mids=np.array([15.0, 25.0]),
        mean_density_mids=np.array([-0.25, 0.25]),
    )
    out = gp._get_profiles(single_profiles=single, params=params, sigma=0)
    expected = np.array([single[idx].mean(axis=0) for idx in index])
    np.testing.assert_allclose(out.profiles, expected)
    assert out.radial_bins is bins
    np.testing.assert_allclose(out.grid_radius_mids, [15.0, 25.0])
    np.testing.assert_allclose(out.grid_mean_dens_mids, [-0.25, 0.25])

    # Single ndarray index is wrapped in a list
    params.index = np.array([3, 4])
    out = gp._get_profiles(single_profiles=single, params=params, sigma=0)
    np.testing.assert_allclose(out.profiles, [single[[3, 4]].mean(axis=0)])


@pytest.mark.xfail(
    reason=(
        "GridProfile.profile calls RadiusDensityGrid.get_index with "
        "radius_range/delta_range keywords, but it expects "
        "radius_bins/delta_bins and returns a list without mids"
    ),
    strict=True,
)
def test_grid_profile_profile(grid):
    single = np.ones((200, 4))
    gp = ea.GridProfile(grid=grid, bins=np.linspace(0, 2, 5), profile=single)
    out = gp.profile(
        mean_density_range=[-0.5, 0.0, 0.5],
        void_radius_range=[10.0, 20.0, 30.0],
        n_min_elements=1,
    )
    np.testing.assert_allclose(out.profiles, 1.0)
