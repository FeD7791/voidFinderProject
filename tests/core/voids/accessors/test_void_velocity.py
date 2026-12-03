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

"""Tests for voidfindertk.core.voids.accessors.void_velocity."""

# =============================================================================
# IMPORTS
# =============================================================================

from types import SimpleNamespace

import numpy as np

import pytest

from voidfindertk.core.voids.accessors import void_velocity
from voidfindertk.core.voids.counters.counter_abc import CountsWrapper

# =============================================================================
# FIXTURES
# =============================================================================

_INDEX = [np.array([0, 1, 2, 3]), np.array([4, 5, 6])]


@pytest.fixture
def setup():
    rng = np.random.default_rng(17)
    v_xyz = rng.normal(0.0, 100.0, size=(8, 3))
    # Void centric positions, with known distances
    xyz = [
        np.array(
            [
                [0.5, 0.0, 0.0],
                [0.0, 2.0, 0.0],
                [0.0, 0.0, -2.5],
                [3.5, 0.0, 0.0],
            ]
        ),
        np.array([[1.0, 1.0, 0.0], [0.0, 3.0, 4.0], [-6.0, 0.0, 8.0]]),
    ]
    dist = [np.linalg.norm(x, axis=1) for x in xyz]
    counts = CountsWrapper(xyz=xyz, dist=dist, index=_INDEX)
    box = SimpleNamespace(v_xyz_=v_xyz)
    radius = np.array([2.0, 5.0])
    vel = void_velocity.VoidVelocity(box=box, counts=counts, radius=radius)
    return SimpleNamespace(
        vel=vel, v_xyz=v_xyz, xyz=xyz, counts=counts, radius=radius, box=box
    )


# =============================================================================
# TESTS
# =============================================================================


def test_fast_concat():
    flat, ids = void_velocity._fast_concat(index=_INDEX)
    np.testing.assert_array_equal(flat, np.arange(7))
    np.testing.assert_array_equal(ids, [0, 0, 0, 0, 1, 1, 1])
    flat, ids = void_velocity._fast_concat(
        index=[np.array([9, 3]), np.array([], dtype=int), np.array([1])]
    )
    np.testing.assert_array_equal(flat, [9, 3, 1])
    np.testing.assert_array_equal(ids, [0, 0, 2])


def test_post_init_and_properties(setup):
    vel = setup.vel
    assert vel.box is setup.box
    assert vel.counts is setup.counts
    assert vel.radius is setup.radius
    np.testing.assert_array_equal(vel._n_tracers_voids, [4, 3])
    np.testing.assert_array_equal(vel._void_tracers_cnt_index, np.arange(7))
    np.testing.assert_array_equal(
        vel._void_tracers_rep_index, [0, 0, 0, 0, 1, 1, 1]
    )
    assert repr(vel).startswith("<VoidVelocity")


def test_validators(setup):
    with pytest.raises(TypeError):
        void_velocity.VoidVelocity(
            box=setup.box, counts="counts", radius=setup.radius
        )
    with pytest.raises(TypeError):
        void_velocity.VoidVelocity(
            box=setup.box, counts=setup.counts, radius=[2.0, 5.0]
        )


def test_split_vector(setup):
    parts = setup.vel._split_vector(np.arange(7))
    assert [len(p) for p in parts] == [4, 3]
    np.testing.assert_array_equal(parts[1], [4, 5, 6])


def test_mean_velocity_scaled_by_radius(setup):
    # range (0.5, 1.5) * R -> void 0: (1, 3] ; void 1: (2.5, 7.5]
    vmean = void_velocity._mean_velocity(
        box=setup.box,
        counts=setup.counts,
        range=(0.5, 1.5),
        radius=setup.radius,
        rv=False,
    )
    v = setup.v_xyz
    np.testing.assert_allclose(vmean[0], v[[1, 2]].mean(axis=0))
    np.testing.assert_allclose(vmean[1], v[[5]].mean(axis=0))


def test_mean_velocity_rv(setup):
    # rv=True: range used as given -> (0.6, 3.0]
    vmean = void_velocity._mean_velocity(
        box=setup.box,
        counts=setup.counts,
        range=(0.6, 3.0),
        radius=setup.radius,
        rv=True,
    )
    v = setup.v_xyz
    np.testing.assert_allclose(vmean[0], v[[1, 2]].mean(axis=0))
    np.testing.assert_allclose(vmean[1], v[[4]].mean(axis=0))


@pytest.mark.filterwarnings("ignore:Mean of empty slice")
def test_velocity_mean_warns_on_nan(setup):
    with pytest.warns(UserWarning, match="nan values"):
        with np.errstate(invalid="ignore"):
            vmean = setup.vel.velocity_mean(
                void_radius_range=(10.0, 20.0), rv=False
            )
    assert vmean.shape == (2, 3)
    assert np.all(np.isnan(vmean))


def test_obs_frame_velocity(setup):
    obs = setup.vel.obs_frame_velocity
    assert len(obs) == 2
    for arr, idx in zip(obs, _INDEX):
        np.testing.assert_allclose(arr, setup.v_xyz[idx])


def test_obs_frame_radial_velocity(setup):
    rad = setup.vel.obs_frame_radial_velocity
    for r, x, idx in zip(rad, setup.xyz, _INDEX):
        unit = x / np.linalg.norm(x, axis=1)[:, None]
        expected = np.sum(setup.v_xyz[idx] * unit, axis=1)
        np.testing.assert_allclose(r, expected)


def test_void_frame_velocity(setup):
    v_mean = np.array([[1.0, 2.0, 3.0], [-1.0, 0.0, 10.0]])
    vf = setup.vel.void_frame_velocity(v_mean=v_mean)
    np.testing.assert_allclose(vf[0], setup.v_xyz[_INDEX[0]] - v_mean[0])
    np.testing.assert_allclose(vf[1], setup.v_xyz[_INDEX[1]] - v_mean[1])


def test_void_frame_velocity_wrong_size(setup):
    with pytest.raises(ValueError, match="same size as n_voids"):
        setup.vel.void_frame_velocity(v_mean=np.zeros((3, 3)))


def test_void_frame_radial_velocity(setup):
    # Pure radial outflow of 7 km/s in the void frame
    vf = [7.0 * x / np.linalg.norm(x, axis=1)[:, None] for x in setup.xyz]
    rad = setup.vel.void_frame_radial_velocity(vf_v_xyz=vf)
    for r in rad:
        np.testing.assert_allclose(r, 7.0)


def test_pipeline(setup):
    out = setup.vel.pipeline(void_radius_range=(0.5, 1.5), rv=False)
    assert set(out.to_dict) == {
        "obs_v_xyz",
        "obs_rad_v",
        "vf_v_xyz",
        "vf_rad_v",
        "v_mean",
    }
    assert out.v_mean.shape == (2, 3)
    for name in ("obs_v_xyz", "obs_rad_v", "vf_v_xyz", "vf_rad_v"):
        assert [len(a) for a in getattr(out, name)] == [4, 3]
    np.testing.assert_allclose(
        np.vstack(out.vf_v_xyz) + np.repeat(out.v_mean, [4, 3], axis=0),
        np.vstack(out.obs_v_xyz),
    )
    # Radial velocity of the void-frame equals obs minus the mean projection
    for i, x in enumerate(setup.xyz):
        unit = x / np.linalg.norm(x, axis=1)[:, None]
        np.testing.assert_allclose(
            out.vf_rad_v[i], out.obs_rad_v[i] - unit @ out.v_mean[i]
        )
