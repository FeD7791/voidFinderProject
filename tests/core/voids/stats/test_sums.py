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

"""Tests for voidfindertk.core.voids.stats._sums."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

import pytest

from voidfindertk.core.binning import BinArray, BinsScheeme
from voidfindertk.core.voids.stats import _sums
from voidfindertk.core.voids.stats._sums import VoidSums
from voidfindertk.utils.format_outputs import Namespace

# =============================================================================
# HELPERS
# =============================================================================

_RADIAL = np.array([0.0, 1.0, 2.0, 3.0])


def _counts():
    """Two voids: 3 tracers around the first, 2 around the second."""
    xyz = [
        np.array([[0.5, 0.0, 0.0], [0.0, 1.5, 0.0], [0.0, 0.0, 2.5]]),
        np.array([[-1.5, 0.0, 0.0], [0.0, 0.0, -0.5]]),
    ]
    dist = [np.linalg.norm(a, axis=1) for a in xyz]
    mu = [np.array([0.0, 0.0, 1.0]), np.array([0.0, -1.0])]
    return Namespace(
        xyz=xyz,
        dist=dist,
        index=[np.array([0, 1, 2]), np.array([3, 4])],
        mu=mu,
        s=dist,
        sigma=[np.array([0.5, 1.5, 0.0]), np.array([1.5, 0.0])],
        pi=[np.array([0.0, 0.0, 2.5]), np.array([0.0, 0.5])],
    )


def _voids(void_v, with_velocities=True):
    v = np.arange(15, dtype=float).reshape(5, 3)
    box = Namespace(
        vx=v[:, 0] if with_velocities else None,
        vy=v[:, 1] if with_velocities else None,
        vz=v[:, 2] if with_velocities else None,
        v_xyz_=v,
    )
    return Namespace(box=box, properties_=Namespace(velocity=void_v))


def _bins(**kw):
    return BinsScheeme(**kw)


# =============================================================================
# HISTOGRAM HELPERS
# =============================================================================


def test_void_ids():
    np.testing.assert_array_equal(_sums._void_ids(_counts()), [0, 0, 0, 1, 1])


def test_void_ids_with_empty_void():
    counts = Namespace(dist=[np.array([]), np.array([1.0, 2.0])])
    np.testing.assert_array_equal(_sums._void_ids(counts), [1, 1])


def test_bin_index_rules():
    edges = [0.0, 1.0, 2.0]
    values = np.array([-0.1, 0.0, 0.5, 1.0, 1.99, 2.0, 2.1])
    np.testing.assert_array_equal(
        _sums._bin_index(values, edges), [-1, 0, 0, 1, 1, 1, -1]
    )


def test_bin_index_matches_np_histogram():
    rng = np.random.default_rng(3)
    values = rng.uniform(-1, 11, 500)
    edges = np.linspace(0, 10, 7)
    idx = _sums._bin_index(values, edges)
    expected, _ = np.histogram(values, edges)
    np.testing.assert_array_equal(
        np.bincount(idx[idx >= 0], minlength=6), expected
    )


def test_per_void_hist_counts_and_weights():
    void_ids = np.array([0, 0, 1, 1, 1])
    values = np.array([0.5, 1.5, 0.5, 0.7, 5.0])
    edges = np.array([0.0, 1.0, 2.0])
    out = _sums._per_void_hist(void_ids, 3, values, edges)
    np.testing.assert_array_equal(out, [[1, 1], [2, 0], [0, 0]])
    assert out.dtype == float
    w = np.array([1.0, 2.0, 3.0, 4.0, 100.0])
    out_w = _sums._per_void_hist(void_ids, 3, values, edges, w)
    np.testing.assert_array_equal(out_w, [[1, 2], [7, 0], [0, 0]])


def test_per_void_hist2d():
    void_ids = np.array([0, 1, 1])
    x = np.array([0.5, 1.5, 3.0])
    y = np.array([0.1, 0.9, 0.5])
    out = _sums._per_void_hist2d(
        void_ids, 2, x, y, np.array([0.0, 1.0, 2.0]), np.array([0.0, 0.5, 1.0])
    )
    assert out.shape == (2, 2, 2)
    expected = np.zeros((2, 2, 2))
    expected[0, 0, 0] = 1
    expected[1, 1, 1] = 1  # the third tracer is outside in x
    np.testing.assert_array_equal(out, expected)


def test_flat_concatenates_and_replaces_nan():
    out = _sums._flat([np.array([1, np.nan]), np.array([3.0])])
    np.testing.assert_array_equal(out, [1.0, 0.0, 3.0])
    assert out.dtype == np.float64


def test_has_velocities():
    assert _sums._has_velocities(Namespace(vx=1, vy=2, vz=3))
    assert not _sums._has_velocities(Namespace(vx=1, vy=None, vz=3))


# =============================================================================
# VELOCITY HELPERS
# =============================================================================


def test_radial_unit_vectors():
    r_hat = _sums._radial_unit_vectors(_counts())
    assert r_hat.shape == (5, 3)
    np.testing.assert_allclose(np.linalg.norm(r_hat, axis=1), 1.0)
    np.testing.assert_allclose(r_hat[0], [1, 0, 0])
    np.testing.assert_allclose(r_hat[3], [-1, 0, 0])


def test_velocity_weights():
    v = np.array([[1.0, 2.0, 3.0], [-1.0, 0.0, 2.0]])
    r_hat = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    w = _sums._velocity_weights(v, r_hat)
    assert set(w) == {
        "sum_vx",
        "sum_vy",
        "sum_vz",
        "sum_vx_2",
        "sum_vy_2",
        "sum_vz_2",
        "sum_rad_v",
    }
    np.testing.assert_array_equal(w["sum_vx"], [1.0, -1.0])
    np.testing.assert_array_equal(w["sum_vz_2"], [9.0, 4.0])
    np.testing.assert_array_equal(w["sum_rad_v"], [1.0, 2.0])


def test_tracer_velocities_frames_and_nan_voids():
    counts = _counts()
    void_v = np.array([[1.0, 1.0, 1.0], [np.nan, np.nan, np.nan]])
    voids = _voids(void_v)
    void_ids = _sums._void_ids(counts)
    obs, vf, known = _sums._tracer_velocities(voids, counts, void_ids)
    v = voids.box.v_xyz_
    np.testing.assert_array_equal(obs, v)
    np.testing.assert_array_equal(vf[:3], v[:3] - 1.0)
    np.testing.assert_array_equal(vf[3:], 0.0)
    np.testing.assert_array_equal(known, [True, True, True, False, False])


# =============================================================================
# VOID SUMS
# =============================================================================


def test_void_sums_container():
    sums = VoidSums(data={"a": np.ones((3, 2)), "b": np.zeros((3, 4))})
    assert len(sums) == 3
    assert "a" in sums and "c" not in sums
    np.testing.assert_array_equal(sums["b"], np.zeros((3, 4)))
    assert len(VoidSums(data={})) == 0


def test_void_sums_is_frozen():
    sums = VoidSums(data={})
    with pytest.raises(attrs.exceptions.FrozenInstanceError):
        sums.data = {"a": 1}


def test_from_counts_radial_without_velocities():
    voids = _voids(np.zeros((2, 3)), with_velocities=False)
    sums = VoidSums.from_counts(
        voids, _counts(), _bins(radial_bins=BinArray(_RADIAL))
    )
    assert set(sums.data) == {"n_tracers"}
    np.testing.assert_array_equal(sums["n_tracers"], [[1, 1, 1], [1, 1, 0]])


def test_from_counts_velocities_flag_skips_velocity_sums():
    voids = _voids(np.zeros((2, 3)))
    sums = VoidSums.from_counts(
        voids,
        _counts(),
        _bins(radial_bins=BinArray(_RADIAL)),
        velocities=False,
    )
    assert set(sums.data) == {"n_tracers"}


def test_from_counts_velocity_sums_values():
    counts = _counts()
    void_v = np.array([[1.0, 1.0, 1.0], [np.nan, 0.0, 0.0]])
    voids = _voids(void_v)
    sums = VoidSums.from_counts(
        voids, counts, _bins(radial_bins=BinArray(_RADIAL))
    )
    expected_keys = {"n_tracers", "vf_n_tracers"} | {
        f"{frame}_{name}"
        for frame in ("obs", "vf")
        for name in (
            "sum_vx",
            "sum_vy",
            "sum_vz",
            "sum_vx_2",
            "sum_vy_2",
            "sum_vz_2",
            "sum_rad_v",
        )
    }
    assert set(sums.data) == expected_keys
    v = voids.box.v_xyz_
    # void 0: tracers 0, 1, 2 in radial bins 0, 1, 2
    np.testing.assert_array_equal(sums["obs_sum_vx"][0], v[:3, 0])
    np.testing.assert_array_equal(sums["vf_sum_vy"][0], v[:3, 1] - 1.0)
    np.testing.assert_array_equal(sums["obs_sum_vz_2"][0], v[:3, 2] ** 2)
    # radial velocity: v . r_hat; tracer 0 along +x, 1 along +y, 2 along +z
    np.testing.assert_array_equal(
        sums["obs_sum_rad_v"][0], [v[0, 0], v[1, 1], v[2, 2]]
    )
    # void 1 has a NaN velocity: nothing in the void frame
    np.testing.assert_array_equal(sums["vf_n_tracers"], [[1, 1, 1], [0, 0, 0]])
    np.testing.assert_array_equal(sums["vf_sum_vx"][1], 0.0)
    # tracer 3 at r=1.5 along -x; tracer 4 at r=0.5 along -z
    np.testing.assert_array_equal(
        sums["obs_sum_rad_v"][1], [-v[4, 2], -v[3, 0], 0.0]
    )


def test_from_counts_maps():
    counts = _counts()
    bins = _bins(
        mu_s_bins=(
            BinArray(np.array([-1.0, 0.0, 1.0])),
            BinArray(np.array([0.0, 1.0, 3.0])),
        ),
        sigma_pi_bins=(
            BinArray(np.array([0.0, 1.0, 2.0])),
            BinArray(np.array([0.0, 1.0, 3.0])),
        ),
    )
    sums = VoidSums.from_counts(_voids(np.zeros((2, 3))), counts, bins)
    assert set(sums.data) == {"n_tracers_mu_s", "n_tracers_sigma_pi"}
    mu_s = sums["n_tracers_mu_s"]
    assert mu_s.shape == (2, 2, 2)
    # all tracers are binned once (mu in [-1, 1], s < 3)
    np.testing.assert_array_equal(mu_s.sum(axis=(1, 2)), [3, 2])
    # void 0: (mu=0, s=0.5), (0, 1.5) in mu bin 1; (1, 2.5) in mu bin 1
    np.testing.assert_array_equal(mu_s[0], [[0, 0], [1, 2]])
    # void 1: (mu=0, s=1.5) in [1, 1]; (mu=-1, s=0.5) in [0, 0]
    np.testing.assert_array_equal(mu_s[1], [[1, 0], [0, 1]])
    sp = sums["n_tracers_sigma_pi"]
    np.testing.assert_array_equal(sp[0], [[1, 1], [1, 0]])
    np.testing.assert_array_equal(sp[1], [[1, 0], [1, 0]])


def test_concatenate_joins_rows_in_order():
    a = VoidSums(data={"n": np.array([[1.0, 2.0]])})
    b = VoidSums(data={"n": np.array([[3.0, 4.0], [5.0, 6.0]])})
    out = VoidSums.concatenate(iter([a, b]))
    np.testing.assert_array_equal(out["n"], [[1, 2], [3, 4], [5, 6]])


def test_group_sums_rows():
    sums = VoidSums(
        data={
            "n": np.arange(8.0).reshape(4, 2),
            "m": np.ones((4, 2, 2)),
        }
    )
    n_voids, out = sums.group([[0, 1], [3], []])
    np.testing.assert_array_equal(n_voids, [2, 1, 0])
    assert n_voids.dtype == float
    np.testing.assert_array_equal(out["n"], [[2, 4], [6, 7], [0, 0]])
    assert out["m"].shape == (3, 2, 2)
    np.testing.assert_array_equal(out["m"][0], 2.0)


def test_individual():
    data = {"n": np.arange(6.0).reshape(3, 2)}
    n_voids, out = VoidSums(data=data).individual()
    np.testing.assert_array_equal(n_voids, [1, 1, 1])
    assert out == data and out is not data
