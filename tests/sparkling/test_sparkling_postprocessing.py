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

"""Test suite for sparkling._sparkling_postprocessing.py module."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

from voidfindertk.sparkling import _sparkling_postprocessing

# =============================================================================
# HELPERS
# =============================================================================

_VOID_COLUMNS = [
    "radius",
    "x",
    "y",
    "z",
    "vx",
    "vy",
    "vz",
    "delta",
    "delta_r_2_3",
    "poisson_prob",
    "sigma",
]


def _write_tracers(path, n=200, seed=0):
    """Tab separated tracers file: x y z vx vy vz."""
    rng = np.random.default_rng(seed)
    data = np.column_stack(
        (rng.uniform(0, 100, (n, 3)), rng.normal(0, 200, (n, 3)))
    )
    np.savetxt(path, data, delimiter="\t", fmt="%.6f")
    return data


def _write_voids(path, n=4, seed=1):
    """Whitespace separated Sparkling void table (11 columns)."""
    rng = np.random.default_rng(seed)
    data = rng.uniform(0, 1, (n, len(_VOID_COLUMNS)))
    np.savetxt(path, data, fmt="%.6f")
    return data


# =============================================================================
# TESTS
# =============================================================================


def test_tracers_to_box(tmp_path):
    path = tmp_path / "tracers.dat"
    data = _write_tracers(path)

    box = _sparkling_postprocessing.tracers_to_box(path)

    assert len(box) == len(data)
    np.testing.assert_allclose(box.xyz_, data[:, :3], atol=1e-6)
    np.testing.assert_allclose(box.vx.value, data[:, 3], atol=1e-6)
    np.testing.assert_allclose(box.vy.value, data[:, 4], atol=1e-6)
    np.testing.assert_allclose(box.vz.value, data[:, 5], atol=1e-6)


def test_read_output(tmp_path):
    path = tmp_path / "voids.dat"
    data = _write_voids(path)

    df = _sparkling_postprocessing.read_output(path=path)

    assert list(df.columns) == _VOID_COLUMNS
    assert df.shape == data.shape
    np.testing.assert_allclose(df.to_numpy(), data, atol=1e-6)


def test_build_profiles(tmp_path):
    n_voids, n_bins = 3, 30
    rng = np.random.default_rng(2)
    files = []
    for i in range(n_voids):
        data = rng.uniform(0, 1, (n_bins, 6))
        np.savetxt(tmp_path / f"profile_void_{i}.dat", data)
        files.append(data)

    rho_diff, rho_cum, vel = _sparkling_postprocessing.build_profiles(
        path=tmp_path, n_voids=n_voids
    )

    assert rho_diff.rho_diff.shape == (n_voids, n_bins)
    assert rho_cum.rho_cum.shape == (n_voids, n_bins)
    assert vel.velocity_profile.shape == (n_voids, n_bins)
    # Columns 1, 3, 4 and 5 are mids, rho_diff, rho_cum and velocity
    for i, data in enumerate(files):
        np.testing.assert_allclose(rho_diff.radius[i], data[:, 1])
        np.testing.assert_allclose(rho_diff.rho_diff[i], data[:, 3])
        np.testing.assert_allclose(rho_cum.rho_cum[i], data[:, 4])
        np.testing.assert_allclose(vel.velocity_profile[i], data[:, 5])


def test_volume():
    radius = np.array([1.0, 2.0])
    np.testing.assert_allclose(
        _sparkling_postprocessing.volume(radius),
        (4 / 3) * np.pi * radius**3,
    )
