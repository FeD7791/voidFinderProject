#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

"""Test suite for avism._wrapper."""

import numpy as np

import pytest

from voidfindertk.avism import _wrapper
from voidfindertk.core.catalogue import Box


def _params(**kw):
    params = {key: 0 for key in _wrapper.CONFIG_KEYS}
    params.update(kw)
    return params


def test_config_file_layout(tmp_path):
    path = tmp_path / "voids.dat"
    _wrapper.build_config_file(
        path, **_params(ncx=64, ncy=32, ncz=16, h=0.7, omega_m=0.3,
                        lado0=147.5, dens_thre=-0.6, kneighbours=256,
                        flag_write_cubes=1)
    )
    lines = path.read_text().splitlines()
    # same layout as AVISM config/voids.dat (73 lines)
    assert len(lines) == 73
    assert lines[7] == "64,32,16"
    assert lines[11] == "0.7,0.3"
    assert lines[13] == "147.5"
    assert lines[22] == "-0.6"
    assert lines[58] == "256"
    assert lines[63] == "1"


def test_config_file_missing_or_unknown(tmp_path):
    params = _params()
    params.pop("ncx")
    with pytest.raises(ValueError, match="missing"):
        _wrapper.build_config_file(tmp_path / "c", **params)
    with pytest.raises(ValueError, match="unknown"):
        _wrapper.build_config_file(tmp_path / "c", **_params(foo=1))


@pytest.mark.parametrize("with_vel", [True, False])
def test_particles_file_roundtrip(tmp_path, with_vel):
    rng = np.random.default_rng(0)
    xyz = rng.uniform(0, 100, (50, 3))
    vel = rng.normal(size=(50, 3)) if with_vel else [None] * 3
    box = Box(
        size=100.0, x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2],
        vx=vel[:, 0] if with_vel else None,
        vy=vel[:, 1] if with_vel else None,
        vz=vel[:, 2] if with_vel else None,
        mass=None,
    )
    path = tmp_path / "bin_file_part00001"
    written = _wrapper.build_particles_file(box, path, zeta=0.5)
    assert written is with_vel

    data = _wrapper.read_particles_file(path)
    assert data["n"] == 50
    assert data["zeta"] == pytest.approx(0.5)
    np.testing.assert_allclose(data["xyz"], xyz - 50.0, rtol=1e-5,
                               atol=1e-4)
    assert (data["xyz"] >= -50).all() and (data["xyz"] < 50).all()
    np.testing.assert_array_equal(data["mass"], np.ones(50))
    if with_vel:
        np.testing.assert_allclose(data["v_xyz"], vel, rtol=1e-6)
    else:
        assert data["v_xyz"] is None


def test_coordinates_inverse():
    xyz = np.array([[0.0, 10.0, 99.0]])
    out = _wrapper.to_avism_coordinates(xyz, 0.0, 100.0)
    np.testing.assert_allclose(out, [[-50.0, -40.0, 49.0]])
    np.testing.assert_allclose(
        _wrapper.from_avism_coordinates(out, 0.0, 100.0), xyz
    )


def test_particles_filename():
    assert _wrapper.particles_filename(1) == "bin_file_part00001"
