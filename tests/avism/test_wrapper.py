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

"""Tests for voidfindertk.avism._wrapper."""

# =============================================================================
# IMPORTS
# =============================================================================

import resource
import string

import numpy as np

import pytest

from voidfindertk.avism import _wrapper
from voidfindertk.core.catalogue import Box

# =============================================================================
# HELPERS
# =============================================================================


def _params(**kw):
    params = {key: 0 for key in _wrapper.CONFIG_KEYS}
    params.update(kw)
    return params


def _box(size=100.0, n=50, seed=0, with_vel=False, mass=None, shift=0.0):
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, 100, (n, 3)) + shift
    vel = rng.normal(size=(n, 3))
    return Box(
        size=size,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=vel[:, 0] if with_vel else None,
        vy=vel[:, 1] if with_vel else None,
        vz=vel[:, 2] if with_vel else None,
        mass=mass,
    )


# =============================================================================
# TESTS
# =============================================================================


def test_config_file_layout(tmp_path):
    path = tmp_path / "voids.dat"
    _wrapper.build_config_file(
        path,
        **_params(
            ncx=64,
            ncy=32,
            ncz=16,
            h=0.7,
            omega_m=0.3,
            lado0=147.5,
            dens_thre=-0.6,
            kneighbours=256,
            flag_write_cubes=1,
        ),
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
        size=100.0,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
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
    np.testing.assert_allclose(data["xyz"], xyz - 50.0, rtol=1e-5, atol=1e-4)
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


def test_config_template_keys_match():
    # every placeholder of the template is a CONFIG_KEY and vice versa
    fields = {
        name
        for _, name, _, _ in string.Formatter().parse(_wrapper.CONFIG_TEMPLATE)
        if name
    }
    assert fields == set(_wrapper.CONFIG_KEYS)
    assert len(_wrapper.CONFIG_KEYS) == len(set(_wrapper.CONFIG_KEYS))


def test_config_file_every_value_after_comment(tmp_path):
    path = tmp_path / "voids.dat"
    params = {key: i + 1 for i, key in enumerate(_wrapper.CONFIG_KEYS)}
    _wrapper.build_config_file(path, **params)
    lines = path.read_text().splitlines()
    assert lines[0].startswith("*")
    assert lines[5] == "1,2,3"  # first, last, every
    assert lines[9] == "7,8"  # levmin, levmax
    assert lines[15] == str(params["flag_period"])
    # NX, NY, NZ are written twice (coarse grid and input grid)
    assert lines.count("4,5,6") == 2


def test_iteration_tag():
    assert _wrapper.iteration_tag() == "00001"
    assert _wrapper.iteration_tag(42) == "00042"
    assert _wrapper.iteration_tag("7") == "00007"
    assert _wrapper.particles_filename(123) == "bin_file_part00123"
    assert _wrapper.particles_filename() == "bin_file_part00001"


def test_box_origin():
    assert _wrapper.box_origin(_box()) == 0.0
    # string size: extent inferred from the data, origin is box.min_
    box = _box(size="infer", shift=10.0)
    assert _wrapper.box_origin(box) == float(np.floor(box.xyz_.min()))
    assert _wrapper.box_origin(box) >= 10.0


def test_coordinates_with_origin_roundtrip():
    rng = np.random.default_rng(3)
    xyz = rng.uniform(20, 70, (10, 3))
    out = _wrapper.to_avism_coordinates(xyz, 20.0, 50.0)
    assert (out >= -25).all() and (out < 25).all()
    np.testing.assert_allclose(
        _wrapper.from_avism_coordinates(out, 20.0, 50.0), xyz
    )


def test_has_velocities():
    assert _wrapper.has_velocities(_box(with_vel=True))
    assert not _wrapper.has_velocities(_box(with_vel=False))


def test_particles_file_masses_and_lado0(tmp_path):
    mass = np.arange(1.0, 51.0)
    box = _box(mass=mass)
    path = tmp_path / "parts"
    written = _wrapper.build_particles_file(box, path, lado0=200.0)
    assert written is False

    assert _wrapper._count_records(path) == 5
    data = _wrapper.read_particles_file(path, with_velocities=False)
    assert data["zeta"] == 0.0
    np.testing.assert_allclose(data["mass"], mass)
    assert data["mass"].dtype == np.float32
    # centred with the given side, not box.size
    np.testing.assert_allclose(
        data["xyz"], box.xyz_ - 100.0, rtol=1e-5, atol=1e-4
    )


def test_count_records(tmp_path):
    box = _box(with_vel=True)
    path = tmp_path / "parts"
    _wrapper.build_particles_file(box, path)
    assert _wrapper._count_records(path) == 8
    data = _wrapper.read_particles_file(path, with_velocities=True)
    assert data["v_xyz"].shape == (50, 3)


def test_particles_file_string_size(tmp_path):
    box = _box(size="infer", shift=5.0)
    path = tmp_path / "parts"
    _wrapper.build_particles_file(box, path)
    data = _wrapper.read_particles_file(path)
    lado0 = float(box.size)
    expected = box.xyz_ - float(box.min_) - lado0 / 2
    np.testing.assert_allclose(data["xyz"], expected, rtol=1e-5, atol=1e-4)
    assert (data["xyz"] >= -lado0 / 2).all()
    assert (data["xyz"] <= lado0 / 2).all()


def test_unlimited_stack_restores_limits():
    before = resource.getrlimit(resource.RLIMIT_STACK)
    with _wrapper.unlimited_stack():
        soft, hard = resource.getrlimit(resource.RLIMIT_STACK)
        assert hard == before[1]
        assert soft == hard
    assert resource.getrlimit(resource.RLIMIT_STACK) == before


def test_unlimited_stack_restores_on_error():
    before = resource.getrlimit(resource.RLIMIT_STACK)
    with pytest.raises(RuntimeError):
        with _wrapper.unlimited_stack():
            raise RuntimeError("boom")
    assert resource.getrlimit(resource.RLIMIT_STACK) == before
