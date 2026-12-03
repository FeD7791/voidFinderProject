#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

"""Test suite for avism._avism (without the AVISM binary)."""

import shutil

import numpy as np

import pytest

from voidfindertk.avism import AVISM, _avism
from voidfindertk.core.catalogue import Box
from voidfindertk.core.voids.periodic import VoidsSingle
from voidfindertk.environments import Apptainer, FileImages, Host

# Same catalogue as test_avism_postprocessing
CATALOGUE = """\
2 0 1 4 4 4 100.0
0 10 2 0 0.25 1.0
7 -25.0 -25.0 -25.0 -24.0 -24.0 -24.0 4188.79 10.0 0.2 0.1 0.9 0 0.0 1.0E+12
9 25.0 25.0 25.0 24.0 24.0 24.0 523.6 5.0 0.3 0.2 0.8 0 0.0 2.0E+11
1 30 1 2 0.05 1.0
3 -20.0 -20.0 -20.0 -20.0 -20.0 -20.0 33.5 2.0 0.1 0.1 0.9 7 10.0 1.0E+10
"""


@pytest.fixture
def box():
    rng = np.random.default_rng(0)
    xyz = rng.uniform(0, 100, (100, 3))
    return Box(
        size=100.0,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )


@pytest.fixture
def finder(tmp_path):
    def _maker(**kw):
        kw.setdefault("h", 0.7)
        kw.setdefault("omega_m", 0.3)
        return AVISM(environment=Host(), workdir=tmp_path, **kw)

    return _maker


@pytest.mark.skipif(
    shutil.which("apptainer") is None, reason="Apptainer not available"
)
def test_default_environment(tmp_path):
    f = AVISM(workdir=tmp_path)
    assert isinstance(f.env, Apptainer)
    assert f.env.image is FileImages.avism_001


def test_invalid_params(finder):
    with pytest.raises(ValueError):
        finder(flag_period=2)
    with pytest.raises(ValueError):
        finder(levmin=2, levmax=1)


def test_executable_by_periodicity(finder):
    assert finder(flag_period=1).executable == "avism_periodic.x"
    assert finder(flag_period=0).executable == "avism_nonperiodic.x"
    assert finder(executable="avism.x").executable == "avism.x"


def test_directories(finder):
    f = finder()
    assert f.config_path.parent.is_dir()
    assert f.particles_path.parent.is_dir()
    assert f.particles_path.name == "bin_file_part00001"


def test_preprocess_infers_box_params(finder, box):
    f = finder(partired=None)
    f.preprocess(box)
    assert f.lado0 == 100.0
    assert f.flag_vel_available == 0
    assert f.partired == 100
    assert (f.first, f.last, f.every) == (1, 1, 1)


def test_preprocess_needs_cosmology(tmp_path, box):
    f = AVISM(environment=Host(), workdir=tmp_path)
    with pytest.raises(ValueError, match="omega_m"):
        f.preprocess(box)


def _fake_run(finder):
    """Simulate AVISM: write the outputs of the postprocessing tests."""

    def run(exe, *, args=None, env=None, working_dir=None):
        assert exe == finder.executable
        assert env["OMP_NUM_THREADS"] == str(finder.omp_cores)
        assert finder.config_path.is_file()
        assert finder.particles_path.is_file()
        out = working_dir / _avism.FILENAMES.output_dir
        out.mkdir()
        (out / "voids00001").write_text(CATALOGUE)
        marca0 = np.zeros((4, 4, 4), np.int32)
        marca0[0, 0, 0] = 7
        marca0[3, 3, 3] = 9
        with open(out / "map00001", "wb") as f:
            for marca in (marca0, np.zeros((8, 8, 8), np.int32)):
                for _ in range(3):
                    marca.flatten("F").tofile(f)

    return run


def test_find_and_recover(finder, box):
    f = finder()
    f._env.run = _fake_run(f)
    voids = f.find(box)
    assert isinstance(voids, VoidsSingle)

    # level 0 only; AVISM (-L/2, L/2) -> box [0, L)
    np.testing.assert_allclose(voids.centers_, [[25, 25, 25], [75, 75, 75]])
    extra = voids.extra_
    get = extra.to_dict.get
    np.testing.assert_allclose(get("radius"), [10.0, 5.0])
    assert len(get("subvoids")) == 1
    assert get("properties")["xg"].iloc[0] == pytest.approx(26.0)

    xyz = box.xyz_
    expected_7 = np.where((xyz < 25).all(axis=1))[0]
    np.testing.assert_array_equal(
        voids.properties_.tracers.tracers[0], expected_7
    )

    rec = f.build_from_existing_files()
    np.testing.assert_allclose(rec.centers_, voids.centers_)
    assert len(rec.box) == len(box)


def test_find_raises_without_output(finder, box):
    f = finder()
    f._env.run = lambda *a, **k: None
    with pytest.raises(RuntimeError, match="voids00001"):
        f.find(box)


@pytest.mark.skipif(
    shutil.which("avism_periodic.x") is None,
    reason="AVISM binary not available",
)
def test_find_real_binary(finder):
    _check_single_void(finder)


@pytest.mark.skipif(
    shutil.which("apptainer") is None, reason="Apptainer not available"
)
@pytest.mark.parametrize("flag_period", [0, 1])
def test_find_apptainer(tmp_path, flag_period):
    def apptainer_finder(**kw):
        return AVISM(
            workdir=tmp_path, h=0.7, omega_m=0.3, flag_period=flag_period, **kw
        )

    _check_single_void(apptainer_finder)


def _check_single_void(finder):
    """Find a single void of radius 25 centred in a 200 Mpc box."""
    rng = np.random.default_rng(0)
    xyz = rng.uniform(0, 200, (300_000, 3))
    centre = np.array([100.0, 100.0, 100.0])
    d = xyz - centre
    r = np.linalg.norm(d, axis=1)
    xyz = xyz[r > 25]
    d, r = xyz - centre, np.linalg.norm(xyz - centre, axis=1)[:, None]
    v = 300 * d / r * np.exp(-(((r - 25) / 10) ** 2))
    box = Box(
        size=200.0,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=v[:, 0],
        vy=v[:, 1],
        vz=v[:, 2],
        mass=None,
    )
    f = finder(ncx=64, ncy=64, ncz=64, kneighbours=32, rmin=5.0, rmin_sub=5.0)
    voids = f.find(box)
    assert isinstance(voids, VoidsSingle)
    biggest = np.argmax(voids.extra_.radius)
    np.testing.assert_allclose(voids.centers_[biggest], centre, atol=5)
