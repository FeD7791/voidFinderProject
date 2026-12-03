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

"""Tests for voidfindertk.pylians._pylians_void_finder_interface."""

# =============================================================================
# IMPORTS
# =============================================================================

import configparser
import shutil

import numpy as np

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.core.voids.periodic import VoidsSingle
from voidfindertk.environments import Apptainer, FileImages, Host
from voidfindertk.pylians import PyliansVoidFinder
from voidfindertk.pylians._pylians_void_finder_interface import Filenames

# =============================================================================
# HELPERS
# =============================================================================

needs_pylians_image = pytest.mark.skipif(
    shutil.which("apptainer") is None
    or not FileImages.pylians_001.filepath.is_file(),
    reason="Apptainer or the Pylians image not available",
)


class RecordingHost(Host):
    """Host that records the calls instead of running them."""

    def __init__(self):
        super().__init__()
        self.calls = []

    def run(self, exe, *, args=None, env=None, working_dir=None):
        self.calls.append((exe, args, working_dir))


def _box(n=200, size=100.0, seed=0):
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, size, (n, 3))
    return Box(
        size=size,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )


def _write_outputs(workdir, centers, radius):
    np.savetxt(workdir / Filenames.void_positions, centers)
    np.savetxt(workdir / Filenames.void_output_radius, radius)


# =============================================================================
# TESTS
# =============================================================================


def test_defaults_and_properties(tmp_path):
    radius = np.array([20.0, 10.0])
    f = PyliansVoidFinder(workdir=tmp_path, radius=radius, environment=Host())
    np.testing.assert_array_equal(f.radius_array, radius)
    assert f.workdir == tmp_path
    assert f.grid == 512
    assert f.mas == "CIC"
    assert f.threshold == -0.8
    assert f.threads1 == 4
    assert f.threads2 == 4
    assert f.void_field is True
    assert f.full_run_workdir.parent == tmp_path
    assert f.full_run_workdir.is_dir()


@pytest.mark.filterwarnings("ignore::pytest.PytestUnraisableExceptionWarning")
def test_radius_is_required(tmp_path):
    with pytest.raises(TypeError):
        PyliansVoidFinder(workdir=tmp_path, environment=Host())


def test_preprocess(tmp_path):
    box = _box()
    f = PyliansVoidFinder(
        workdir=tmp_path, radius=np.array([10.0]), environment=Host()
    )
    out = f.preprocess(box)
    assert out == box
    np.testing.assert_allclose(
        np.loadtxt(f.full_run_workdir / Filenames.box), box.xyz_
    )


def test_model_find_writes_inputs(tmp_path):
    box = _box()
    env = RecordingHost()
    f = PyliansVoidFinder(
        workdir=tmp_path,
        run_work_dir="run",
        radius=np.array([30.0, 20.0, 10.0]),
        grid_voxels=64,
        mass_assigment_scheme="TSC",
        threshold=-0.7,
        threads1=2,
        threads2=1,
        void_field=False,
        environment=env,
    )
    out = f.model_find(box)
    assert out == {"box": box}
    wd = f.full_run_workdir
    assert wd == tmp_path / "run"

    config = configparser.ConfigParser()
    config.read(wd / Filenames.config_file)
    assert config.getfloat("grid", "boxsize") == 100.0
    assert config.getint("grid", "grid_voxels") == 64
    assert config.get("grid", "mass_assignment_scheme") == "TSC"
    assert config.getfloat("void_finder", "threshold") == -0.7
    assert config.getint("void_finder", "threads1") == 2
    assert config.getint("void_finder", "threads2") == 1
    assert config.getboolean("void_finder", "void_field") is False

    np.testing.assert_allclose(
        np.loadtxt(wd / Filenames.xyz_arr_filename), box.xyz_
    )
    np.testing.assert_allclose(
        np.loadtxt(wd / Filenames.void_input_radius), [30.0, 20.0, 10.0]
    )
    assert (wd / "_run_pylians.py").is_file()
    assert env.calls == [
        (
            "python",
            ["_run_pylians.py", "--input-dir", str(wd)],
            wd,
        )
    ]


def test_recover_files_and_build_voids(tmp_path):
    box = _box()
    f = PyliansVoidFinder(
        workdir=tmp_path, radius=np.array([10.0]), environment=Host()
    )
    centers = np.array([[10.0, 20.0, 30.0], [50.0, 50.0, 50.0]])
    _write_outputs(f.full_run_workdir, centers, [12.0, 8.0])

    tracers, got_centers, extra, got_box = f._recover_files(box=box)
    assert tracers is None
    assert got_box is box
    np.testing.assert_array_equal(got_centers, centers)
    np.testing.assert_array_equal(extra["radius"], [12.0, 8.0])

    tracers, got_centers, extra = f.build_voids({"box": box})
    assert tracers is None
    np.testing.assert_array_equal(got_centers, centers)


def test_recover_files_single_void(tmp_path):
    f = PyliansVoidFinder(
        workdir=tmp_path, radius=np.array([10.0]), environment=Host()
    )
    _write_outputs(f.full_run_workdir, [[1.0, 2.0, 3.0]], [4.0])
    _, centers, extra, _ = f._recover_files(box=_box())
    assert centers.shape == (1, 3)
    assert extra["radius"].shape == (1,)


def test_recover_files_wrong_box(tmp_path):
    f = PyliansVoidFinder(
        workdir=tmp_path, radius=np.array([10.0]), environment=Host()
    )
    with pytest.raises(TypeError, match="expected Box"):
        f._recover_files(box="not a box")


@pytest.mark.xfail(
    reason=(
        "_recover_files passes name=box (the object, not 'box') to "
        "validators.isinstance_of: 'if name' on an array raises ValueError"
    ),
    strict=True,
)
def test_recover_files_wrong_box_array(tmp_path):
    f = PyliansVoidFinder(
        workdir=tmp_path, radius=np.array([10.0]), environment=Host()
    )
    with pytest.raises(TypeError):
        f._recover_files(box=np.zeros((3, 3)))


def test_build_from_existing_files_saved_box(tmp_path):
    box = _box()
    f = PyliansVoidFinder(
        workdir=tmp_path, radius=np.array([10.0]), environment=Host()
    )
    f._save_box(box)
    _write_outputs(f.full_run_workdir, [[1.0, 2.0, 3.0]], [4.0])
    voids = f.build_from_existing_files()
    assert voids.method == "PyliansVoidFinder"
    np.testing.assert_allclose(voids.box.xyz_, box.xyz_)
    np.testing.assert_array_equal(voids.centers_, [[1.0, 2.0, 3.0]])


def test_find_with_recording_environment(tmp_path):
    box = _box()
    env = RecordingHost()
    f = PyliansVoidFinder(
        workdir=tmp_path, radius=np.array([10.0]), environment=env
    )
    # outputs that the script would have written
    _write_outputs(f.full_run_workdir, [[5.0, 5.0, 5.0]], [3.0])
    voids = f.find(box)
    assert isinstance(voids, VoidsSingle)
    assert len(env.calls) == 1
    np.testing.assert_array_equal(voids.centers_, [[5.0, 5.0, 5.0]])
    assert (f.full_run_workdir / "PyliansVoidFinder.pkl").is_file()
    assert (f.full_run_workdir / "box.pkl").is_file()


@needs_pylians_image
def test_default_environment(tmp_path):
    f = PyliansVoidFinder(workdir=tmp_path, radius=np.array([10.0]))
    assert isinstance(f.env, Apptainer)
    assert f.env.image is FileImages.pylians_001


@needs_pylians_image
def test_find_apptainer(tmp_path):
    """Find a single empty sphere of radius 25 centred in a 200 Mpc box."""
    rng = np.random.default_rng(0)
    xyz = rng.uniform(0, 200, (100_000, 3))
    centre = np.array([100.0, 100.0, 100.0])
    xyz = xyz[np.linalg.norm(xyz - centre, axis=1) > 25]
    box = Box(
        size=200.0,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )

    f = PyliansVoidFinder(
        workdir=tmp_path, radius=np.linspace(40, 10, 16), grid_voxels=64
    )
    voids = f.find(box)
    assert isinstance(voids, VoidsSingle)

    biggest = np.argmax(voids.extra_.radius)
    np.testing.assert_allclose(voids.centers_[biggest], centre, atol=5)
    np.testing.assert_allclose(voids.extra_.radius[biggest], 25, atol=5)
