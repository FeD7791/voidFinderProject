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

"""Tests for voidfindertk.epaillasvf._run.

The script imports the Epaillas voidfinder package, only available inside
its environment, so it is run inside the Apptainer image (or imported if the
package is installed).
"""

# =============================================================================
# IMPORTS
# =============================================================================

import importlib
import importlib.util
import json
import pathlib
import shutil
import subprocess

import numpy as np

import pytest

from voidfindertk.environments import Apptainer, FileImages

import yaml

# =============================================================================
# HELPERS
# =============================================================================

RUN_SCRIPT = pathlib.Path(
    importlib.util.find_spec("voidfindertk.epaillasvf").origin
).parent.joinpath("_run.py")

needs_epaillas_image = pytest.mark.skipif(
    shutil.which("apptainer") is None
    or not FileImages.epaillasvf_001.filepath.is_file(),
    reason="Apptainer or the EpaillasVF image not available",
)


def _params(tracers_filename, box_size=100.0):
    return {
        "tracers_filename": str(tracers_filename),
        "tracers_fileformat": "ascii",
        "handle": "test_run",
        "density_threshold": 0.2,
        "box_size": box_size,
        "seeds_method": "uniform",
        "nseeds": 2000,
        "rvoid_max": 40.0,
        "nthreads": 1,
        "use_weights": False,
        "nshifts": 5,
        "overlap_factor": 0.0,
        "ngrid": 10,  # upstream finds no divisor for box_size <= 100
    }


def _empty_sphere(path, n=8000, size=100.0, radius=20.0, seed=0):
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, size, (n, 3))
    centre = np.full(3, size / 2)
    xyz = xyz[np.linalg.norm(xyz - centre, axis=1) > radius]
    np.savetxt(path, xyz, fmt="%.5e")
    return xyz, centre


# =============================================================================
# TESTS
# =============================================================================


def test_import_or_skip(tmp_path):
    pytest.importorskip("voidfinder.box")
    run = importlib.import_module("voidfindertk.epaillasvf._run")
    params = {"a": 1, "b": [1.0, 2.0], "c": None}
    run._build_param_file(tmp_path / "p.yaml", params)
    assert yaml.safe_load((tmp_path / "p.yaml").read_text()) == params


def test_script_not_importable_without_voidfinder():
    if importlib.util.find_spec("voidfinder") is not None:
        pytest.skip("voidfinder is installed in this environment")
    with pytest.raises(ImportError):
        importlib.import_module("voidfindertk.epaillasvf._run")


@needs_epaillas_image
def test_run_missing_arguments(tmp_path):
    script = tmp_path / "_run.py"
    shutil.copy(RUN_SCRIPT, script)
    env = Apptainer(image=FileImages.epaillasvf_001)
    with pytest.raises(subprocess.CalledProcessError):
        env.python(exe=str(script), args=["--path", "x"], working_dir=tmp_path)


@needs_epaillas_image
def test_run_in_image(tmp_path):
    tracers = tmp_path / "tracers.dat"
    xyz, centre = _empty_sphere(tracers)
    params = _params(tracers)

    script = tmp_path / "_run.py"
    shutil.copy(RUN_SCRIPT, script)
    env = Apptainer(image=FileImages.epaillasvf_001)
    env.python(
        exe=str(script),
        args=[
            "--path",
            str(tmp_path / "params.yaml"),
            "--params",
            json.dumps(params),
            "--voids_filename",
            "voids.dat",
        ],
        working_dir=tmp_path,
    )

    # the parameter file is written as yaml with the same values
    written = yaml.safe_load((tmp_path / "params.yaml").read_text())
    assert written == params

    # x, y, z, radius, n_tracers, integrated_delta
    voids = np.loadtxt(tmp_path / "voids.dat", ndmin=2)
    assert voids.shape[1] == 6
    assert len(voids) >= 1
    assert (voids[:, 3] > 0).all() and (voids[:, 3] <= 40.0).all()
    # the seeds are random inside the image: check robust properties
    biggest = np.argmax(voids[:, 3])
    assert np.linalg.norm(voids[biggest, :3] - centre) < 8.0
    assert 12.0 <= voids[biggest, 3] <= 24.0
    # voids are below the density threshold
    assert (voids[:, 5] <= 0.2 + 1e-3).all()
    # n_tracers is the number of tracers inside each void (periodic box)
    for x, y, z, r, n, _ in voids:
        d = np.abs(xyz - [x, y, z])
        d = np.minimum(d, 100.0 - d)
        inside = np.count_nonzero(np.linalg.norm(d, axis=1) < r)
        assert abs(inside - n) <= 1
