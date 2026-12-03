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

"""Tests for voidfindertk.versus._run.

The script imports VERSUS, only available inside the VERSUS environment, so
it is run inside the Apptainer image (or imported if VERSUS is installed).
"""

# =============================================================================
# IMPORTS
# =============================================================================

import importlib
import importlib.util
import pathlib
import shutil
import subprocess

import numpy as np

import pytest

from voidfindertk.environments import Apptainer, FileImages
from voidfindertk.versus import _wrapper as wrapper

# =============================================================================
# HELPERS
# =============================================================================

needs_versus_image = pytest.mark.skipif(
    shutil.which("apptainer") is None
    or not FileImages.versus_001.filepath.is_file(),
    reason="Apptainer or the VERSUS image not available",
)

PARAMS = {
    "boxsize": 100.0,
    "boxcenter": 50.0,
    "radii": [24.0, 20.0, 16.0, 12.0],
    "cellsize": 4.0,
    "void_delta": -0.8,
    "void_overlap": False,
    "void_merge": False,
    "config_space_resizing": False,
    "threads": 1,
}


def _write_inputs(workdir, n=30_000, radius=18.0, seed=0):
    """Uniform 100 Mpc box with an empty sphere at the centre."""
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, PARAMS["boxsize"], (n, 3))
    centre = np.full(3, PARAMS["boxcenter"])
    xyz = xyz[np.linalg.norm(xyz - centre, axis=1) > radius]
    wrapper.save_positions(xyz, workdir / "positions.npy")
    wrapper.build_params_file(workdir / "params.json", PARAMS)
    return xyz, centre


# =============================================================================
# TESTS
# =============================================================================


def test_import_or_skip():
    pytest.importorskip("VERSUS")
    run = importlib.import_module("voidfindertk.versus._run")
    assert set(run.FILENAMES) == {
        "params",
        "positions",
        "voids",
        "vsf",
        "membership",
    }


def test_filenames_match_finder():
    # _run.py is standalone: its file names are duplicated in _versus.py
    from voidfindertk.versus._versus import FILENAMES

    text = (pathlib.Path(wrapper.__file__).parent / "_run.py").read_text()
    for name in ("params", "positions", "voids", "vsf", "membership"):
        assert f'"{getattr(FILENAMES, name)}"' in text


@needs_versus_image
def test_run_missing_argument(tmp_path):
    script = wrapper.copy_run_script(tmp_path)
    env = Apptainer(image=FileImages.versus_001)
    with pytest.raises(subprocess.CalledProcessError):
        env.python(exe=str(script), args=[], working_dir=tmp_path)


@needs_versus_image
def test_run_in_image(tmp_path):
    xyz, centre = _write_inputs(tmp_path)
    script = wrapper.copy_run_script(tmp_path)

    env = Apptainer(image=FileImages.versus_001)
    env.python(
        exe=str(script),
        args=["--input-dir", str(tmp_path)],
        working_dir=tmp_path,
    )

    voids = np.load(tmp_path / "versus_voids.npy")
    vsf = np.load(tmp_path / "versus_vsf.npy")
    membership = np.load(tmp_path / "versus_membership.npy")

    # catalogue: id, x, y, z, radius
    assert voids.ndim == 2 and voids.shape[1] == 5
    assert len(voids) >= 1
    assert set(voids[:, 4]) <= set(PARAMS["radii"])
    # the empty sphere is found
    biggest = np.argmax(voids[:, 4])
    np.testing.assert_allclose(voids[biggest, 1:4], centre, atol=5)
    assert voids[biggest, 4] >= 16.0

    # mesh of boxsize // cellsize cells (even), labelled with void IDs
    assert membership.shape == (24, 24, 24)
    labels = set(np.unique(membership)) - {0}
    assert labels <= set(voids[:, 0].astype(int))
    assert int(voids[biggest, 0]) in labels

    # size function: bin centres, dn/dlnR and errors
    assert vsf.shape[0] == 3
    assert np.isfinite(vsf).all()


def test_script_not_importable_without_versus():
    if importlib.util.find_spec("VERSUS") is not None:
        pytest.skip("VERSUS is installed in this environment")
    with pytest.raises(ImportError):
        importlib.import_module("voidfindertk.versus._run")
