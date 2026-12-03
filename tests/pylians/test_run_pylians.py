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

"""Tests for voidfindertk.pylians._run_pylians.

The script imports Pylians (MAS_library, void_library), only
available inside its environment, so it is run inside the Apptainer image (or
imported if Pylians is installed).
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
from voidfindertk.pylians import _pylians_vf_wrapper as wrapper

# =============================================================================
# HELPERS
# =============================================================================

RUN_SCRIPT = pathlib.Path(
    importlib.util.find_spec("voidfindertk.pylians").origin
).parent.joinpath("_run_pylians.py")

needs_pylians_image = pytest.mark.skipif(
    shutil.which("apptainer") is None
    or not FileImages.pylians_001.filepath.is_file(),
    reason="Apptainer or the Pylians image not available",
)


def _write_inputs(workdir, void_field, n=60_000, size=100.0, seed=0):
    """Uniform box with an empty sphere of radius 20 at the centre."""
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, size, (n, 3))
    centre = np.full(3, size / 2)
    xyz = xyz[np.linalg.norm(xyz - centre, axis=1) > 20.0]
    wrapper.build_configuration_file(
        boxsize=size,
        grid_voxels=64,
        mass_assigment_scheme="CIC",
        threshold=-0.7,
        threads1=1,
        threads2=1,
        void_field=void_field,
        output_filename=workdir / "config.ini",
    )
    wrapper.save_xyz(xyz, workdir / "xyz.txt")
    wrapper.save_radius(
        np.arange(26.0, 9.0, -2.0), workdir / "void_input_radius.txt"
    )
    shutil.copy(RUN_SCRIPT, workdir / "_run_pylians.py")
    return centre


def _run_in_image(workdir, args):
    env = Apptainer(image=FileImages.pylians_001)
    env.run("python", args=args, working_dir=workdir)


# =============================================================================
# TESTS
# =============================================================================


def test_import_or_skip():
    pytest.importorskip("void_library")
    run = importlib.import_module("voidfindertk.pylians._run_pylians")
    assert run.FILENAMES["config_file"] == "config.ini"


def test_script_not_importable_without_pylians():
    if importlib.util.find_spec("MAS_library") is not None:
        pytest.skip("Pylians is installed in this environment")
    with pytest.raises(ImportError):
        importlib.import_module("voidfindertk.pylians._run_pylians")


def test_filenames_match_finder():
    from voidfindertk.pylians._pylians_void_finder_interface import Filenames

    text = RUN_SCRIPT.read_text()
    for name in (
        "void_positions",
        "void_input_radius",
        "void_output_radius",
        "config_file",
        "xyz_arr_filename",
    ):
        assert f'"{getattr(Filenames, name)}"' in text


@needs_pylians_image
def test_run_missing_argument(tmp_path):
    shutil.copy(RUN_SCRIPT, tmp_path / "_run_pylians.py")
    with pytest.raises(subprocess.CalledProcessError):
        _run_in_image(tmp_path, ["_run_pylians.py"])


@needs_pylians_image
@pytest.mark.parametrize("void_field", [True, False])
def test_run_in_image(tmp_path, void_field):
    centre = _write_inputs(tmp_path, void_field)
    _run_in_image(tmp_path, ["_run_pylians.py", "--input-dir", tmp_path])

    positions = np.loadtxt(tmp_path / "void_positions.txt", ndmin=2)
    radius = np.loadtxt(tmp_path / "void_output_radius.txt", ndmin=1)
    assert positions.shape == (len(radius), 3)
    assert len(radius) >= 1
    assert ((radius >= 10.0) & (radius <= 26.0)).all()

    biggest = np.argmax(radius)
    np.testing.assert_allclose(positions[biggest], centre, atol=5)
    np.testing.assert_allclose(radius[biggest], 20.0, atol=4)

    pkl = tmp_path / "pylians_voids.pkl"
    assert pkl.is_file() is void_field
    if void_field:
        # the pickle holds the void_library object (only loadable inside
        # the image), so it is only checked to be non empty
        assert pkl.stat().st_size > 0
