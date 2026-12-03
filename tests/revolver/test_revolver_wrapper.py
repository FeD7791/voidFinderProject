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

"""Tests for voidfindertk.revolver._revolver_wrapper."""

# =============================================================================
# IMPORTS
# =============================================================================

import pathlib

import attrs

import pytest

from voidfindertk.environments import Host
from voidfindertk.revolver import RevolverVoxelVoidFinder
from voidfindertk.revolver import _revolver_wrapper as wrapper

# =============================================================================
# HELPERS
# =============================================================================


@attrs.define
class FakeConfig:
    _output_folder = attrs.field()
    _handle = attrs.field(default="run")
    _nthreads = attrs.field(default=2)
    _tracer_file = attrs.field(default=pathlib.Path("/data/box.txt"))
    _tracer_posn_cols = attrs.field(default=[0, 1, 2])
    _box_length = attrs.field(default=250.0)
    _is_box = attrs.field(default=True)
    _mask_file = attrs.field(default="")
    # removed from the parameter file
    _workdir = attrs.field(default=pathlib.Path("/wd"))
    _run_work_dir = attrs.field(default="rwd")
    _full_run_workdir = attrs.field(default=pathlib.Path("/wd/rwd"))
    _workdir_clean = attrs.field(default=False)
    _env = attrs.field(default=None)
    _revolver_dir = attrs.field(default="/opt/Revolver")


def _read_params(path):
    """Execute the python parameter file as Revolver does."""
    namespace = {}
    exec(pathlib.Path(path).read_text(), {}, namespace)  # noqa: S102
    return namespace


# =============================================================================
# TESTS
# =============================================================================


def test_write_revolver_config(tmp_path):
    path = tmp_path / "params.py"
    wrapper.write_revolver_config(FakeConfig(output_folder="/out"), path)
    params = _read_params(path)
    assert params == {
        "output_folder": "/out/",
        "handle": "run",
        "nthreads": 2,
        "tracer_file": "/data/box.txt",
        "tracer_posn_cols": [0, 1, 2],
        "box_length": 250.0,
        "is_box": True,
        "mask_file": "",
    }
    lines = path.read_text().splitlines()
    assert lines[0] == "output_folder = '/out/'"
    assert "is_box = True" in lines


def test_write_revolver_config_path_output_folder(tmp_path):
    path = tmp_path / "params.py"
    cfg = FakeConfig(output_folder=tmp_path / "out")
    wrapper.write_revolver_config(cfg, str(path))
    assert _read_params(path)["output_folder"] == f"{tmp_path / 'out'}/"


def test_write_revolver_config_requires_output_folder(tmp_path):
    @attrs.define
    class NoOutput:
        _handle = attrs.field(default="x")

    with pytest.raises(KeyError):
        wrapper.write_revolver_config(NoOutput(), tmp_path / "params.py")


def test_write_revolver_config_from_finder(tmp_path):
    finder = RevolverVoxelVoidFinder(
        workdir=tmp_path,
        run_work_dir="run",
        environment=Host(),
        nthreads=3,
        min_dens_cut=0.5,
    )
    finder._box_length = 100.0
    path = tmp_path / "params.py"
    wrapper.write_revolver_config(finder, path)
    params = _read_params(path)

    for removed in (
        "workdir",
        "run_work_dir",
        "full_run_workdir",
        "workdir_clean",
        "env",
        "revolver_dir",
    ):
        assert removed not in params
    assert params["output_folder"] == f"{tmp_path / 'run'}/"
    assert params["tracer_file"] == str(tmp_path / "run" / "box.txt")
    assert params["nthreads"] == 3
    assert params["min_dens_cut"] == 0.5
    assert params["box_length"] == 100.0
    assert params["void_prefix"] == "voids"
    assert params["run_voxelvoids"] is True
    assert params["run_zobov"] is False
