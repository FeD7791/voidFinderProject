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

"""Tests for voidfindertk.versus._wrapper."""

# =============================================================================
# IMPORTS
# =============================================================================

import json
import pathlib

import numpy as np

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.versus import _wrapper as wrapper

# =============================================================================
# HELPERS
# =============================================================================


def _box(size, shift=0.0, n=100, seed=0):
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, 50, (n, 3)) + shift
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


# =============================================================================
# TESTS
# =============================================================================


def test_box_origin_numeric_size():
    assert wrapper.box_origin(_box(50.0)) == 0.0


def test_box_origin_inferred_size():
    box = _box("infer", shift=12.3)
    origin = wrapper.box_origin(box)
    assert isinstance(origin, float)
    assert origin == float(np.floor(box.xyz_.min()))
    assert 12.0 <= origin <= box.xyz_.min()


def test_save_positions(tmp_path):
    rng = np.random.default_rng(1)
    xyz = rng.uniform(0, 10, (20, 3))
    path = tmp_path / "positions.npy"
    wrapper.save_positions(xyz, path)
    np.testing.assert_array_equal(np.load(path), xyz)


def test_build_params_file(tmp_path):
    params = {
        "boxsize": 200.0,
        "boxcenter": 100.0,
        "radii": [30.0, 20.0],
        "cellsize": 4.0,
        "void_overlap": True,
        "void_merge": 0.9,
        "threads": 2,
    }
    path = tmp_path / "params.json"
    wrapper.build_params_file(str(path), params)
    assert json.loads(path.read_text()) == params
    # indented, human readable
    assert "\n  " in path.read_text()


def test_build_params_file_not_serializable(tmp_path):
    with pytest.raises(TypeError):
        wrapper.build_params_file(tmp_path / "p.json", {"a": object()})


def test_copy_run_script(tmp_path):
    script = wrapper.copy_run_script(str(tmp_path))
    assert script == pathlib.Path(tmp_path) / "_run.py"
    original = pathlib.Path(wrapper.__file__).parent / "_run.py"
    assert script.read_text() == original.read_text()
    # copying again overwrites
    script.write_text("broken")
    wrapper.copy_run_script(tmp_path)
    assert script.read_text() == original.read_text()
