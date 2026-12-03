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

"""Tests for voidfindertk.pylians._pylians_vf_wrapper."""

# =============================================================================
# IMPORTS
# =============================================================================

import configparser

import numpy as np

import pytest

from voidfindertk.pylians import _pylians_vf_wrapper as wrapper

# =============================================================================
# HELPERS
# =============================================================================

PARAMS = {
    "boxsize": 250.0,
    "grid_voxels": 128,
    "mass_assigment_scheme": "PCS",
    "threshold": -0.75,
    "threads1": 3,
    "threads2": 2,
    "void_field": True,
}


# =============================================================================
# TESTS
# =============================================================================


def test_build_configuration_file(tmp_path):
    path = tmp_path / "config.ini"
    wrapper.build_configuration_file(**PARAMS, output_filename=str(path))

    config = configparser.ConfigParser()
    assert config.read(path) == [str(path)]
    assert config.sections() == ["grid", "void_finder"]
    assert dict(config["grid"]) == {
        "boxsize": "250.0",
        "grid_voxels": "128",
        "mass_assignment_scheme": "PCS",
    }
    assert dict(config["void_finder"]) == {
        "threshold": "-0.75",
        "threads1": "3",
        "threads2": "2",
        "void_field": "True",
    }
    # values as read by _run_pylians.py
    assert config.getfloat("grid", "boxsize") == 250.0
    assert config.getint("grid", "grid_voxels") == 128
    assert config.getboolean("void_finder", "void_field") is True


def test_build_configuration_file_false_field(tmp_path):
    path = tmp_path / "config.ini"
    wrapper.build_configuration_file(
        **{**PARAMS, "void_field": False}, output_filename=path
    )
    config = configparser.ConfigParser()
    config.read(path)
    assert config.getboolean("void_finder", "void_field") is False


def test_build_configuration_file_keyword_only(tmp_path):
    with pytest.raises(TypeError):
        wrapper.build_configuration_file(*PARAMS.values(), tmp_path / "c")


def test_save_xyz(tmp_path):
    rng = np.random.default_rng(0)
    xyz = rng.uniform(0, 10, (20, 3))
    wrapper.save_xyz(xyz, tmp_path / "xyz.txt")
    np.testing.assert_allclose(np.loadtxt(tmp_path / "xyz.txt"), xyz)


def test_save_radius(tmp_path):
    radius = np.arange(5, 60, 1, dtype=np.float32)
    wrapper.save_radius(radius, tmp_path / "r.txt")
    out = np.loadtxt(tmp_path / "r.txt")
    assert out.shape == radius.shape
    np.testing.assert_allclose(out, radius)
