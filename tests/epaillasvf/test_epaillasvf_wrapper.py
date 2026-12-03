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

"""Tests for voidfindertk.epaillasvf._epaillasvf_wrapper."""

# =============================================================================
# IMPORTS
# =============================================================================

import json
import pathlib

import attrs

import pytest

from voidfindertk.environments import Host
from voidfindertk.epaillasvf import EpaillasVF
from voidfindertk.epaillasvf._epaillasvf_wrapper import build_params

# =============================================================================
# CONSTANTS
# =============================================================================

PARAM_KEYS = [
    "tracers_filename",
    "tracers_fileformat",
    "handle",
    "density_threshold",
    "box_size",
    "seeds_method",
    "nseeds",
    "rvoid_max",
    "nthreads",
    "use_weights",
    "nshifts",
    "overlap_factor",
    "ngrid",
]

# =============================================================================
# TESTS
# =============================================================================


def test_build_params_strips_underscores_and_filters():
    params = build_params(
        input_params={
            "_handle": "run",
            "_density_threshold": 0.2,
            "box_size": 100.0,
            "_env": object(),
            "_workdir": pathlib.Path("/somewhere"),
            "unknown": 3,
        }
    )
    assert params == {
        "handle": "run",
        "density_threshold": 0.2,
        "box_size": 100.0,
    }


def test_build_params_paths_to_str():
    params = build_params(
        input_params={"_tracers_filename": pathlib.Path("a") / "b.dat"}
    )
    assert params == {"tracers_filename": str(pathlib.Path("a") / "b.dat")}
    assert isinstance(params["tracers_filename"], str)


def test_build_params_keeps_none_and_order():
    params = build_params(
        input_params={"_ngrid": None, "_nseeds": None, "_nthreads": 2}
    )
    assert list(params) == ["ngrid", "nseeds", "nthreads"]
    assert params["ngrid"] is None


def test_build_params_empty():
    assert build_params(input_params={}) == {}


def test_build_params_from_finder(tmp_path):
    finder = EpaillasVF(
        workdir=tmp_path,
        environment=Host(),
        seeds_method="uniform",
        nseeds=10,
        rvoid_max=30,
    )
    # set by preprocess in a real run
    finder._tracers_filename = tmp_path / "tracers.dat"
    finder._box_size = 50.0

    params = build_params(input_params=attrs.asdict(finder))
    assert sorted(params) == sorted(PARAM_KEYS)
    assert params["tracers_filename"] == str(tmp_path / "tracers.dat")
    assert params["box_size"] == 50.0
    assert params["seeds_method"] == "uniform"
    assert params["nseeds"] == 10
    assert params["rvoid_max"] == 30.0
    assert params["tracers_fileformat"] == "ascii"
    # passed to _run.py as json
    assert json.loads(json.dumps(params)) == params


def test_build_params_requires_mapping():
    with pytest.raises(AttributeError):
        build_params(input_params=[("handle", "x")])
