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

"""Test for voidfindertk.svf_popcorn._svf_pc_wrapper."""

# =============================================================================
# IMPORTS
# =============================================================================

import os
import pathlib


import numpy as np


import sh


from voidfindertk.svf_popcorn import _svf_pc_wrapper

# =============================================================================
# TEST WRAPPER APPTAINER
# =============================================================================


# =============================================================================
# TESTS
# =============================================================================


def test_config_file_maker():
    path_this_directory_file = pathlib.Path(os.path.abspath(__file__))
    parameters = {
        "trsfile": "<trsfile>",
        "filefmt": "<filefmt>",
        "num_file": "<num_file>",
        "sphfile": "<sphfile>",
        "popfile": "<popfile>",
        "rawpopfile": "<rawpopfile>",
        "boxsize": "<boxsize>",
        "densth": "<densth>",
        "minradius": "<minradius>",
        "maxradius": "<maxradius>",
        # Directory path to place the file
        "path": str(path_this_directory_file.parents[0] / "vars.conf"),
    }

    # Create config file
    _svf_pc_wrapper.config_file_maker(**parameters)

    # Read the config file
    with open(parameters["path"], "r") as f:
        data = f.readlines()

    readed_parameters = dict(
        [
            (
                line.strip().split("=", 1)[0].strip(),
                line.strip().split("=", 1)[1].strip(),
            )
            for line in data
        ]
    )

    # Delete file
    sh.rm(parameters["path"])

    # Keys written by config_file_maker for each parameter.
    keys = {
        "trsfile": "TracerFile",
        "filefmt": "TracerFormat",
        "num_file": "NumFiles",
        "sphfile": "SphFile",
        "popfile": "PopFile",
        "rawpopfile": "RawpopFile",
        "boxsize": "Boxsize",
        "densth": "DensityThreshold",
        "minradius": "MinRadius",
        "maxradius": "MaxRadius",
    }
    parameters.pop("path")
    expected = {keys[key]: value for key, value in parameters.items()}

    assert readed_parameters == expected


def test_popcorn_svf_input_data_builder(mkbox, tmp_path):
    box = mkbox(seed=42)
    file_path = tmp_path / "trsfile.dat"

    _svf_pc_wrapper.popcorn_svf_input_data_builder(
        box=box, file_path=file_path
    )

    # Columns: unit mass, x, y, z and null velocities
    data = np.loadtxt(file_path)
    assert data.shape == (len(box), 7)
    np.testing.assert_array_equal(data[:, 0], 1.0)
    np.testing.assert_allclose(data[:, 1:4], box.xyz_, atol=1e-5)
    np.testing.assert_array_equal(data[:, 4:], 0.0)
