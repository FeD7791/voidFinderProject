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

"""Pylians wrapper functionalities."""

# =============================================================================
# IMPORTS
# =============================================================================
import configparser
import pathlib


import numpy as np

# =============================================================================
# WRAPPER
# =============================================================================


def build_configuration_file(
    *,
    # File params
    boxsize,
    grid_voxels,
    mass_assigment_scheme,
    threshold,
    threads1,
    threads2,
    void_field,
    # Output dir
    output_filename,
):
    """Write the INI configuration file read by ``_run_pylians.py``.

    Parameters
    ----------
    boxsize : float
        Size of the periodic box.
    grid_voxels : int
        Number of grid cells per side.
    mass_assigment_scheme : str
        Mass assignment scheme used to build the density field.
    threshold : float
        Density contrast threshold of the void finder.
    threads1, threads2 : int
        Number of threads passed to ``void_library.void_finder``.
    void_field : bool
        Whether the void finder computes the void field.
    output_filename : str or pathlib.Path
        Path of the configuration file to write.
    """
    output_filename = pathlib.Path(output_filename)
    config = configparser.ConfigParser()

    config["grid"] = {
        "boxsize": boxsize,
        "grid_voxels": grid_voxels,
        "mass_assignment_scheme": mass_assigment_scheme,
    }

    config["void_finder"] = {
        "threshold": threshold,
        "threads1": threads1,
        "threads2": threads2,
        "void_field": void_field,
    }

    with open(output_filename, "w") as f:
        config.write(f)


def save_xyz(xyz, output_filename):
    """Save tracer positions to a text file."""
    np.savetxt(output_filename, xyz)


def save_radius(radius, output_filename):
    """Save the input void radii to a text file."""
    np.savetxt(output_filename, radius)
