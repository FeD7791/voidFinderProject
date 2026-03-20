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
import argparse
import configparser
import pathlib


import attrs 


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
        output_filename
        ):

    output_filename = pathlib.Path(output_filename)
    config = configparser.ConfigParser()


    config["grid"] = {
        "boxsize": boxsize,
        "grid_voxels": grid_voxels,
        "mass_assignment_scheme": mass_assigment_scheme
    }

    config["void_finder"] = {
        "threshold": threshold,
        "threads1": threads1,
        "threads2": threads2,
        "void_field": void_field
    }

    with open(output_filename, "w") as f:
        config.write(f)



def save_xyz(xyz, output_filename):
    np.savetxt(output_filename, xyz)

def save_radius(radius, output_filename):
    np.savetxt(output_filename, radius)

def save_files(pylians_vf_void:object, output_filename:pathlib.Path):

    position = pylians_vf_void.void_pos
    radius = pylians_vf_void.void_radius

    np.savetxt(position, output_filename)
    np.savetxt(radius, output_filename)



