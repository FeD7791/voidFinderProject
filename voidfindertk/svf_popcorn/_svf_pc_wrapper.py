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

"""Module for interacting with the SVF Popcorn void finder and related\
utilities."""

# =============================================================================
# IMPORTS
# =============================================================================
import numpy as np

# =============================================================================
# DOCS
# =============================================================================


def config_file_maker(
    *,
    # Parameters
    trsfile,
    filefmt,
    num_file,
    sphfile,
    popfile,
    rawpopfile,
    boxsize,
    densth,
    minradius,
    maxradius,
    # Directory path to place the file
    path,
):
    """Builds configuration file with void run parameters.

    Generates the configuration file (``Key=value`` lines) with the
    parameters to run the Popcorn void finder executables (``pvf.svf``,
    ``pvf.popcorn`` and ``pvf.cleanpop``) in the desired path.

    Parameters
    ----------
    trsfile : str
        Input tracer file (``TracerFile``).
    filefmt : str
        Tracer file format (``TracerFormat``), e.g. "ASCII", "STREAM",
        "GADGET4_HDF5".
    num_file : str
        Number of files for the tracer catalogue (``NumFiles``), only used
        in multifile formats.
    sphfile : str
        Output spherical voids catalogue (``SphFile``).
    popfile : str
        Output Popcorn voids catalogue after cleaning intersections
        (``PopFile``).
    rawpopfile : str
        Output Popcorn voids catalogue before cleaning intersections
        (``RawpopFile``).
    boxsize : str
        Length of the box in the same units as the tracer input file
        (``Boxsize``, required only for ASCII inputs).
    densth : str
        Integrated density threshold for identification
        (``DensityThreshold``).
    minradius : str
        Minimal radius allowed for a spherical void / member sphere in
        input units (``MinRadius``).
    maxradius : str
        Maximal radius allowed for a spherical void / member sphere in
        input units (``MaxRadius``).
    path : pathlib.Path
        Path where the file will be generated.
    """
    config = {
        "TracerFile": trsfile,
        "TracerFormat": filefmt,
        "NumFiles": num_file,
        "Boxsize": boxsize,
        "SphFile": sphfile,
        "PopFile": popfile,
        "RawpopFile": rawpopfile,
        "DensityThreshold": densth,
        "MinRadius": minradius,
        "MaxRadius": maxradius,
    }

    with open(path, "w") as configfile:
        for key, value in config.items():
            configfile.write(f"{key}={value}\n")


def popcorn_svf_input_data_builder(*, box, file_path):
    """Generates input file from box in the desired file path.

    Parameters
    ----------
    box : Box
        Box object containing the tracers and their properties.
    file_path : pathlib.Path
        File path to place the generated input file.
    """
    xyz = box.xyz_

    xyz_m = np.column_stack((xyz, np.ones(len(box))))

    xyz_m = np.hstack((xyz_m[:, -1][:, None], xyz_m[:, :-1]))

    xyz_m = np.column_stack((xyz_m, np.zeros((len(xyz_m), 3))))

    np.savetxt(
        file_path,
        xyz_m,
        fmt=[
            "%20.5f",
            "%20.5f",
            "%20.5f",
            "%20.5f",
            "%20.5f",
            "%20.5f",
            "%20.5f",
        ],
    )
