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

"""Script used to run pylians void finder.

Notes
-----
    This script is supposed to be run using a virtual environment with the
    pylians void finder installed and their needed libraries such as -old-
    versions of numpy and others.

    None of the libraries used in this script should be outside of that scope.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import argparse
import configparser
import pathlib
import pickle

import MAS_library as masl  # noqa: N813

import numpy as np

import void_library as vl

# =============================================================================
# SCRIPT
# =============================================================================

FILENAMES = {
    "void_positions": "void_positions.txt",
    "void_input_radius": "void_input_radius.txt",
    "void_output_radius": "void_output_radius.txt",
    "config_file": "config.ini",
    "xyz_arr_filename": "xyz.txt",
    "pylians_voids": "pylians_voids.pkl",
}


def save_files(pylians_vf_void: object, output_dir: pathlib.Path):
    """Save the void positions and radii found by Pylians to text files.

    Parameters
    ----------
    pylians_vf_void : object
        Result of ``void_library.void_finder`` (with ``void_pos`` and
        ``void_radius`` attributes).
    output_dir : pathlib.Path
        Directory where the files are written.
    """
    position = pylians_vf_void.void_pos
    radius = pylians_vf_void.void_radius

    np.savetxt(output_dir / FILENAMES["void_positions"], position)
    np.savetxt(output_dir / FILENAMES["void_output_radius"], radius)


def build_grid(
    *,
    xyz: np.ndarray,
    boxsize=float,
    grid_voxels=int,
    mass_assigment_scheme: str,
):
    """Build the density contrast field of the tracers on a regular grid.

    Parameters
    ----------
    xyz : numpy.ndarray
        Tracer positions, shape ``(n, 3)``.
    boxsize : float
        Size of the periodic box.
    grid_voxels : int
        Number of grid cells per side.
    mass_assigment_scheme : str
        Mass assignment scheme passed to ``MAS_library.MA`` (e.g.
        ``"CIC"``).

    Returns
    -------
    numpy.ndarray
        Density contrast ``delta``, shape
        ``(grid_voxels, grid_voxels, grid_voxels)``.
    """
    # define 3D density field
    delta = np.zeros((grid_voxels, grid_voxels, grid_voxels), dtype=np.float32)

    # construct 3D density field
    masl.MA(
        xyz.astype(np.float32),
        delta,
        boxsize,
        mass_assigment_scheme,
        verbose=True,
    )

    # at this point, delta contains the effective number of particles in
    # each voxel
    # now compute overdensity and density constrast
    delta /= np.mean(delta, dtype=np.float32)
    delta -= 1.0
    return delta


def run_pylians_void_finder(input_files_dir):
    """Run the Pylians void finder on the files of a directory.

    Reads the configuration file, the tracer positions and the input radii
    from ``input_files_dir``, builds the density field, runs
    ``void_library.void_finder`` and saves the void positions and radii in
    the same directory. If ``void_field`` is set, the full result is also
    pickled.

    Parameters
    ----------
    input_files_dir : str or pathlib.Path
        Directory with the input files, also used for the outputs.
    """
    # Read configuration file
    config = configparser.ConfigParser()
    input_files_dir = pathlib.Path(input_files_dir)
    config.read(input_files_dir / FILENAMES["config_file"])

    boxsize = config.getfloat("grid", "boxsize")
    grid_voxels = config.getint("grid", "grid_voxels")
    mas = config.get("grid", "mass_assignment_scheme")

    threshold = config.getfloat("void_finder", "threshold")
    threads1 = config.getint("void_finder", "threads1")
    threads2 = config.getint("void_finder", "threads2")
    void_field = config.getboolean("void_finder", "void_field")

    xyz = np.loadtxt(input_files_dir / FILENAMES["xyz_arr_filename"])
    radius = np.loadtxt(input_files_dir / FILENAMES["void_input_radius"])

    grid = build_grid(
        xyz=xyz,
        boxsize=boxsize,
        grid_voxels=grid_voxels,
        mass_assigment_scheme=mas,
    )

    voids = vl.void_finder(
        grid,
        boxsize,
        threshold,
        radius.astype(np.float32),
        threads1,
        threads2,
        void_field,
    )

    save_files(pylians_vf_void=voids, output_dir=input_files_dir)

    if void_field:
        with open(
            file=input_files_dir / FILENAMES["pylians_voids"], mode="wb"
        ) as file:
            pickle.dump(obj=voids, file=file)


def main():
    """Parse ``--input-dir`` and run the Pylians void finder."""
    # This object is used to read arguments passed by terminal like:
    # python script.py --input-dir /data/files
    parser = argparse.ArgumentParser()

    # We define a mandatory argument input-dir that has to be passed.
    parser.add_argument(
        "--input-dir",
        required=True,
        type=pathlib.Path,
        help="Directory containing input files",
    )
    # This will read the arguments passed by the terminal.
    args = parser.parse_args()

    # And will pass it to our function to run the void finder.
    run_pylians_void_finder(args.input_dir)


# If this file is executed as a script (which we are intend to) just execute
# main()
if __name__ == "__main__":
    main()
