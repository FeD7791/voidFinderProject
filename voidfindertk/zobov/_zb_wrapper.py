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

"""Wrapper functions for the ZOBOV void finder."""

# =============================================================================
# IMPORTS
# =============================================================================
import ctypes
import itertools

import numpy as np


def write_input(*, box, path_executable, raw_file_path, txt_file_path):
    """Generate input files for the ZOBOV void finder from the Box object.

    Create the position file used in the ZOBOV void finder from the input
    Box object of tracers.

    This function generates a position file containing the positions of
    all particles. By default, this is a Fortran 77-formatted file,
    structured as follows:

    open(unit=1, file=outname, form='unformatted')
    write(1) num_particles
    write(1) (x(i),i=1,num_particles)
    write(1) (y(i),i=1,num_particles)
    write(1) (z(i),i=1,num_particles)
    close(1)

    The module will create two files:
        "tracers_zobov.raw": Contains the parsed raw contents of the Box
        object and is used to run the ZOBOV finder.
        "tracers_zobov.txt": Contains the same data in ASCII format for
        better readability.

    Parameters
    ----------
    box : object
        Input box object containing x, y, z, vx, vy, vz, and m.
    path_executable : str
        Path to the executable file.
    raw_file_path : str
        Path to the raw file output directory.
    txt_file_path : str
        Path to the text file output directory.

    Returns
    -------
    None
    """
    # Create input binary files for Zobov finder

    # Declare library path
    clibrary = ctypes.CDLL(str(path_executable), mode=ctypes.RTLD_GLOBAL)

    # Create Input Pointers for x,y,z
    arr_pointer = 3 * [
        np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=["CONTIGUOUS"])
    ]

    # Declare Input Pointers type
    clibrary.c_binary_writter.argtypes = arr_pointer + [
        ctypes.c_int,
        ctypes.c_char_p,
        ctypes.c_char_p,
    ]

    # Fill Input
    clibrary.c_binary_writter(
        box.arr_.x,
        box.arr_.y,
        box.arr_.z,
        # box.vx,
        # box.vy,
        # box.vz,
        # box.m,
        len(box),
        str(raw_file_path).encode("utf-8"),
        str(txt_file_path).encode("utf-8"),
    )


def generate_division_combinations(numdiv):
    """Generate all (b0, b1, b2) combinations for a given number of divisions.

    Parameters
    ----------
        numdiv (int): number of divisions in each of the 3 dimensions
        (must be >= 2)

    Returns
    -------
        list of tuple: all (b0, b1, b2) index combinations
    """
    if numdiv < 2:
        raise ValueError("numdiv must be >= 2")

    return list(itertools.product(range(numdiv), repeat=3))
