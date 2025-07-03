#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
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

from configparser import ConfigParser
import os
import pathlib

import numpy as np

import pandas as pd

import sh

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
    auxfiles,
    rawpopfile,
    pairsfile,
    boxsize,
    densth,
    minradius,
    maxradius,
    massmin,
    eps,
    # Directory path to place the file
    path,
):
    """
    Builds configuration file with void run parameters.

    Generates the configuration file with the parameters to run the void
    finder in the desired path.

    Parameters
    ----------
    trsfile : str
        Input tracer file.
    filefmt : str
        File format options: "ASCII", "STREAM", "HDF5",
        "HDF5_SUBFIND_GROUPS", "HDF5_SUBFIND_SUBHALOS", "GADGET1",
        "GADGET2", "GADGET4_TYPE1".
    num_file : str
        Number of files for the tracer catalogue, especially important for
        Gadget outputs.
    sphfile : str
        Output Spherical voids catalogue.
    popfile : str
        Output Popcorn voids catalogue (after cleaning overlaps).
    auxfiles : str
        Whether to use auxiliary files: {"true", "false"}.
    rawpopfile : str
        File with Popcorn voids before cleaning overlaps.
    pairsfile : str
        File with pairs of touching Popcorn voids.
    boxsize : str
        Length of the box in the same units as the tracer input file
        (required only for ASCII inputs, otherwise ignored).
    densth : str
        Integrated density threshold for identification.
    minradius : str
        Minimal radii allowed for a sphere member in input units.
    maxradius : str
        Maximal radii allowed for a sphere member in input units.
    massmin : str
        Minimal halo mass allowed (set to 0 if not applicable).
    eps : str
        Obsolete flag; do not modify.
    path : pathlib.Path
        Path where the file will be generated.
    """
    config = ConfigParser(allow_no_value=True)
    config.optionxform = str
    config.add_section("INPUT_PARAMS")
    config.set("INPUT_PARAMS", "TRSFILE", trsfile)
    config.set("INPUT_PARAMS", "FILEFMT", filefmt)
    config.set("INPUT_PARAMS", "NUM_FILE", num_file)
    config.set("INPUT_PARAMS", "SPHFILE", sphfile)
    config.set("INPUT_PARAMS", "POPFILE", popfile)
    config.set("INPUT_PARAMS", "AUXFILES", auxfiles)
    config.set("INPUT_PARAMS", "RAWPOPFILE", rawpopfile)
    config.set("INPUT_PARAMS", "PAIRSFILE", pairsfile)
    config.set("INPUT_PARAMS", "BOXSIZE", boxsize)
    config.set("INPUT_PARAMS", "DENSTH", densth)
    config.set("INPUT_PARAMS", "MINRADIUS", minradius)
    config.set("INPUT_PARAMS", "MAXRADIUS", maxradius)
    config.set("INPUT_PARAMS", "MASSMIN", massmin)
    config.set("INPUT_PARAMS", "EPS", eps)

    with open(path, "w") as configfile:
        config.write(configfile)


def popcorn_svf_input_data_builder(*, box, file_path):
    """
    Generates input file from box in the desired file path.

    Parameters
    ----------
    box : Box
        Box object containing the tracers and their properties.
    file_path : pathlib.Path
        File path to place the generated input file.
    """
    # Pre processing
    df = pd.DataFrame(
        np.array(
            [
                np.ravel(box.m),  # This is log of Msun
                np.ravel(box.arr_.x),
                np.ravel(box.arr_.y),
                np.ravel(box.arr_.z),
                np.ravel(box.arr_.vx),
                np.ravel(box.arr_.vy),
                np.ravel(box.arr_.vz),
            ]
        ).T
    )

    df.columns = ["m", "x", "y", "z", "vx", "vy", "vz"]
    df.to_csv(
        file_path,
        sep=" ",
        index=False,
        header=False,  # float_format="%.2f"
    )


def spherical_popcorn_void_finder(
    *, bin_path, conf_file_path, work_dir_path, cores=None
):
    """
    Executes the Popcorn void finder with MPI and OpenMP configuration.

    Parameters
    ----------
    bin_path : str
        Path to the directory containing the Popcorn executable.
    conf_file_path : str
        Path to the configuration file to be used by the Popcorn void finder.
    work_dir_path : str
        Directory path where the command will be executed.
    cores : int | tuple[int, int] | None
        - If None: run without MPI (single process, no threading).
        - If int: number of MPI processes (no OpenMP threading).
        - If tuple: (threads_per_process, num_processes)

    Returns
    -------
    output : str
        The output from the Popcorn command execution.
    """
    # Reference to mpi
    # https://docs.oracle.com/cd/E19356-01/820-3176-10/ExecutingPrograms.html
    mpirun = sh.Command("mpirun")
    svf = sh.Command("svf", search_paths=[bin_path])

    env = os.environ.copy()

    if isinstance(cores, tuple) and len(cores) == 2:
        omp_threads, num_procs = cores
        env["OMP_NUM_THREADS"] = str(omp_threads)
        print(
            f"Running with MPI: {num_procs} processes and {omp_threads} threads per process"
        )
        mpirun(
            "-np",
            str(num_procs),
            "--bind-to",
            "core",
            str(svf),
            f"config={conf_file_path}",
            _cwd=work_dir_path,
            _env=env,
            _out=lambda line: print(line, end=""),
            _err_to_out=True,
        )

    elif isinstance(cores, int):
        print(f"Running with MPI: {cores} processes (no OpenMP threading)")
        mpirun(
            "-np",
            str(cores),
            "--bind-to",
            "core",
            str(svf),
            f"config={conf_file_path}",
            _cwd=work_dir_path,
            _out=lambda line: print(line, end=""),
            _err_to_out=True,
        )

    else:
        print("Running without MPI or OpenMP")
        svf(
            f"config={conf_file_path}",
            _cwd=work_dir_path,
            _out=lambda line: print(line, end=""),
            _err_to_out=True,
        )



# =============================================================================
# APPTAINER
# =============================================================================
class SphericalAPT:
    svf = pathlib.Path("/app/popcorn_void_finder/")



# def spherical_popcorn_void_finder_apptainer(
#     *, bin_path, conf_file_path, work_dir_path, cores=None
# ):
#     apptainer = sh.Command("apptainer")
#     apptainer_exec = apptainer.bake(
#         "exec",
#         str(bin_path),
#         str(str(SphericalAPT.svf/"svf")),
#         f"config={conf_file_path}"
#         )

#     # Set openmpi
#     omp_threads, num_procs = cores
#     env = os.environ.copy()
#     env["OMP_NUM_THREADS"] = str(omp_threads)

#     # Run SVF
#     apptainer_exec(
#         "-np",
#         str(num_procs),
#         "--bind-to",
#         "core",
#         str(str(SphericalAPT.svf/"svf")),
#         f"config={conf_file_path}",
#         _cwd=work_dir_path,
#         _out=lambda line: print(line, end=""),
#         _err_to_out=True,
#     )
def spherical_popcorn_void_finder_apptainer(*, bin_path, conf_file_path, work_dir_path, cores):
    """
    Run the Spherical Popcorn Void Finder inside an Apptainer container with MPI and OpenMP.

    Parameters
    ----------
    bin_path : Path or str
        Path to the Apptainer image (.sif).
    conf_file_path : Path or str
        Path to the SVF config file.
    work_dir_path : Path or str
        Working directory.
    cores : tuple (omp_threads, num_procs)
        OpenMP threads and number of MPI processes.
    """
    apptainer = sh.Command("apptainer")

    omp_threads, num_procs = cores

    # Set OMP_NUM_THREADS for subprocesses
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)

    # Run everything inside the container
    apptainer.exec(
        str(bin_path),
        "mpirun",
        "-np", str(num_procs),
        "--bind-to", "core",
        str(SphericalAPT.svf/"svf"),
        f"config={conf_file_path}",
        _cwd=work_dir_path,
        _out=lambda line: print(line, end=""),
        _err_to_out=True,
        _env=env,
    )