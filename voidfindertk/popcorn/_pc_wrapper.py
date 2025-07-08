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

"""Module for interacting with the Popcorn void finder and related \
utilities."""

# =============================================================================
# IMPORTS
# =============================================================================

import configparser
import os
import pathlib

import sh

# =============================================================================
# FUNCTIONS
# =============================================================================

# Reference:
# https://gitlab.com/dante.paz/popcorn_void_finder#43-popcorn-void-finder


def popcorn_void_finder(
    *, bin_path, conf_file_path, work_dir_path, omp_threads, num_procs
):
    """
    Executes the Popcorn void finder with the specified configuration.

    Parameters
    ----------
    mpi_flags : str
        Flags for MPI configuration (not currently used in the command).
    bin_path : str
        Path to the directory containing the Popcorn executable.
    conf_file_path : str
        Path to the configuration file to be used by the Popcorn void finder.
    work_dir_path : str
        Directory path where the command will be executed.

    Returns
    -------
    output : str
        The output from the Popcorn command execution.
    """
    popcorn = sh.Command("popcorn", search_paths=[bin_path])

    if omp_threads is None and num_procs is None:
        print("Running without MPI")

        # Execute the command to run popcorn
        popcorn(
            f"config={conf_file_path}",
            _cwd=work_dir_path,
            _out=lambda line: print(line, end=""),
            _err_to_out=True,
        )
    else:
        # Set enviroment variables.
        mpirun = sh.Command("mpirun")
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(omp_threads)

        print(
            f"Running with MPI: {num_procs} processes and {omp_threads} \
            threads per process"
        )

        mpirun(
            "-np",
            str(num_procs),
            "--bind-to",
            "core",
            str(popcorn),
            f"config={conf_file_path}",
            _cwd=work_dir_path,
            _out=lambda line: print(line, end=""),
            _err_to_out=True,
            _env=env,
        )


def compute_intersects(*, bin_path, conf_file_path, work_dir_path):
    """
    Executes the compute_intersecs command with the specified configuration.

    Parameters
    ----------
    bin_path : str
        Path to the directory containing the compute_intersecs executable.
    conf_file_path : str
        Path to the configuration file to be used by the compute_intersecs
        command.
    work_dir_path : str
        Directory path where the command will be executed.

    Returns
    -------
    output : str
        The output from the compute_intersecs command execution.
    """
    compute_intersects = sh.Command(
        "compute_intersecs", search_paths=[bin_path]
    )
    # Command will be executed from work_dir_path path.
    compute_intersects(
        f"config={conf_file_path}",
        _cwd=work_dir_path,
        _out=lambda line: print(line, end=""),
        _err_to_out=True,
    )


def clean_duplicates(*, bin_path, conf_file_path, work_dir_path):
    """
    Executes the clean_duplicates command with the specified configuration.

    Parameters
    ----------
    bin_path : str
        Path to the directory containing the clean_duplicates executable.
    conf_file_path : str
        Path to the configuration file to be used by the clean_duplicates
        command.
    work_dir_path : str
        Directory path where the command will be executed.

    Returns
    -------
    output : str
        The output from the clean_duplicates command execution.
    """
    clean_duplicates = sh.Command("clean_duplicates", search_paths=[bin_path])

    clean_duplicates(
        f"config={conf_file_path}",
        _cwd=work_dir_path,
        _out=lambda line: print(line, end=""),
        _err_to_out=True,
    )


def read_and_modify_config(*, config_file_path, section, parameter, new_value):
    """
    Modifies a specified parameter in a configuration file.

    Parameters
    ----------
    config_file_path : str
        Path to the configuration file to be modified.
    section : str
        The section in the configuration file that contains the parameter to
        modify.
    parameter : str
        The parameter within the section that needs to be updated.
    new_value : str
        The new value to set for the specified parameter.

    Returns
    -------
    None
        This function modifies the configuration file in place and does not
        return a value.
    """
    # Create a ConfigParser object
    config = configparser.ConfigParser()
    config.optionxform = str
    # Read the configuration file
    config.read(config_file_path)

    # Check if the section exists
    if not config.has_section(section):
        print(f"Section '{section}' not found in the configuration file.")
        return

    # Check if the parameter exists
    if not config.has_option(section, parameter):
        print(f"Parameter '{parameter}' not found in section '{section}'.")
        return

    # Modify the parameter value
    config.set(section, parameter, new_value)

    # Save the changes back to the configuration file
    with open(config_file_path, "w") as configfile:
        config.write(configfile)


# =============================================================================
# APPTAINER
# =============================================================================
class PopcornAPT:
    popcorn = pathlib.Path("/app/popcorn_void_finder/")


def popcorn_void_finder_apptainer(
    *, bin_path, conf_file_path, work_dir_path, omp_threads, num_procs
):
    """Wrapper for the popcorn executable , executed in apptainer.

    Parameters
    ----------
        bin_path : pathlike object.
            Path to the location of the executable.
        conf_file_path : pathlike object.
            Path to the popcorn configuration file.
        work_dir_path : pathlike object
            Path to the working directory (where files are created and stored.)
        omp_threads : int.
            Number of OMP threads.
        num_procs : int.
            Number of MPI processes.
    """
    # Build the apptainer command
    apptainer = sh.Command("apptainer")

    if omp_threads is None and num_procs is None:
        print("Running without MPI")

        # Execute the command to run popcorn
        apptainer.exec(
            str(bin_path),
            str(PopcornAPT.popcorn / "popcorn"),
            f"config={conf_file_path}",
            _cwd=work_dir_path,
            _out=lambda line: print(line, end=""),
            _err_to_out=True,
        )
    else:
        # Set enviroment variables.
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(omp_threads)

        print(
            f"Running with MPI: {num_procs} processes and {omp_threads} \
            threads per process"
        )

        apptainer.exec(
            str(bin_path),
            "mpirun",
            "-np",
            str(num_procs),
            "--bind-to",
            "core",
            str(PopcornAPT.popcorn / "popcorn"),
            f"config={conf_file_path}",
            _cwd=work_dir_path,
            _out=lambda line: print(line, end=""),
            _err_to_out=True,
            _env=env,
        )


def clean_duplicates_apptainer(*, bin_path, conf_file_path, work_dir_path):
    """Wrapper for the clean_duplicates executable , executed in apptainer.

    Parameters
    ----------
        bin_path : pathlike object.
            Path to the location of the executable.
        conf_file_path : pathlike object.
            Path to the popcorn configuration file.
        work_dir_path : pathlike object
            Path to the working directory (where files are created and stored.)
    """
    apptainer = sh.Command("apptainer")

    apptainer.exec(
        str(bin_path),
        str(PopcornAPT.popcorn / "clean_duplicates"),
        f"config={conf_file_path}",
        _cwd=work_dir_path,
        _out=lambda line: print(line, end=""),
        _err_to_out=True,
    )


def compute_intersects_apptainer(*, bin_path, conf_file_path, work_dir_path):
    """Wrapper for the compute_intersects executable , executed in apptainer.

    Parameters
    ----------
        bin_path : pathlike object.
            Path to the location of the executable.
        conf_file_path : pathlike object.
            Path to the popcorn configuration file.
        work_dir_path : pathlike object
            Path to the working directory (where files are created and stored.)
    """
    apptainer = sh.Command("apptainer")
    apptainer.exec(
        str(bin_path),
        str(PopcornAPT.popcorn / "compute_intersecs"),
        f"config={conf_file_path}",
        _cwd=work_dir_path,
        _out=lambda line: print(line, end=""),
        _err_to_out=True,
    )
