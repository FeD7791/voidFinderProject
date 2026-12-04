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

"""Host environment API."""

# =============================================================================
# IMPORTS
# =============================================================================

import os
import subprocess
from functools import wraps
from pathlib import Path

from .environment_abc import EnvironmentABC

# =============================================================================
# UTILS
# =============================================================================


def process_log(environment_fn):
    """Redirect stdout and stderr of an environment call to a log file.

    The decorated function must be called with a ``working_dir`` keyword
    argument; the output is written to ``working_dir/log.txt``.

    Parameters
    ----------
    environment_fn : callable
        Function to decorate.

    Returns
    -------
    callable
        Wrapped function.
    """

    @wraps(environment_fn)
    def wrapper(*args, **kwargs):

        working_dir = kwargs["working_dir"]
        log_file = Path(working_dir) / "log.txt"

        with open(log_file, "w") as f:

            stdout_fd = os.dup(1)
            stderr_fd = os.dup(2)

            os.dup2(f.fileno(), 1)
            os.dup2(f.fileno(), 2)

            try:
                return environment_fn(*args, **kwargs)

            finally:
                os.dup2(stdout_fd, 1)
                os.dup2(stderr_fd, 2)

                os.close(stdout_fd)
                os.close(stderr_fd)

    return wrapper


# =============================================================================
# HOST IMPLEMENTATION
# =============================================================================


class Host(EnvironmentABC):
    """Host environment.

    Handles execution against the host OS.

    Parameters
    ----------
    prefix : pathlike, optional
        If present, the path of a directory that contains
        the executable. If not present, assumes executables
        are already accessible by the OS.

    Exceptions
    ----------
    ValueError if `prefix` is not a valid directory.
    """

    def __init__(self, prefix=None, python_env=None):
        base = Path(prefix) if prefix else None
        python_env = Path(python_env) if python_env else None

        if base and not base.is_dir():
            raise ValueError(f"'{prefix}' is not a valid directory")
        elif python_env and not python_env.is_dir():
            raise ValueError(f"'{python_env}' is not a valid directory")
        self._base = base
        self._python_env = python_env

    @process_log
    def run(self, exe, *, args=None, env=None, working_dir=None):
        """Run a single process on the host system.

        Parameters
        ----------
        exe : str
            Name of the executable to run.
        args : list of str, optional
            Command-line arguments to pass to the executable.
        env : dict, optional
            Environment variables to set for the subprocess.
        working_dir : pathlike, optional
            Working directory from which to execute the command.

        Returns
        -------
        None
        """
        exe_realpath = str(self._base / exe) if self._base else exe
        args = args if args else []

        subprocess.run(
            [exe_realpath, *args], env=env, cwd=working_dir, check=True
        )

    @process_log
    def mpirun(
        self,
        exe,
        *,
        args=None,
        num_procs=None,
        num_cores=None,
        env=None,
        working_dir=None,
    ):
        """Run an MPI-enabled executable on the host system.

        Parameters
        ----------
        exe : str
            Name of the MPI-enabled executable to run.
        args : list of str, optional
            Command-line arguments to pass to the executable.
        num_procs : int, optional
            Number of MPI processes to launch. Defaults to 1.
        num_cores : int, optional
            Number of OpenMP threads per process. Defaults to 1.
        env : dict, optional
            Additional environment variables to set for the subprocess.
        working_dir : pathlike, optional
            Working directory from which to execute the command.

        Returns
        -------
        None
        """
        args = args if args else []
        num_procs = num_procs if num_procs else 1
        num_cores = num_cores if num_cores else 1

        subenv = os.environ.copy()
        if env:
            subenv.update(env)
        subenv["OMP_NUM_THREADS"] = str(num_cores)

        exe_realpath = str(self._base / exe) if self._base else exe

        subprocess.run(
            ["mpirun", "-np", str(num_procs), exe_realpath, *args],
            env=subenv,
            cwd=working_dir,
            check=True,
        )

    # @process_log
    def python(self, exe, *, args=None, env=None, working_dir=None):
        """Run a python script with the python of ``python_env``.

        Parameters
        ----------
        exe : str
            Script to run, relative to ``prefix`` if set.
        args : list of str, optional
            Command-line arguments to pass to the script.
        env : dict, optional
            Environment variables to set for the subprocess.
        working_dir : pathlike, optional
            Working directory from which to execute the command.
        """
        exe_realpath = str(self._base / exe) if self._base is not None else exe
        args = args if args else []
        subprocess.run(
            [self._python_env / "python", exe_realpath, *args],
            env=env,
            cwd=working_dir,
            check=True,
        )
