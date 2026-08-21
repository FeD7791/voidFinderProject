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

"""Apptainer environment API."""

# =============================================================================
# IMPORTS
# =============================================================================

import os
import shutil
import subprocess
import warnings
import pathlib

from .environment_abc import EnvironmentABC
from ..utils import images_manager
from .environment_utils import process_log

# =============================================================================
# APPTAINER IMPLEMENTATION
# =============================================================================


class Apptainer(EnvironmentABC):
    """Apptainer environment.

    Handles container-base execution with the use of Apptainer.

    Parameters
    ----------
    container_path : pathlike
        Full path to the location of the container, which is usually a
        '.sif' file.
    app_prefix : pathlike, optional
        If present, the path of a directory that contains the executable
        inside the container. If not present, assumes executables are
        already accessible by the container.

    Warnings
    --------
    UserWarning when an apptainer executable isn't found in the system.
    """

    _APPTAINER_EXE = "apptainer"

    def __init__(self, container_path, app_prefix=None):
        if not shutil.which(Apptainer._APPTAINER_EXE):
            warnings.warn(
                "Apptainer doesn't seem to be installed in the target system, "
                "program execution might not work"
            )

        self._container_base = pathlib.Path(container_path)
        self._app_base = pathlib.Path(app_prefix) if app_prefix is not None else None

    @staticmethod
    def vft_current_release(app_prefix=None, *, sig_check=True):
        """Create an apptainer image based on the current release of the
        toolkit.

        Parameters
        ----------
        app_prefix : pathlike, optional
            If present, the path of a directory that contains the executable
            inside the container. If not present, assumes executables are
            already accessible by the container.
        sig_check : bool, optional
            If present, attempt to fetch a sig file from the same source and
            check the validity of the recently downloaded image.
        """
        release_path = images_manager.fetch_current_release(
            sig_check=sig_check
        )

        return Apptainer(release_path, app_prefix)
    @process_log
    def run(self, exe, *, args=None, env=None, working_dir=None):
        """
        Run a single process inside the Apptainer container.

        Parameters
        ----------
        exe : str
            Name of the executable to run inside the container.
        args : list of str, optional
            Command-line arguments to pass to the executable.
        env : dict, optional
            Environment variables to set for the subprocess.
        working_dir : pathlike, optional
            Host-side working directory from which to run the container.

        Returns
        -------
        None
        """
        exe_realpath = f"{self._app_base}/{exe}" if self._app_base else exe
        args = args if args else []
        subprocess.run(
            [
                Apptainer._APPTAINER_EXE,
                "run",
                f"{os.path.abspath(self._container_base)}",
                exe_realpath,
                *args,
            ],
            env=env,
            cwd=working_dir,
            check=True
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
        """
        Run a parallel MPI program inside the Apptainer container.

        Parameters
        ----------
        exe : str
            Name of the MPI-enabled executable to run inside the container.
        args : list of str, optional
            Command-line arguments to pass to the executable.
        num_procs : int, optional
            Number of MPI processes to spawn. Defaults to 1.
        num_cores : int, optional
            Number of OpenMP threads per process. Defaults to 1.
        env : dict, optional
            Additional environment variables to set for the subprocess.
        working_dir : pathlike, optional
            Host-side working directory from which to run the container.

        Returns
        -------
        None
        """
        args = args if args else []
        num_procs = num_procs or 1
        num_cores = num_cores or 1

        subenv = os.environ.copy()
        if env:
            subenv.update(env)
        subenv["OMP_NUM_THREADS"] = str(num_cores)

        exe_realpath = f"{self._app_base}/{exe}" if self._app_base else exe

        subprocess.run(
            [
                Apptainer._APPTAINER_EXE,
                "run",
                f"{self._container_base}",
                "mpirun",
                "-np",
                str(num_procs),
                exe_realpath,
                *args,
            ],
            env=subenv,
            cwd=working_dir,
            check=True
        )

    @process_log
    def python(
        self,
        exe,
        *,
        python_env_dir,
        args=None, env=None, working_dir=None
    ):
        python_env_dir = pathlib.Path(python_env_dir)
        exe_realpath = str(self._app_base / exe) if self._app_base else exe
        args = args if args else []

        subprocess.run([
            Apptainer._APPTAINER_EXE, "run", str(self._container_base),
            python_env_dir / "python", exe_realpath, *args
            ], env=env, cwd=working_dir, check=True)
    
