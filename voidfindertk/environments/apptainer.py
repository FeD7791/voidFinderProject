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
import subprocess
import warnings
import shutil

from ..core import EnvironmentABC
from ..utils.images_manager import get_or_fetch_from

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

        self._container_base = container_path
        self._app_base = app_prefix

    @staticmethod
    def from_url(url, out_path, app_prefix=None, sig_check=True):
        """Create an apptainer image from a remote URL.

        Parameters
        ----------
        url : str
            The url to fetch the image from.
        out_path : pathlike
            Destination path to store the downloaded image.
        app_prefix : pathlike, optional
            If present, the path of a directory that contains the executable
            inside the container. If not present, assumes executables are
            already accessible by the container.
        sig_check : bool, optional
            If present, attempt to fetch a sig file from the same source and
            check the validity of the recently downloaded image.
        """

        stored_path = get_or_fetch_from(out_path, url, sig_check=sig_check)

        return Apptainer(stored_path, app_prefix)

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
        )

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
        )
