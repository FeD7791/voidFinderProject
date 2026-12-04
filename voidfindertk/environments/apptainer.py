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
import pathlib
import shutil
import subprocess
import warnings
from typing import ClassVar

import attrs

from .environment_abc import EnvironmentABC

# =============================================================================
# APPTAINER IMPLEMENTATION
# =============================================================================


@attrs.define()
class Apptainer(EnvironmentABC):
    """Apptainer environment.

    Runs programs inside an Apptainer container image, binding the
    working directory into the container.

    Parameters
    ----------
    image : SingleImage
        Image to run. Its ``container_exe_path`` and
        ``container_python_path`` set ``app_prefix`` and ``python_env``.
    """

    _image: object = attrs.field()  # SingleImage Object

    _container_base: str | pathlib.Path = attrs.field(default=None)
    _app_prefix: str | pathlib.Path = attrs.field(default=None)
    _python_env: str | pathlib.Path = attrs.field(default=None)
    _APPTAINER_EXE: ClassVar[str] = "apptainer"

    @property
    def container_base(self):
        """Return the ``container_base`` attribute."""
        return self._container_base

    @property
    def app_prefix(self):
        """Return the ``app_prefix`` attribute."""
        return self._app_prefix

    @property
    def python_env(self):
        """Return the ``python_env`` attribute."""
        return self._python_env

    @property
    def APPTAINER_EXE(self):  # noqa: N802
        """Return the name of the Apptainer executable."""
        return self._APPTAINER_EXE

    @property
    def image(self):
        """Return the ``image`` attribute."""
        return self._image

    def __attrs_post_init__(self):
        """Finish the initialization after the attrs ``__init__``."""
        if not shutil.which(Apptainer._APPTAINER_EXE):
            warnings.warn(
                "Apptainer doesn't seem to be installed in the target system, "
                "program execution might not work"
            )
        self._container_base = pathlib.Path(self._image.filepath)

        self._app_prefix = (
            pathlib.Path(self._image.container_exe_path)
            if self._image.container_exe_path is not None
            else None
        )

        self._python_env = (
            pathlib.Path(self._image.container_python_path)
            if self._image.container_python_path is not None
            else None
        )

    def run(self, exe, *, args=None, env=None, working_dir=None):
        """Run a program inside the container with ``apptainer run``.

        Parameters
        ----------
        exe : str
            Name of the executable, relative to ``app_prefix`` if set.
        args : list, optional
            Command-line arguments to pass to the executable.
        env : dict, optional
            Environment variables for the subprocess.
        working_dir : pathlike, optional
            Working directory, bound into the container.
        """
        exe_realpath = f"{self._app_prefix}/{exe}" if self._app_prefix else exe

        args = args if args else []

        command = [
            Apptainer._APPTAINER_EXE,
            "run",
        ]

        if working_dir is not None:
            working_dir = pathlib.Path(working_dir).resolve()
            command += ["--bind", f"{working_dir}:{working_dir}"]

        command += [
            str(self._container_base.resolve()),
            exe_realpath,
            *map(str, args),
        ]

        subprocess.run(
            command,
            env=env,
            cwd=working_dir,
            check=True,
        )

    def mpirun(
        self,
        exe,
        mpi=None,
        *,
        args=None,
        num_procs=None,
        num_cores=None,
        env=None,
        working_dir=None,
    ):
        """Run an MPI-enabled executable inside the container.

        Same interface as ``Host.mpirun``, so finders can call either.

        Parameters
        ----------
        exe : str
            Name of the MPI-enabled executable to run.
        mpi : sequence of str, optional
            Full MPI launcher prefix, e.g. ``("mpiexec", "-n", "4")``.
            Cannot be combined with ``num_procs``.
        args : list of str, optional
            Command-line arguments to pass to the executable.
        num_procs : int, optional
            Number of MPI processes (``mpirun -np num_procs``). Defaults
            to 2 when neither ``mpi`` nor ``num_procs`` is given.
        num_cores : int, optional
            Number of OpenMP threads per process (``OMP_NUM_THREADS``).
        env : dict, optional
            Environment variables for the subprocess.
        working_dir : pathlike, optional
            Working directory, bound into the container.
        """
        if mpi is not None and num_procs is not None:
            raise ValueError("Give either 'mpi' or 'num_procs', not both.")
        if mpi is None:
            mpi = ("mpirun", "-np", str(num_procs if num_procs else 2))

        if num_cores:
            subenv = os.environ.copy()
            if env:
                subenv.update(env)
            subenv["OMP_NUM_THREADS"] = str(num_cores)
            env = subenv

        exe_realpath = f"{self._app_prefix}/{exe}" if self._app_prefix else exe

        args = args if args else []

        command = [
            Apptainer._APPTAINER_EXE,
            "exec",
        ]

        if working_dir is not None:
            working_dir = pathlib.Path(working_dir).resolve()
            command += ["--bind", f"{working_dir}:{working_dir}"]

        command += [
            str(self._container_base.resolve()),
            *mpi,
            exe_realpath,
            *map(str, args),
        ]

        subprocess.run(
            command,
            env=env,
            cwd=working_dir,
            check=True,
        )

    def python(
        self,
        exe,
        *,
        args=None,
        env=None,
        working_dir=None,
    ):
        """Run a python script with the container python interpreter.

        Uses ``apptainer exec`` so the script runs in the bound working
        directory.

        Parameters
        ----------
        exe : str or pathlike
            Script to run, relative to ``app_prefix`` if set.
        args : list, optional
            Command-line arguments to pass to the script.
        env : dict, optional
            Environment variables for the subprocess.
        working_dir : pathlike, optional
            Working directory, bound into the container.
        """
        exe_realpath = str(self._app_prefix / exe) if self._app_prefix else exe
        args = args if args else []

        # 'exec' skips the image runscript (which may 'cd' to a read-only
        # directory), so the program runs in the bound working directory.
        command = [
            Apptainer._APPTAINER_EXE,
            "exec",
        ]

        if working_dir is not None:
            working_dir = pathlib.Path(working_dir).resolve()
            command += [
                "--bind",
                f"{working_dir}:{working_dir}",
                "--pwd",
                str(working_dir),
            ]

        command += [
            str(self._container_base),
            self._python_env / "python",
            exe_realpath,
            *args,
        ]

        subprocess.run(
            command,
            env=env,
            cwd=working_dir,
            check=True,
        )
