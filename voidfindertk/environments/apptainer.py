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

import shutil
import subprocess
import warnings
import pathlib
from typing import ClassVar


import attrs


from .environment_abc import EnvironmentABC

# =============================================================================
# APPTAINER IMPLEMENTATION
# =============================================================================


@attrs.define()
class Apptainer(EnvironmentABC):

    _image:object = attrs.field() # SingleImage Object

    _container_base:str | pathlib.Path = attrs.field(default=None)
    _app_prefix:str | pathlib.Path = attrs.field(default=None)
    _python_env:str | pathlib.Path = attrs.field(default=None)
    _APPTAINER_EXE: ClassVar[str] = "apptainer"


    @property
    def container_base(self):
        return self._container_base
    @property
    def app_prefix(self):
        return self._app_prefix
    @property
    def python_env(self):
        return self._python_env
    @property
    def APPTAINER_EXE(self):
        return self._APPTAINER_EXE
    @property
    def image(self):
        return self._image
    

    def __attrs_post_init__(self):
        if not shutil.which(Apptainer._APPTAINER_EXE):
            warnings.warn(
                "Apptainer doesn't seem to be installed in the target system, "
                "program execution might not work"
            )
        self._container_base = pathlib.Path(self._image.filepath)

        self._app_prefix = (
        pathlib.Path(
        self._image.container_exe_path
        ) if self._image.container_exe_path is not None else None
        )

        self._python_env = (
        pathlib.Path(
            self._image.container_python_path
        ) if self._image.container_python_path is not None else None
            )

    def run(self, exe, *, args=None, env=None, working_dir=None):

        exe_realpath = (
            f"{self._app_prefix}/{exe}"
            if self._app_prefix
            else exe
        )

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
        
    def mpirun(self, exe, mpi=("mpirun", "-np", "2"), *, args=None, env=None, working_dir=None):

        exe_realpath = (
            f"{self._app_prefix}/{exe}"
            if self._app_prefix
            else exe
        )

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
