#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

"""Enviroments module."""

# =============================================================================
# IMPORTS
# =============================================================================

import pathlib


from abc import ABC, abstractmethod

import attrs

import sh


from .images_manager import get_or_fetch_from

# =============================================================================
# FUNCTIONS
# =============================================================================

@attrs.define(frozen=True)
class ResourcesAPT:
    url = attrs.field(
        default="https://iate.oac.uncor.edu/~aschachner/vft-images/",
        )
    
    zobov = attrs.field(default="/app/voboz1.2/src/", converter=pathlib.Path)
    popcorn = attrs.field(default="/app/popcorn_void_finder/", converter=pathlib.Path)


def valid_dir_validator(path):
    if not path.is_dir():
            raise ValueError(f"'{path}' is not a valid directory")

@attrs.define
class Environment(ABC):
    @abstractmethod
    def run(self):
        pass



@attrs.define
class Apptainer(Environment):

    """ApptainerEnviroment.

    Properties
    ----------
        path: str or pathlike
            Full path to the sif file.
    """

    path = attrs.field(converter=str) # Full Path to sif file

    @staticmethod
    def from_url(url, path):

        stored_path = get_or_fetch_from(path, url, post_sig_check=True)
        return Apptainer(stored_path)

    def run(self, *args, exe, work_dir_path, _before=None):
        """Method to run the executable.

        Parameters
        ----------
            exe : str.
                Name of the executable.
            work_dir_path : pathlib.Path, str or pathlike
                Full path to the working directory.
        """

        apptainer = sh.Command("apptainer")
        apptainer_exec = apptainer.bake("exec", self.path)

        params = [str(arg) for arg in args]
        
        if _before is not None:
            return _before(
            apptainer_exec(
            str(exe),
            *params,
            _cwd=work_dir_path,
            _out=lambda line: print(line, end=""),
            _err_to_out=True,
        )
        )

        return apptainer_exec(
            str(exe),
            *params,
            _cwd=work_dir_path,
            _out=lambda line: print(line, end=""),
            _err_to_out=True,
        )


@attrs.define
class Host(Environment):

    """ZobovApptainer Enviroment.

    Properties
    ----------
        path: str or pathlike
            Full path to the executable directory.
    """

    path = attrs.field(converter=str, validator=valid_dir_validator)


    def run(self, *args, exe, work_dir_path, _before=None):
        """Method to run the executable.

        Parameters
        ----------
            exe : str.
                Name of the executable.
            work_dir_path : pathlib.Path, str or pathlike
                Full path to the working directory.
        """

        exe_command = sh.Command(exe, search_paths=[self.path])

        params = [str(arg) for arg in args]
        
        if _before is not None:
            return _before(
            exe_command(
            str(exe),
            *params,
            _cwd=work_dir_path,
            _out=lambda line: print(line, end=""),
            _err_to_out=True,
        )
        )

        return exe_command(
            str(exe),
            *params,
            _cwd=work_dir_path,
            _out=lambda line: print(line, end=""),
            _err_to_out=True,
        )


