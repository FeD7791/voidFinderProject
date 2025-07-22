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

"""Abstract class for running executable programs."""

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC, abstractmethod


# =============================================================================
# ENVIRONMENT INTERFACE
# =============================================================================


class EnvironmentABC(ABC):
    """Environments.

    An environment is an abstraction layer over program execution.
    Execution may be carried by whichever means possible, i.e.
    running a program in the host machine, or in container-based
    solutions like Apptainer.

    Any class that inherits from EnvironmentABC must implement a
    `run` function.
    """

    @abstractmethod
    def run(self, exe, *, args=None, env=None, working_dir=None):
        """Runs a program with the specified arguments.

        Parameters
        ----------
        exe : str
            Executable name of the program.
        args : List[str], optional
            Zero or more arguments for the program.
        env : Map[str, str], optional
            Mapping of environment variables to bind prior to execution.
        working_dir : pathlike, optional
            Working directory to run the process.
        """

        raise NotImplementedError()

    @abstractmethod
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
        """Runs a program with the specified arguments in parallel using mpi.

        Parameters
        ----------
        exe : str
            Executable name of the program.
        args : List[str], optional
            Zero or more arguments for the program.
        num_procs : int, optional
            Number of copies of the process to run.
        num_cores : int, optional
            Number of cores per process.
        env : Map[str, str], optional
            Mapping of environment variables to bind prior to execution.
        working_dir : pathlike, optional
            Working directory to run the process.
        """

        raise NotImplementedError()


# =============================================================================
# VALIDATORS
# =============================================================================

def environment_validator(environment):
    if not isinstance(environment, EnvironmentABC):
        class_name = environment.__class__.__name__
        raise TypeError(f"Unexpected type '{class_name}' for environment")