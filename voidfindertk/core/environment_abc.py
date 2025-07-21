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
    def run(self, exe, *args):
        """Runs a program with the specified arguments.

        Parameters
        ----------
        exe : str
            Executable name of the program.
        args : str sequence
            Zero or more arguments for the program.
        """

        raise NotImplementedError()
