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

import subprocess
from pathlib import Path

from ..core import EnvironmentABC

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

    def __init__(self, prefix=None):
        base = Path(prefix) if prefix else None

        if base and not base.is_dir():
            raise ValueError(f"'{prefix}' is not a valid directory")

        self._base = base

    def run(self, exe, *, args=None, env=None, working_dir=None):
        exe_realpath = str(self._base / exe) if self._base else exe
        args = args if args else []

        subprocess.run([exe_realpath, *args], env=env, cwd=working_dir)
