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

"""Module wrapper for detecting the underlying platform architecture."""

# =============================================================================
# IMPORTS
# =============================================================================

import platform

# =============================================================================
# IMPLEMENTATION
# =============================================================================

AMD64 = "amd64"
ARM64 = "arm64"

_ARCH_MAP = {
    # AMD64
    "x64": AMD64,
    "amd64": AMD64,
    "x86_64": AMD64,
    # ARM64
    "aarch64": ARM64,
    "arm64": ARM64,
}


def arch_name():
    """Determine the runtime architecture name of the underlying platform.

    Returns
    -------
    str or None
        AMD64 or ARM64 in each respective case, None otherwise.
    """
    machine = platform.machine().lower()
    return _ARCH_MAP.get(machine)
