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

"""Voidfindertk inicialization."""

# =============================================================================
# METADATA
# =============================================================================

__version__ = "0.0.1"


# =============================================================================
# IMPORTS
# =============================================================================

from .core import VoidFinderABC, VoidsEnsemble, VoidsSingle
from .core.catalogue.catalogue import Catalogue
from .io import load_from_pickle, read_table

# =============================================================================
# ALL
# =============================================================================

__all__ = [
    "Catalogue",
    "VoidFinderABC",
    "read_table",
    "VoidsEnsemble",
    "VoidsSingle",
    "load_from_pickle",
]
