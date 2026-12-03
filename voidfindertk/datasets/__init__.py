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

"""Utilities to generate sintetic datasets to perform Void Finding."""

# =============================================================================
# IMPORTS
# =============================================================================

from . import spherical_cloud
from .datasets import get_dataset, sparkling_voids

# =============================================================================
# ALL
# =============================================================================

__all__ = ["spherical_cloud", "sparkling_voids", "get_dataset"]
