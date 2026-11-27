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

"""Strategies for the radius of the voids."""

# =============================================================================
# IMPORTS
# =============================================================================

from ._integrated_delta import integrated_delta, integrated_delta_radius

# =============================================================================
# ALL
# =============================================================================

__all__ = [
    "integrated_delta",
    "integrated_delta_radius",
]
