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

"""Strategies for the velocity of the voids."""

# =============================================================================
# IMPORTS
# =============================================================================

from .within_radius_range import (
    check_radius_range,
    mean_velocity_within_radius_range,
)

# =============================================================================
# ALL
# =============================================================================

__all__ = ["check_radius_range", "mean_velocity_within_radius_range"]
