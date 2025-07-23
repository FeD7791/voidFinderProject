#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================

"""Validators Module."""

# =============================================================================
# IMPORTS
# =============================================================================

from ..core import environment_abc


# =============================================================================
# VALIDATORS
# =============================================================================


def environment_validator(environment):
    if not isinstance(environment, environment_abc.EnvironmentABC):
        class_name = environment.__class__.__name__
        raise TypeError(f"Unexpected type '{class_name}' for environment")
