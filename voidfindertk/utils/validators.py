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
from collections.abc import Iterable

from ..core import environment_abc


# =============================================================================
# VALIDATORS
# =============================================================================

def is_iterable(obj, length=2):
    """Checks if the object is iterable of some specific length."""
    if not (isinstance(obj, Iterable) and not isinstance(obj, (str, bytes)) and len(obj) == length):
        raise ValueError(f"The input is not an iterable of len {length}")

def integer_validator(value):
    if not isinstance(value, int):
        raise ValueError("Input of value must be int.")


def environment_validator(environment):
    """
    Validate that the input is an instance of `EnvironmentABC`.

    Parameters
    ----------
    environment : Any
        The object to validate.

    Raises
    ------
    TypeError
        If `environment` is not an instance of
        `environment_abc.EnvironmentABC`.
    """
    if not isinstance(environment, environment_abc.EnvironmentABC):
        class_name = environment.__class__.__name__
        raise TypeError(f"Unexpected type '{class_name}' for environment")
