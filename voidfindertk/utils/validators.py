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

"""Validators Module."""

# =============================================================================
# IMPORTS
# =============================================================================
from collections.abc import Iterable
from typing import Union, get_args, get_origin

import numpy as np

from ..environments import environment_abc

# =============================================================================
# VALIDATORS
# =============================================================================


def string_options_validator(str_value, str_options: list | tuple):
    """Raise ``ValueError`` if ``str_value`` is not in ``str_options``."""
    if str_value not in str_options:
        raise ValueError(
            f"Unexpected input variable, allowed values are: {str_options}"
        )


def input_params_validator(params: list, required_params: list):
    """Raise ``ValueError`` if a required parameter is missing.

    Parameters
    ----------
    params : list
        Given parameter names.
    required_params : list
        Parameter names that must be in ``params``.
    """
    for param in required_params:
        if param not in params:
            raise ValueError(f"Missing required parameter: {param}")


def array_dtype_validator(array, dtype=np.integer, name=False):
    """Raise ``ValueError`` if ``array`` is not of type ``dtype``.

    Parameters
    ----------
    array : array_like
        Array to check (converted with ``numpy.array``).
    dtype : type, default numpy.integer
        Expected type, checked with ``numpy.issubdtype``.
    name : str or bool, default False
        Name of the array, used in the error message.
    """
    array_ = np.array(array)
    if not np.issubdtype(array_.dtype, dtype):
        raise ValueError(
            f"Array {name if name else ' '} not of type {str(dtype.__name__)}"
        )


# def attrs_validator():
#     def _generic_attrs_validator(instance, attribute, value):

#         type_hint = attribute.type

#         origin = get_origin(type_hint)

#         if origin is Union:
#             valid_types = get_args(type_hint)

#             if not isinstance(value, valid_types):
#                 raise TypeError(
#                     f"{attribute.name} must be of type "
#                     f"{type_hint}; "
#                     f"got {type(value).__name__}"
#                 )

#         elif not isinstance(value, type_hint):
#             raise TypeError(
#                 f"{attribute.name} must be of type "
#                 f"{type_hint}; "
#                 f"got {type(value).__name__}"
#             )

#     return _generic_attrs_validator


# Después: directamente la función con la firma correcta
def attrs_validator(instance, attribute, value):
    """Check ``value`` against the type annotation of an ``attrs`` field.

    Meant to be used as an ``attrs`` validator.

    Parameters
    ----------
    instance : object
        Instance being validated (not used).
    attribute : attrs.Attribute
        Field being validated; its ``type`` is the expected type. For a
        ``Union`` annotation any of its members is accepted.
    value : object
        Value to check.

    Raises
    ------
    TypeError
        If ``value`` is not an instance of the annotated type.
    """
    type_hint = attribute.type
    origin = get_origin(type_hint)

    if origin is Union:
        valid_types = get_args(type_hint)
        if not isinstance(value, valid_types):
            raise TypeError(
                f"{attribute.name} must be of type {type_hint}; "
                f"got {type(value).__name__}"
            )
    elif not isinstance(value, type_hint):
        raise TypeError(
            f"{attribute.name} must be of type {type_hint}; "
            f"got {type(value).__name__}"
        )


# def string_options_validator(str_value, str_options, regex=r'^.+$'):
#     if not isinstance(str_value, str):
#         raise ValueError(f"{str_value} is not str type.")

#     if str_value not in str_options:
#         # Only reached if both checks above passed
#         if not re.fullmatch(regex, str_value):
#             raise ValueError("Incorrect input pattern!")


def isinstance_of(value, obj, name=False):
    """Raise ``TypeError`` if ``value`` is not an instance of ``obj``."""
    if not isinstance(value, obj):
        expected = getattr(obj, "__name__", str(obj))
        if name:
            raise TypeError(
                f"Wrong input variable for {name}: expected {expected}, "
                f"got {type(value).__name__}"
            )
        raise TypeError(
            f"Wrong input variable: expected {expected}, "
            f"got {type(value).__name__}"
        )


def is_iterable(obj, length=2):
    """Checks if the object is iterable of some specific length."""
    if not (
        isinstance(obj, Iterable)
        and not isinstance(obj, (str, bytes))
        and len(obj) == length
    ):
        raise ValueError(f"The input is not an iterable of len {length}")


def is_iterable_of_min_size(obj, min_size=2):
    """Checks if the object is an iterable of at least ``min_size`` items."""
    if not (
        isinstance(obj, Iterable)
        and not isinstance(obj, (str, bytes))
        and len(obj) >= min_size
    ):
        raise ValueError(
            f"The input is not an iterable of at least {min_size} items"
        )


def integer_validator(value, name=False):
    """Raise ``TypeError`` if ``value`` is not an int."""
    if not isinstance(value, int):
        if name:
            raise TypeError(
                f"Input variable {name} must be int, "
                f"got {type(value).__name__}."
            )
        raise TypeError(
            f"Some variable must be int, got {type(value).__name__}."
        )


def environment_validator(environment):
    """Validate that the input is an instance of `EnvironmentABC`.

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
