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

"""Tests for voidfindertk.utils.validators."""

# =============================================================================
# IMPORTS
# =============================================================================

import pathlib
from typing import Union

import attrs

import numpy as np

import pytest

from voidfindertk.environments import EnvironmentABC, Host
from voidfindertk.utils import validators

# =============================================================================
# string_options_validator / input_params_validator
# =============================================================================


def test_string_options_validator_ok():
    assert validators.string_options_validator("a", ["a", "b"]) is None
    assert validators.string_options_validator("b", ("a", "b")) is None


def test_string_options_validator_error():
    with pytest.raises(ValueError, match=r"allowed values are: \['a', 'b'\]"):
        validators.string_options_validator("c", ["a", "b"])


def test_input_params_validator_ok():
    validators.input_params_validator(["a", "b", "c"], ["a", "c"])
    validators.input_params_validator({"a": 1}, [])


def test_input_params_validator_error():
    with pytest.raises(ValueError, match="Missing required parameter: c"):
        validators.input_params_validator(["a", "b"], ["a", "c"])


# =============================================================================
# array_dtype_validator
# =============================================================================


@pytest.mark.parametrize(
    "array, dtype",
    [
        ([1, 2, 3], np.integer),
        (np.arange(3, dtype=np.int32), np.integer),
        (np.linspace(0, 1, 3), np.floating),
        ([True, False], np.bool_),
    ],
)
def test_array_dtype_validator_ok(array, dtype):
    validators.array_dtype_validator(array, dtype=dtype)


def test_array_dtype_validator_error_with_name():
    with pytest.raises(ValueError, match="Array idx not of type integer"):
        validators.array_dtype_validator([1.5, 2.0], name="idx")


def test_array_dtype_validator_error_without_name():
    with pytest.raises(ValueError, match="not of type floating"):
        validators.array_dtype_validator([1, 2], dtype=np.floating)


# =============================================================================
# attrs_validator
# =============================================================================


@attrs.define
class _Typed:
    number: int = attrs.field(validator=validators.attrs_validator)
    text_or_path: Union[str, pathlib.Path] = attrs.field(
        default="x", validator=validators.attrs_validator
    )


def test_attrs_validator_ok(tmp_path):
    obj = _Typed(number=3, text_or_path=tmp_path)
    assert obj.number == 3
    assert _Typed(number=1, text_or_path="a").text_or_path == "a"


def test_attrs_validator_plain_type_error():
    with pytest.raises(TypeError, match="number must be of type .*got str"):
        _Typed(number="3")


def test_attrs_validator_union_error():
    with pytest.raises(TypeError, match="text_or_path must be of type"):
        _Typed(number=1, text_or_path=3.0)


# =============================================================================
# isinstance_of
# =============================================================================


def test_isinstance_of_ok():
    validators.isinstance_of(1, int)
    validators.isinstance_of("a", (int, str))
    validators.isinstance_of(pathlib.Path("."), str | pathlib.Path)


def test_isinstance_of_error_with_name():
    with pytest.raises(
        TypeError,
        match="Wrong input variable for size: expected int, got str",
    ):
        validators.isinstance_of("a", int, name="size")


def test_isinstance_of_error_without_name():
    with pytest.raises(
        TypeError, match="Wrong input variable: expected float, got int"
    ):
        validators.isinstance_of(1, float)


def test_isinstance_of_error_union_name():
    # a union has no __name__: its str() is used
    with pytest.raises(TypeError, match=r"expected int \| str, got float"):
        validators.isinstance_of(1.0, int | str)


# =============================================================================
# is_iterable / is_iterable_of_min_size
# =============================================================================


@pytest.mark.parametrize(
    "obj", [[1, 2], (1, 2), np.array([1, 2]), {"a": 1, "b": 2}]
)
def test_is_iterable_ok(obj):
    validators.is_iterable(obj)


@pytest.mark.parametrize("obj", ["ab", b"ab", [1, 2, 3], 5, None])
def test_is_iterable_error(obj):
    with pytest.raises(ValueError, match="not an iterable of len 2"):
        validators.is_iterable(obj)


def test_is_iterable_custom_length():
    validators.is_iterable([1, 2, 3], length=3)
    with pytest.raises(ValueError, match="len 4"):
        validators.is_iterable([1, 2, 3], length=4)


@pytest.mark.parametrize("obj", [[1, 2], (1, 2, 3), np.arange(10)])
def test_is_iterable_of_min_size_ok(obj):
    validators.is_iterable_of_min_size(obj)


@pytest.mark.parametrize("obj", [[1], "abc", b"abc", 3])
def test_is_iterable_of_min_size_error(obj):
    with pytest.raises(ValueError, match="at least 2 items"):
        validators.is_iterable_of_min_size(obj)


def test_is_iterable_of_min_size_custom():
    validators.is_iterable_of_min_size([], min_size=0)
    with pytest.raises(ValueError, match="at least 5 items"):
        validators.is_iterable_of_min_size([1, 2], min_size=5)


# =============================================================================
# integer_validator
# =============================================================================


def test_integer_validator_ok():
    validators.integer_validator(3)
    validators.integer_validator(True)  # bool is a subclass of int


def test_integer_validator_error_with_name():
    with pytest.raises(TypeError, match="Input variable n must be int"):
        validators.integer_validator(3.0, name="n")


def test_integer_validator_error_without_name():
    with pytest.raises(TypeError, match="Some variable must be int, got str"):
        validators.integer_validator("3")


# =============================================================================
# environment_validator
# =============================================================================


def test_environment_validator_ok():
    validators.environment_validator(Host())
    assert issubclass(Host, EnvironmentABC)


@pytest.mark.parametrize("env", [None, "host", object()])
def test_environment_validator_error(env):
    name = type(env).__name__
    with pytest.raises(TypeError, match=f"Unexpected type '{name}'"):
        validators.environment_validator(env)
