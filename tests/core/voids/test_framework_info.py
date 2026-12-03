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

"""Tests for voidfindertk.core.voids.framework_info."""

# =============================================================================
# IMPORTS
# =============================================================================

import json

import attrs

import numpy as np

import pytest

from voidfindertk.core.voids.framework_info import (
    FrameworkInfo,
    _parameters_converter,
    framework_converter,
)
from voidfindertk.utils.format_outputs import Namespace

# =============================================================================
# FRAMEWORK INFO
# =============================================================================


def test_defaults():
    info = FrameworkInfo()
    assert info.name == "No Framework"
    assert info.parameters == {}


def test_name_is_converted_to_str():
    assert FrameworkInfo(name=3).name == "3"


def test_parameters_none_becomes_empty_dict():
    assert FrameworkInfo(name="X", parameters=None).parameters == {}


def test_parameters_are_copied_to_a_new_dict():
    params = {"delta": -0.8}
    info = FrameworkInfo(name="X", parameters=params)
    assert info.parameters == params
    assert info.parameters is not params


def test_parameters_accept_pairs():
    info = FrameworkInfo(name="X", parameters=[("a", 1), ("b", [1, 2])])
    assert info.parameters == {"a": 1, "b": [1, 2]}


def test_parameters_must_be_json_serialisable():
    with pytest.raises(TypeError):
        FrameworkInfo(name="X", parameters={"bins": np.arange(3)})


def test_is_frozen():
    info = FrameworkInfo(name="X")
    with pytest.raises(attrs.exceptions.FrozenInstanceError):
        info.name = "Y"


def test_equality():
    assert FrameworkInfo("X", {"a": 1}) == FrameworkInfo("X", {"a": 1})
    assert FrameworkInfo("X", {"a": 1}) != FrameworkInfo("X", {"a": 2})
    assert FrameworkInfo("X") != FrameworkInfo("Y")


def test_to_dict_round_trip_through_json():
    info = FrameworkInfo("X", {"delta": -0.8, "bins": [1, 2, 3]})
    d = info.to_dict()
    assert d == {"name": "X", "parameters": {"delta": -0.8, "bins": [1, 2, 3]}}
    restored = FrameworkInfo(**json.loads(json.dumps(d)))
    assert restored == info


def test_to_dict_returns_a_copy_of_parameters():
    info = FrameworkInfo("X", {"a": 1})
    d = info.to_dict()
    d["parameters"]["a"] = 99
    assert info.parameters == {"a": 1}


def test_parameters_converter():
    assert _parameters_converter(None) == {}
    assert _parameters_converter({"a": 1}) == {"a": 1}
    assert _parameters_converter((("a", 1),)) == {"a": 1}


# =============================================================================
# CONVERTER
# =============================================================================


def test_converter_none():
    assert framework_converter(None) == FrameworkInfo()


def test_converter_keeps_framework_info():
    info = FrameworkInfo("X", {"a": 1})
    assert framework_converter(info) is info


def test_converter_from_str():
    assert framework_converter("X") == FrameworkInfo(name="X")


def test_converter_from_mapping():
    out = framework_converter({"name": "X", "parameters": {"a": 1}})
    assert out == FrameworkInfo("X", {"a": 1})


def test_converter_from_mapping_name_only():
    assert framework_converter({"name": "X"}) == FrameworkInfo("X")


@pytest.mark.parametrize("value", [3, 1.5, ["X"], Namespace(name="X")])
def test_converter_rejects_other_types(value):
    with pytest.raises(TypeError, match="framework must be"):
        framework_converter(value)
