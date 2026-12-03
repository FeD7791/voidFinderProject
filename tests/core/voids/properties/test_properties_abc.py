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

"""Tests for voidfindertk.core.voids.properties.properties_abc."""

# =============================================================================
# IMPORTS
# =============================================================================

from types import SimpleNamespace

import numpy as np

import pandas as pd

import pytest

from voidfindertk.core.binning import BinArray
from voidfindertk.core.voids.properties import properties_abc as pabc
from voidfindertk.core.voids.properties.properties_abc import (
    ArrayPropertiesABC,
    GlobalProperties,
    NumericPropertiesABC,
    PropertiesABC,
    VectorPropertiesABC,
    check_volume,
)

# =============================================================================
# PropertiesABC
# =============================================================================


class TestPropertiesABC:

    @pytest.mark.parametrize(
        "value, index, expected",
        [
            ([10, 20, 30], 1, 20),
            ([10, 20, 30], [0, 2], [10, 30]),
            ([10, 20, 30], slice(1, None), [20, 30]),
            ((10, 20, 30), [2, 0], (30, 10)),
            ((10, 20, 30), np.int64(0), 10),
        ],
    )
    def test_getitem_sequences(self, value, index, expected):
        prop = PropertiesABC(property=value)
        assert prop[index] == expected

    def test_getitem_array_and_series(self):
        arr = PropertiesABC(property=np.array([1.0, 2.0, 3.0]))
        np.testing.assert_array_equal(arr[[0, 2]], [1.0, 3.0])
        ser = PropertiesABC(property=pd.Series([5, 6, 7], index=[9, 8, 7]))
        # positional, not by label
        assert ser[0] == 5
        np.testing.assert_array_equal(ser[[1, 2]], [6, 7])

    def test_getitem_dataframe_resets_index(self):
        df = pd.DataFrame({"a": [1, 2, 3]})
        out = PropertiesABC(property=df)[[2, 0]]
        assert list(out.index) == [0, 1]
        assert list(out["a"]) == [3, 1]

    def test_getitem_unsupported_type_falls_back(self):
        prop = PropertiesABC(property={"k": 1})
        assert prop["k"] == 1

    def test_len_and_property(self):
        value = [1, 2, 3, 4]
        prop = PropertiesABC(property=value)
        assert len(prop) == 4
        assert prop.property is value

    def test_repr(self):
        text = repr(PropertiesABC(property=[1]))
        assert text.startswith("<PropertiesABC")
        assert "filter_by_index" in text

    def test_filter_by_index_returns_new_object(self):
        prop = PropertiesABC(property=[1, 2, 3])
        out = prop.filter_by_index([2, 0])
        assert isinstance(out, PropertiesABC)
        assert out is not prop
        assert out.property == [3, 1]
        assert prop.property == [1, 2, 3]

    def test_filter_by_index_unsupported_type(self):
        prop = PropertiesABC(property={"a": 1})
        with pytest.raises(TypeError, match="no soportado"):
            prop.filter_by_index([0])

    @pytest.mark.parametrize(
        "first, second, expected",
        [
            ([1, 2], [3], [1, 2, 3]),
            ((1,), (2, 3), (1, 2, 3)),
            (np.array([1, 2]), np.array([3]), np.array([1, 2, 3])),
        ],
    )
    def test_update_concatenates(self, first, second, expected):
        prop = PropertiesABC(property=first)
        prop.update(PropertiesABC(property=second))
        np.testing.assert_array_equal(prop.property, expected)
        assert type(prop.property) is type(expected)

    def test_update_pandas(self):
        prop = PropertiesABC(property=pd.Series([1, 2]))
        prop.update(PropertiesABC(property=pd.Series([3])))
        assert list(prop.property.index) == [0, 1, 2]
        df = PropertiesABC(property=pd.DataFrame({"a": [1]}))
        df.update(PropertiesABC(property=pd.DataFrame({"a": [2, 3]})))
        assert list(df.property["a"]) == [1, 2, 3]

    def test_update_unsupported_type(self):
        prop = PropertiesABC(property={"a": 1})
        with pytest.raises(TypeError, match="no soportado"):
            prop.update(PropertiesABC(property={"b": 2}))


# =============================================================================
# ArrayPropertiesABC / NumericPropertiesABC
# =============================================================================


class TestNumericPropertiesABC:

    @pytest.fixture
    def prop(self):
        return NumericPropertiesABC(property=[1.0, 2.0, 3.0, 4.0])

    def test_stores_an_array(self, prop):
        assert isinstance(prop.property, np.ndarray)
        assert isinstance(prop, ArrayPropertiesABC)

    def test_array_attributes(self, prop):
        assert prop.shape == (4,)
        assert prop.mean() == 2.5
        assert prop.max() == 4.0

    def test_numpy_protocol(self, prop):
        np.testing.assert_array_equal(np.asarray(prop), [1, 2, 3, 4])
        as_int = np.asarray(prop, dtype=int)
        assert as_int.dtype.kind == "i"
        np.testing.assert_allclose(np.sqrt(prop), np.sqrt([1, 2, 3, 4]))
        np.testing.assert_array_equal(np.add(prop, 1), [2, 3, 4, 5])
        np.testing.assert_array_equal(np.add(prop, prop), [2.0, 4.0, 6.0, 8.0])
        np.testing.assert_array_equal(
            np.concatenate([prop, prop]), [1, 2, 3, 4, 1, 2, 3, 4]
        )

    @pytest.mark.xfail(
        reason=(
            "ArrayPropertiesABC.__array_ufunc__ docstring promises "
            "'prop + 1, prop > 0' but the class defines no Python "
            "operators, so they raise TypeError"
        ),
        strict=True,
    )
    def test_python_operators(self, prop):
        np.testing.assert_array_equal(prop + 1, [2, 3, 4, 5])
        np.testing.assert_array_equal(prop > 2, [False, False, True, True])

    def test_repr_is_the_array_repr(self, prop):
        assert repr(prop) == repr(np.array([1.0, 2.0, 3.0, 4.0]))

    def test_filter_by_range_is_inclusive(self, prop):
        np.testing.assert_array_equal(prop.filter_by_range([2, 3]), [1, 2])
        assert prop.filter_by_range([10, 20]).size == 0

    def test_filter_by_bins(self, prop):
        out = prop.filter_by_bins(BinArray([0.0, 2.5, 5.0]))
        assert len(out) == 2
        np.testing.assert_array_equal(out[0], [0, 1])
        np.testing.assert_array_equal(out[1], [2, 3])

    def test_filter_by_index_keeps_type(self, prop):
        out = prop.filter_by_index([3, 0])
        assert isinstance(out, NumericPropertiesABC)
        np.testing.assert_array_equal(out.property, [4.0, 1.0])


# =============================================================================
# VectorPropertiesABC
# =============================================================================


class TestVectorPropertiesABC:

    @pytest.fixture
    def vec(self):
        return VectorPropertiesABC(
            property=[
                [3.0, 4.0, 0.0],
                [0.0, 0.0, -2.0],
                [0.0, 0.0, 0.0],
                [np.nan, np.nan, np.nan],
            ]
        )

    def test_norm(self, vec):
        np.testing.assert_allclose(vec.norm, [5.0, 2.0, 0.0, np.nan])

    @pytest.mark.parametrize(
        "direction, expected",
        [
            ("x", [3.0, 0.0, 0.0]),
            ("z", [0.0, -2.0, 0.0]),
            ([0.0, 0.0, 10.0], [0.0, -2.0, 0.0]),
        ],
    )
    def test_project(self, vec, direction, expected):
        np.testing.assert_allclose(vec.project(direction)[:3], expected)

    def test_project_one_direction_per_void(self, vec):
        directions = [[0, 1, 0], [0, 0, -1], [1, 0, 0], [1, 0, 0]]
        np.testing.assert_allclose(
            vec.project(directions)[:3], [4.0, 2.0, 0.0]
        )

    def test_cos_angle(self, vec):
        cos = vec.cos_angle("x")
        np.testing.assert_allclose(cos[:2], [0.6, 0.0])
        assert np.isnan(cos[2]) and np.isnan(cos[3])

    def test_filter_by_modulus(self, vec):
        out = vec.filter_by_modulus([0.0, 3.0, 6.0])
        np.testing.assert_array_equal(out[0], [1, 2])
        np.testing.assert_array_equal(out[1], [0])

    def test_filter_by_modulus_along_direction(self, vec):
        out = vec.filter_by_modulus([-3.0, -1.0, 1.0, 4.0], direction="z")
        np.testing.assert_array_equal(out[0], [1])
        np.testing.assert_array_equal(out[1], [0, 2])
        assert out[2].size == 0

    def test_filter_by_direction_skips_null_and_nan(self, vec):
        out = vec.filter_by_direction([-1.0, 0.5, 1.0001], "x")
        np.testing.assert_array_equal(out[0], [1])
        np.testing.assert_array_equal(out[1], [0])

    def test_filter_by_bins_is_the_modulus(self, vec):
        bins = [0.0, 3.0, 6.0]
        for a, b in zip(vec.filter_by_bins(bins), vec.filter_by_modulus(bins)):
            np.testing.assert_array_equal(a, b)


# =============================================================================
# HELPERS
# =============================================================================


def test_unit():
    np.testing.assert_allclose(pabc._unit("y"), [0, 1, 0])
    np.testing.assert_allclose(pabc._unit([3.0, 0.0, 4.0]), [0.6, 0, 0.8])
    np.testing.assert_allclose(
        pabc._unit([[2.0, 0, 0], [0, 0, 5.0]]), [[1, 0, 0], [0, 0, 1]]
    )


def test_indices_by_bins():
    values = np.array([0.5, 1.5, 2.5, 1.0, 9.0, np.nan])
    out = pabc._indices_by_bins(values, [0.0, 1.0, 2.0, 3.0])
    assert len(out) == 3
    np.testing.assert_array_equal(out[0], [0])
    np.testing.assert_array_equal(out[1], [1, 3])
    np.testing.assert_array_equal(out[2], [2])


@pytest.mark.parametrize("volume", [1, 2.5, np.float32(3.0), np.int64(7)])
def test_check_volume_valid(volume):
    out = check_volume(volume)
    assert isinstance(out, float)
    assert out == float(volume)


@pytest.mark.parametrize(
    "volume, error",
    [
        (True, TypeError),
        ("1", TypeError),
        (None, TypeError),
        ([1.0], TypeError),
        (0, ValueError),
        (-1.0, ValueError),
        (np.nan, ValueError),
    ],
)
def test_check_volume_invalid(volume, error):
    with pytest.raises(error):
        check_volume(volume)


def test_index_value_unknown_type_is_sentinel():
    assert pabc._index_value({1: 2}, 1) is pabc._SENTINEL


def test_index_sequence():
    assert pabc._index_sequence([1, 2, 3], slice(0, 2)) == [1, 2]
    assert pabc._index_sequence((1, 2, 3), (2, 1)) == (3, 2)


# =============================================================================
# GlobalProperties
# =============================================================================


def _numeric(values):
    return NumericPropertiesABC(property=values)


class TestGlobalProperties:

    @pytest.fixture
    def props(self):
        return GlobalProperties(
            {
                "a": _numeric([1.0, 2.0, 3.0]),
                "b": PropertiesABC(property=["x", "y", "z"]),
            }
        )

    def test_register_and_read(self, props):
        assert len(props) == 3
        np.testing.assert_array_equal(props.a.property, [1, 2, 3])
        assert props.b.property == ["x", "y", "z"]
        assert set(props.to_dict) == {"a", "b"}
        assert repr(props) == "<GlobalProperties: a, b>"

    def test_empty(self):
        props = GlobalProperties()
        assert len(props) == 0
        assert props.to_dict == {}
        assert repr(props) == "<GlobalProperties: >"

    def test_to_dict_is_a_copy(self, props):
        d = props.to_dict
        d.pop("a")
        assert "a" in props.to_dict

    def test_missing_property(self, props):
        with pytest.raises(AttributeError, match="no property 'c'"):
            props.c
        with pytest.raises(AttributeError):
            props._hidden

    def test_set_validates_type_and_length(self, props):
        with pytest.raises(TypeError):
            props.c = [1, 2, 3]
        with pytest.raises(ValueError, match="same length"):
            props.c = _numeric([1.0])
        props.c = _numeric([4.0, 5.0, 6.0])
        assert "c" in props.to_dict

    def test_private_attributes_bypass_validation(self, props):
        props._properties = {"z": [1]}  # not validated
        assert props.to_dict == {"z": [1]}
        with pytest.raises(AttributeError):
            props._extra = 1  # slotted class

    def test_filter_by_index(self, props):
        out = props.filter_by_index([2, 0])
        assert out is not props
        np.testing.assert_array_equal(out.a.property, [3.0, 1.0])
        assert out.b.property == ["z", "x"]
        assert len(props) == 3

    def test_filter_by_index_validates_index(self, props):
        with pytest.raises(TypeError):
            props.filter_by_index(1)

    def test_update_first_call_copies(self, props):
        register = GlobalProperties()
        register.update(SimpleNamespace(properties_=props))
        assert set(register.to_dict) == {"a", "b"}
        assert register.a is not props.a
        register.update(SimpleNamespace(properties_=props))
        np.testing.assert_array_equal(register.a.property, [1, 2, 3, 1, 2, 3])
        assert register.b.property == ["x", "y", "z"] * 2
        # the source catalogue is never modified
        np.testing.assert_array_equal(props.a.property, [1, 2, 3])
        assert props.b.property == ["x", "y", "z"]

    def test_update_with_other_keys(self, props):
        other = GlobalProperties({"c": _numeric([1.0])})
        with pytest.raises(ValueError, match="propiedades distintas"):
            props.update(SimpleNamespace(properties_=other))
