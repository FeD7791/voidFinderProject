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

"""Tests for the GlobalProperties register and the base property classes."""

# =============================================================================
# IMPORTS
# =============================================================================

from types import SimpleNamespace

import numpy as np

import pytest

from voidfindertk.core.voids.properties import (
    DeltaEnv,
    GlobalProperties,
    Radius,
    Tracers,
)

# =============================================================================
# CONSTANTS
# =============================================================================

VOLUME = 1000.0**3


@pytest.fixture
def props():
    p = GlobalProperties()
    p.radius = Radius(radius=[5.0, 10.0, 15.0])
    p.denv = DeltaEnv(denv=[-0.5, 0.0, 0.5])
    p.tracers = Tracers(tracers=[[0, 1], [2], [3, 4, 5]])
    return p


# =============================================================================
# GlobalProperties
# =============================================================================


class TestGlobalProperties:

    def test_register_and_len(self, props):
        assert set(props.to_dict) == {"radius", "denv", "tracers"}
        assert len(props) == 3
        assert len(GlobalProperties()) == 0

    def test_rejects_non_properties(self):
        p = GlobalProperties()
        with pytest.raises(TypeError):
            p.radius = np.array([1.0, 2.0])

    def test_rejects_different_length(self, props):
        with pytest.raises(ValueError):
            props.other = Radius(radius=[1.0])

    def test_filter_by_index_filters_every_property(self, props):
        sub = props.filter_by_index(np.array([0, 2]))
        assert isinstance(sub, GlobalProperties)
        np.testing.assert_array_equal(sub.radius.radius, [5.0, 15.0])
        np.testing.assert_array_equal(sub.denv.denv, [-0.5, 0.5])
        assert sub.tracers.tracers == [[0, 1], [3, 4, 5]]
        # original untouched
        assert len(props) == 3

    def test_filter_by_index_rejects_scalars(self, props):
        with pytest.raises(TypeError):
            props.filter_by_index(0)

    def test_update_first_call_copies(self, props):
        acc = GlobalProperties()
        acc.update(SimpleNamespace(properties_=props))
        assert len(acc) == 3
        assert acc.radius is not props.radius

        # accumulating again must not modify the source catalogue
        acc.update(SimpleNamespace(properties_=props))
        assert len(acc.radius) == 6
        assert len(props.radius) == 3
        np.testing.assert_array_equal(
            acc.radius.radius, [5.0, 10.0, 15.0, 5.0, 10.0, 15.0]
        )
        assert len(acc.tracers) == 6

    def test_update_rejects_different_properties(self, props):
        acc = GlobalProperties()
        acc.update(SimpleNamespace(properties_=props))

        other = GlobalProperties()
        other.radius = Radius(radius=[1.0])
        with pytest.raises(ValueError):
            acc.update(SimpleNamespace(properties_=other))

    def test_build_from_a_dict(self, props):
        new = GlobalProperties(props.to_dict)
        assert set(new.to_dict) == {"radius", "denv", "tracers"}
        with pytest.raises(ValueError):
            GlobalProperties(
                {
                    "radius": Radius(radius=[1.0]),
                    "denv": DeltaEnv(denv=[0.0, 1.0]),
                }
            )

    def test_missing_property_is_an_attribute_error(self, props):
        with pytest.raises(AttributeError):
            props.velocity
        assert not hasattr(props, "velocity")

    def test_repr_lists_the_properties(self, props):
        assert repr(props) == "<GlobalProperties: radius, denv, tracers>"


# =============================================================================
# Tracers (non numeric property)
# =============================================================================


class TestTracers:

    def test_getitem_and_filter(self):
        tr = Tracers(tracers=[[0], [1, 2], [3]])
        assert tr[[1]] == [[1, 2]]
        assert tr.filter_by_index([2, 0]).tracers == [[3], [0]]

    @pytest.mark.parametrize("container", [list, tuple])
    def test_getitem_with_int(self, container):
        tr = Tracers(tracers=container([[0], [1, 2], [3]]))
        assert tr[1] == [1, 2]
        assert tr[np.int64(-1)] == [3]

    @pytest.mark.parametrize("container", [list, tuple])
    def test_getitem_with_slice_keeps_type(self, container):
        tr = Tracers(tracers=container([[0], [1, 2], [3]]))
        assert tr[1:] == container([[1, 2], [3]])

    def test_filter_by_index_keeps_tuple(self):
        tr = Tracers(tracers=([0], [1, 2], [3]))
        assert tr.filter_by_index(np.array([2, 0])).tracers == ([3], [0])

    def test_filter_unsupported_type(self):
        tr = Tracers(tracers={"a": 1})
        with pytest.raises(TypeError):
            tr.filter_by_index([0])
