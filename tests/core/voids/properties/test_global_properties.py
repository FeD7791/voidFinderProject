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

from voidfindertk.core.binning import BinArray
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
        assert set(new.bins.to_dict) == {"radius", "denv"}
        with pytest.raises(ValueError):
            GlobalProperties({"radius": Radius(radius=[1.0]),
                              "denv": DeltaEnv(denv=[0.0, 1.0])})

    def test_missing_property_is_an_attribute_error(self, props):
        with pytest.raises(AttributeError):
            props.velocity
        assert not hasattr(props, "velocity")

    def test_repr_lists_the_properties(self, props):
        assert repr(props) == "<GlobalProperties: radius, denv, tracers>"


# =============================================================================
# GlobalProperties bins
# =============================================================================


class TestGlobalPropertiesBins:

    def test_default_bins_of_numeric_properties_only(self, props):
        bins = props.bins
        assert set(bins.to_dict) == {"radius", "denv"}
        assert len(bins.radius) == 50 + 1
        assert bins.radius[0] == 5.0
        assert bins.radius[-1] > 15.0  # the max falls in the last bin

    def test_default_bins_put_every_void_in_a_bin(self, props):
        groups = props.radius.filter_by_bins(props.bins.radius)
        assert sum(len(g) for g in groups) == len(props)
        assert list(groups[-1]) == [2]

    def test_set_bins_with_edges(self, props):
        props.set_bins("radius", (0, 10, 20))
        assert props.bins.radius == BinArray([0, 10, 20])

    def test_set_bins_with_arange(self, props):
        props.set_bins("radius", arange=5.0)
        np.testing.assert_allclose(props.bins.radius, [5, 10, 15, 20])

    def test_set_bins_with_linspace(self, props):
        props.set_bins("denv", linspace=2)
        np.testing.assert_allclose(props.bins.denv, [-0.5, 0.0, 0.5])
        groups = props.denv.filter_by_bins(props.bins.denv)
        assert [list(g) for g in groups] == [[0], [1, 2]]

    @pytest.mark.parametrize(
        "name, kwargs, error",
        [
            ("tracers", {"bins": [0, 1]}, TypeError),
            ("velocity", {"bins": [0, 1]}, KeyError),
            ("radius", {}, ValueError),
            ("radius", {"bins": [0, 1], "linspace": 3}, ValueError),
            ("radius", {"bins": [1.0]}, ValueError),
            ("radius", {"arange": 0.0}, ValueError),
            ("radius", {"linspace": 2.5}, TypeError),
        ],
    )
    def test_set_bins_validates_the_input(self, props, name, kwargs, error):
        with pytest.raises(error):
            props.set_bins(name, **kwargs)

    def test_filter_keeps_the_bins(self, props):
        props.set_bins("radius", [0, 10, 20])
        default_denv = props.bins.denv
        sub = props.filter_by_index([0])
        assert sub.bins.radius == BinArray([0, 10, 20])
        assert sub.bins.denv == default_denv

    def test_update_keeps_custom_and_recomputes_default_bins(self, props):
        acc = GlobalProperties()
        acc.update(SimpleNamespace(properties_=props))
        acc.set_bins("radius", [0, 10, 20])

        other = GlobalProperties()
        other.radius = Radius(radius=[1.0, 2.0, 3.0])
        other.denv = DeltaEnv(denv=[-0.9, 0.0, 0.9])
        other.tracers = Tracers(tracers=[[0], [1], [2]])
        acc.update(SimpleNamespace(properties_=other))

        assert acc.bins.radius == BinArray([0, 10, 20])
        assert acc.bins.denv[0] == -0.9
        assert acc.bins.denv[-1] > 0.9

    def test_registering_again_resets_to_default_bins(self, props):
        props.set_bins("radius", [0, 10, 20])
        props.radius = Radius(radius=[1.0, 2.0, 3.0])
        assert props.bins.radius[0] == 1.0
        assert len(props.bins.radius) == 50 + 1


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
