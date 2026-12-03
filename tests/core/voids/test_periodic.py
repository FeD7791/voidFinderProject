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

"""Tests for voidfindertk.core.voids.periodic and voids_abc."""

# =============================================================================
# IMPORTS
# =============================================================================

import gc
import weakref

import attrs

import numpy as np

import pandas as pd

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.core.voids.framework_info import FrameworkInfo
from voidfindertk.core.voids.periodic import (
    MemberInfo,
    VoidsEnsemble,
    VoidsSingle,
    nn_search,
)
from voidfindertk.core.voids.properties import GlobalProperties, Radius
from voidfindertk.core.voids.voids_abc import VoidsABC
from voidfindertk.utils import Bunch
from voidfindertk.utils.format_outputs import Namespace

# =============================================================================
# HELPERS
# =============================================================================


def make_box(size=100.0, n_tracers=2000, seed=0):
    rng = np.random.default_rng(seed)
    x, y, z = rng.uniform(0, size, (3, n_tracers))
    return Box(
        size=float(size),
        x=x,
        y=y,
        z=z,
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )


def make_single(
    size=100.0,
    n_tracers=2000,
    n_voids=10,
    seed=0,
    with_radius=True,
    method="test",
):
    rng = np.random.default_rng(seed + 1000)
    props = GlobalProperties()
    if with_radius:
        props.radius = Radius(radius=rng.uniform(5, 10, n_voids))
    return VoidsSingle(
        method=method,
        box=make_box(size, n_tracers, seed),
        centers_=rng.uniform(0, size, (n_voids, 3)),
        properties_=props,
    )


def brute_force_counts(centers, tracers, size, r_max):
    """Number of tracers within r_max (scalar or per void), periodic box."""
    r_max = np.broadcast_to(r_max, (len(centers),))
    out = []
    for c, r in zip(centers, r_max):
        delta = tracers - c
        delta -= size * np.round(delta / size)
        out.append(int((np.linalg.norm(delta, axis=1) <= r).sum()))
    return np.array(out)


@attrs.define
class FakeSource:
    """Source returning a fixed VoidsSingle and counting the loads."""

    voids: VoidsSingle = attrs.field()
    loads: int = attrs.field(default=0)

    def load(self):
        self.loads += 1
        return self.voids


@pytest.fixture
def ensemble_parts():
    singles = [
        make_single(100.0, 1500, 6, seed=1),
        make_single(200.0, 2500, 4, seed=2),
        make_single(150.0, 1000, 5, seed=3),
    ]
    sources = [FakeSource(s) for s in singles]
    return singles, sources


@pytest.fixture
def ensemble(ensemble_parts):
    _, sources = ensemble_parts
    return VoidsEnsemble.from_sources(sources)


def radius_of(voids):
    return np.asarray(voids.properties_.radius)


# =============================================================================
# ABC
# =============================================================================


def test_voids_abc_is_abstract():
    with pytest.raises(TypeError):
        VoidsABC()


def test_implementations_are_voids_abc(ensemble):
    assert isinstance(make_single(), VoidsABC)
    assert isinstance(ensemble, VoidsABC)


# =============================================================================
# nn_search
# =============================================================================


@pytest.mark.parametrize(
    "kwargs, error",
    [
        ({"search_type": "bad"}, ValueError),
        ({"nn_search_method": "bad"}, ValueError),
        ({"r_min": [0.0]}, TypeError),
        ({"r_min": True}, TypeError),
        ({"r_min": 5.0, "r_max": 1.0}, ValueError),
        ({"search_type": "scaled_radius"}, ValueError),  # no radius
        (
            {
                "search_type": "scaled_radius",
                "nn_search_method": "kdtree_tree_bubble",
                "radius": np.ones(10),
            },
            ValueError,
        ),
        (
            {"search_type": "scaled_radius", "radius": np.ones(3)},
            ValueError,
        ),
    ],
)
def test_nn_search_validation(kwargs, error):
    voids = make_single()
    params = {"r_min": 0.0, "r_max": 2.0, "search_type": "fixed_scale"}
    params.update(kwargs)
    with pytest.raises(error):
        nn_search(voids.centers_, voids.box, **params)


def test_nn_search_fixed_scale_matches_brute_force():
    voids = make_single()
    counts = nn_search(
        voids.centers_,
        voids.box,
        r_min=0.0,
        r_max=12.0,
        search_type="fixed_scale",
    )
    expected = brute_force_counts(
        voids.centers_, voids.box.xyz_, voids.box.size, 12.0
    )
    np.testing.assert_array_equal([len(d) for d in counts.dist], expected)


def test_nn_search_scaled_radius_matches_brute_force():
    voids = make_single()
    radius = radius_of(voids)
    counts = nn_search(
        voids.centers_,
        voids.box,
        r_min=0.0,
        r_max=2.0,
        radius=radius,
        search_type="scaled_radius",
    )
    expected = brute_force_counts(
        voids.centers_, voids.box.xyz_, voids.box.size, 2.0 * radius
    )
    np.testing.assert_array_equal([len(d) for d in counts.dist], expected)


@pytest.mark.parametrize(
    "method",
    ["kdtree_point_bubble", "kdtree_tree_bubble", "grispy_bubble"],
)
def test_nn_search_voids_without_neighbours(method):
    # Sparse box: with r_max = 10 some voids have no tracer around them.
    voids = make_single(n_tracers=200, n_voids=20)
    counts = nn_search(
        voids.centers_,
        voids.box,
        r_min=0.0,
        r_max=10.0,
        search_type="fixed_scale",
        nn_search_method=method,
    )
    expected = brute_force_counts(
        voids.centers_, voids.box.xyz_, voids.box.size, 10.0
    )
    assert (expected == 0).any() and (expected > 0).any()
    np.testing.assert_array_equal([len(d) for d in counts.dist], expected)
    assert all(np.issubdtype(i.dtype, np.integer) for i in counts.index)


def test_nn_search_warns_only_when_reaching_quarter_box():
    voids = make_single()  # radius in [5, 10), L = 100
    with pytest.warns(UserWarning, match="box.size / 4"):
        voids.nn_search(r_min=0.0, r_max=3.0)  # up to 30 >= 25
    with pytest.warns(UserWarning, match="box.size / 4"):
        voids.nn_search(r_min=0.0, r_max=25.0, search_type="fixed_scale")


def test_nn_search_no_false_warning(recwarn):
    voids = make_single()
    voids.nn_search(r_min=0.0, r_max=2.0)  # up to 20 < 25
    assert not [w for w in recwarn if "box.size / 4" in str(w.message)]


# =============================================================================
# VoidsSingle
# =============================================================================


def test_single_normalisation_context():
    voids = make_single(size=100.0, n_tracers=2000, n_voids=10)
    assert len(voids) == 10
    assert voids.volume == 100.0**3
    assert voids.n_tracers == 2000
    assert voids.n_catalogues == 1
    assert voids.mean_density == 2000 / 100.0**3
    np.testing.assert_array_equal(voids.catalogue_id, np.zeros(10, int))
    assert "VoidsSingle" in repr(voids)


@pytest.mark.parametrize(
    "bad, expected",
    [
        ([100.0, 5.0, 5.0], [0.0, 5.0, 5.0]),
        ([5.0, 100.03, 5.0], [5.0, 0.03, 5.0]),
        ([5.0, 5.0, -0.2], [5.0, 5.0, 99.8]),
    ],
)
def test_single_centers_outside_box_are_shifted(bad, expected):
    centers = np.array([[1.0, 2.0, 3.0], bad])
    with pytest.warns(UserWarning, match="1 void centers outside"):
        voids = VoidsSingle(method="t", box=make_box(), centers_=centers)
    np.testing.assert_allclose(voids.centers_[1], expected, atol=1e-12)
    np.testing.assert_array_equal(voids.centers_[0], [1.0, 2.0, 3.0])
    # Same neighbours as the original center (periodic box).
    counts = voids.nn_search(
        r_min=0.0,
        r_max=10.0,
        search_type="fixed_scale",
        nn_search_method="kdtree_tree_bubble",
    )
    ref = brute_force_counts(centers, voids.box.xyz_, 100.0, 10.0)
    np.testing.assert_array_equal([len(i) for i in counts.index], ref)


def test_single_centers_inside_box_no_warning(recwarn):
    make_single()
    assert not [w for w in recwarn if "void centers" in str(w.message)]


def test_single_is_frozen():
    voids = make_single()
    with pytest.raises(attrs.exceptions.FrozenInstanceError):
        voids.method = "other"


def test_single_rejects_bad_properties():
    voids = make_single()
    with pytest.raises(TypeError):
        attrs.evolve(voids, properties_=Namespace())
    bad = GlobalProperties()
    bad.radius = Radius(radius=np.ones(3))
    with pytest.raises(ValueError):
        attrs.evolve(voids, properties_=bad)


@pytest.mark.parametrize(
    "extra",
    [None, {"a": 1}, Bunch("extra", {"a": 1}), Namespace(a=1)],
)
def test_single_extra_converter(extra):
    voids = attrs.evolve(make_single(), extra_=extra)
    assert isinstance(voids.extra_, Namespace)


def test_single_extra_converter_rejects_other_types():
    with pytest.raises(TypeError):
        attrs.evolve(make_single(), extra_=[1, 2])


def test_single_filter_by_index():
    voids = make_single(n_voids=6)
    voids = attrs.evolve(
        voids,
        extra_={
            "per_void": np.arange(6),
            "as_list": list("abcdef"),
            "as_tuple": tuple(range(6)),
            "frame": pd.DataFrame({"v": np.arange(6)}),
            "scalar": "keep",
            "other_length": np.arange(3),
        },
    )
    out = voids.filter_by_index([4, 1])

    assert len(out) == 2
    np.testing.assert_array_equal(out.centers_, voids.centers_[[4, 1]])
    np.testing.assert_array_equal(radius_of(out), radius_of(voids)[[4, 1]])
    assert isinstance(out.properties_, GlobalProperties)
    np.testing.assert_array_equal(out.extra_.per_void, [4, 1])
    assert out.extra_.as_list == ["e", "b"]
    assert out.extra_.as_tuple == (4, 1)
    assert out.extra_.frame["v"].tolist() == [4, 1]
    assert out.extra_.scalar == "keep"
    np.testing.assert_array_equal(out.extra_.other_length, np.arange(3))
    assert out.volume == voids.volume
    assert len(voids) == 6  # original untouched


def test_single_filter_by_index_empty_and_bool():
    voids = make_single(n_voids=6)
    assert len(voids.filter_by_index([])) == 0
    mask = np.array([True, False, True, False, False, True])
    out = voids.filter_by_index(mask)
    np.testing.assert_array_equal(out.centers_, voids.centers_[mask])


def test_single_filter_by_index_rejects_float():
    with pytest.raises(TypeError):
        make_single().filter_by_index([0.5])


def test_single_copy():
    voids = make_single()
    assert voids.copy(method="other").method == "other"
    with pytest.raises(TypeError):
        voids.copy(not_a_field=1)


def test_single_batches():
    voids = make_single(n_voids=10)
    batches = list(voids.batches(3))
    assert [len(b) for b in batches] == [4, 3, 3]
    np.testing.assert_array_equal(
        np.vstack([b.centers_ for b in batches]), voids.centers_
    )
    np.testing.assert_array_equal(
        np.concatenate([radius_of(b) for b in batches]), radius_of(voids)
    )
    assert all(b.box is voids.box for b in batches)


@pytest.mark.parametrize("n", [0, 11, True, 2.0])
def test_single_batches_invalid(n):
    with pytest.raises(ValueError):
        list(make_single(n_voids=10).batches(n))


def test_single_nn_search_needs_radius_for_scaled():
    voids = make_single(with_radius=False)
    with pytest.raises(ValueError):
        voids.nn_search(r_min=0.0, r_max=2.0)


def test_single_nn_search_does_not_store_counts():
    voids = make_single()
    counts = voids.nn_search(r_min=0.0, r_max=2.0)
    assert len(counts.dist) == len(voids)
    assert not hasattr(voids, "counts_")


# =============================================================================
# Framework info
# =============================================================================


def test_framework_info_defaults_and_conversion():
    voids = make_single()
    assert voids.framework == FrameworkInfo(name="DefaultFramework")
    assert FrameworkInfo().name == "No Framework"
    assert attrs.evolve(voids, framework="X").framework == FrameworkInfo("X")
    as_dict = attrs.evolve(
        voids, framework={"name": "X", "parameters": {"delta": -0.8}}
    )
    assert as_dict.framework.parameters == {"delta": -0.8}
    with pytest.raises(TypeError):
        attrs.evolve(voids, framework=3)


def test_framework_parameters_must_be_json():
    with pytest.raises(TypeError):
        FrameworkInfo(name="X", parameters={"bins": np.arange(3)})


def test_single_filter_keeps_framework():
    voids = attrs.evolve(
        make_single(),
        framework=FrameworkInfo("X", {"a": 1}),
    )
    out = voids.filter_by_index([0, 1])
    assert out.framework == voids.framework
    assert all(b.framework == voids.framework for b in voids.batches(2))


def test_ensemble_adopts_member_framework():
    info = FrameworkInfo("X", {"a": 1})
    sources = [
        FakeSource(attrs.evolve(make_single(seed=s), framework=info))
        for s in (1, 2)
    ]
    ensemble = VoidsEnsemble.from_sources(sources)
    assert ensemble.framework == info
    member = ensemble.load_member(0)
    assert member.framework == info
    assert ensemble.filter_by_index([0]).framework == info


def test_ensemble_rejects_mixed_frameworks():
    sources = [
        FakeSource(attrs.evolve(make_single(seed=1), framework="A")),
        FakeSource(attrs.evolve(make_single(seed=2), framework="B")),
    ]
    with pytest.raises(ValueError, match="framework"):
        VoidsEnsemble.from_sources(sources)


# =============================================================================
# VoidsEnsemble: construction
# =============================================================================


def test_ensemble_from_sources(ensemble_parts, ensemble):
    singles, sources = ensemble_parts
    assert all(s.loads == 1 for s in sources)
    assert len(ensemble) == 15
    assert ensemble.n_catalogues == 3
    assert ensemble.volume == sum(s.volume for s in singles)
    assert ensemble.n_tracers == sum(s.n_tracers for s in singles)
    assert ensemble.mean_density == ensemble.n_tracers / ensemble.volume
    np.testing.assert_array_equal(
        ensemble.catalogue_id, [0] * 6 + [1] * 4 + [2] * 5
    )
    np.testing.assert_array_equal(
        radius_of(ensemble),
        np.concatenate([radius_of(s) for s in singles]),
    )
    assert ensemble.info[1] == MemberInfo.from_single(singles[1])
    assert ensemble.method == "test"
    assert "VoidsEnsemble" in repr(ensemble)


def test_ensemble_from_sources_does_not_modify_members(ensemble_parts):
    singles, sources = ensemble_parts
    before = [radius_of(s).copy() for s in singles]
    VoidsEnsemble.from_sources(sources)
    for s, r in zip(singles, before):
        np.testing.assert_array_equal(radius_of(s), r)


def test_ensemble_method_tuple_when_mixed():
    sources = [
        FakeSource(make_single(seed=1, method="a")),
        FakeSource(make_single(seed=2, method="b")),
    ]
    assert VoidsEnsemble.from_sources(sources).method == ("a", "b")


def test_ensemble_from_sources_errors():
    with pytest.raises(ValueError):
        VoidsEnsemble.from_sources([])
    with pytest.raises(TypeError):
        VoidsEnsemble.from_sources([FakeSource("not voids")])
    other = make_single(seed=2)
    other.properties_.ellipticity = Radius(radius=np.ones(len(other)))
    with pytest.raises(ValueError):
        VoidsEnsemble.from_sources(
            [
                FakeSource(make_single(seed=1)),
                FakeSource(other),
            ]
        )


def test_ensemble_constructor_validation(ensemble):
    parts = {
        "sources": ensemble.sources,
        "info": ensemble.info,
        "selection": ensemble.selection,
    }
    with pytest.raises(ValueError):
        VoidsEnsemble(**{**parts, "info": parts["info"][:2]})
    with pytest.raises(ValueError):
        VoidsEnsemble(sources=(), info=(), selection=())
    with pytest.raises(TypeError):
        VoidsEnsemble(**{**parts, "info": ("x",) * 3})
    with pytest.raises(IndexError):
        VoidsEnsemble(**{**parts, "selection": ([99], [0], [0])})
    with pytest.raises(TypeError):
        VoidsEnsemble(**parts, properties_=Namespace())
    bad = GlobalProperties()
    bad.radius = Radius(radius=np.ones(2))
    with pytest.raises(ValueError):
        VoidsEnsemble(**parts, properties_=bad)


# =============================================================================
# VoidsEnsemble: filtering and loading
# =============================================================================


def test_ensemble_filter_by_index_groups_by_member(ensemble_parts, ensemble):
    _, sources = ensemble_parts
    out = ensemble.filter_by_index([12, 3, 7, 0, 14])

    assert [len(s) for s in out.selection] == [2, 1, 2]
    np.testing.assert_array_equal(out.selection[0], [3, 0])
    np.testing.assert_array_equal(out.selection[1], [1])
    np.testing.assert_array_equal(out.selection[2], [2, 4])
    np.testing.assert_array_equal(out.catalogue_id, [0, 0, 1, 2, 2])
    np.testing.assert_array_equal(
        radius_of(out), radius_of(ensemble)[[3, 0, 7, 12, 14]]
    )
    assert out.volume == ensemble.volume
    assert all(s.loads == 1 for s in sources)  # filtering loads nothing


def test_ensemble_filter_keeps_empty_members(ensemble):
    out = ensemble.filter_by_index([0])
    assert out.n_catalogues == 3
    assert [len(s) for s in out.selection] == [1, 0, 0]
    assert out.volume == ensemble.volume


def test_ensemble_filter_negative_and_bool(ensemble):
    last = ensemble.filter_by_index([-1])
    np.testing.assert_array_equal(last.selection[2], [4])
    mask = np.zeros(len(ensemble), bool)
    mask[[1, 8]] = True
    out = ensemble.filter_by_index(mask)
    np.testing.assert_array_equal(out.catalogue_id, [0, 1])


def test_ensemble_filter_errors(ensemble):
    with pytest.raises(IndexError):
        ensemble.filter_by_index([15])
    with pytest.raises(IndexError):
        ensemble.filter_by_index(np.ones(3, bool))
    with pytest.raises(TypeError):
        ensemble.filter_by_index([0.5])


def test_ensemble_filter_twice(ensemble):
    once = ensemble.filter_by_index([1, 2, 3, 7, 8])
    twice = once.filter_by_index([0, 3])
    np.testing.assert_array_equal(twice.selection[0], [1])
    np.testing.assert_array_equal(twice.selection[1], [1])
    np.testing.assert_array_equal(
        radius_of(twice), radius_of(ensemble)[[1, 7]]
    )


def test_ensemble_load_member(ensemble_parts, ensemble):
    singles, _ = ensemble_parts
    out = ensemble.filter_by_index([7, 6, 0])
    member = out.load_member(1)
    assert isinstance(member, VoidsSingle)
    np.testing.assert_array_equal(member.centers_, singles[1].centers_[[1, 0]])
    np.testing.assert_array_equal(
        radius_of(member), radius_of(singles[1])[[1, 0]]
    )
    assert member.box is singles[1].box
    assert out[1].method == member.method


def test_ensemble_load_member_detects_changed_files(ensemble_parts):
    _, sources = ensemble_parts
    ensemble = VoidsEnsemble.from_sources(sources)
    sources[0].voids = make_single(n_voids=2, seed=1)
    with pytest.raises(ValueError, match="files changed"):
        ensemble.load_member(0)


def test_ensemble_property_length_checked_on_assignment():
    # Every ensemble already holds the framework properties, so a property
    # of the wrong length is rejected as soon as it is registered.
    ensemble = VoidsEnsemble.from_sources([FakeSource(make_single())])
    with pytest.raises(ValueError):
        ensemble.properties_.denv = Radius(radius=np.ones(3))


def test_ensemble_batches(ensemble_parts, ensemble):
    _, sources = ensemble_parts
    batches = list(ensemble.batches(2))
    assert [len(b) for b in batches] == [3, 3, 2, 2, 3, 2]
    np.testing.assert_array_equal(
        np.concatenate([radius_of(b) for b in batches]), radius_of(ensemble)
    )
    assert all(s.loads == 2 for s in sources)  # scan + one load each


def test_ensemble_batches_small_and_empty_members(ensemble_parts, ensemble):
    _, sources = ensemble_parts
    out = ensemble.filter_by_index([0, 1, 14])
    assert [len(b) for b in out.batches(5)] == [1, 1, 1]
    assert [s.loads for s in sources] == [2, 1, 2]  # empty member not loaded


def test_ensemble_batches_releases_previous_boxes():
    """A Box is in a reference cycle (Box <-> BoxPlotter): without the
    gc.collect() in VoidsEnsemble.batches, boxes would pile up."""
    box_refs = []

    @attrs.define
    class FreshSource:
        seed: int

        def load(self):
            voids = make_single(seed=self.seed)
            box_refs.append(weakref.ref(voids.box))
            return voids

    ensemble = VoidsEnsemble.from_sources([FreshSource(i) for i in range(3)])
    box_refs.clear()  # forget the boxes of the initial scan

    gc.disable()  # only the explicit gc.collect() may free cycles
    try:
        # No enumerate(): it caches its last (index, item) tuple, which
        # would keep the previous batch (and its box) alive.
        k = 0
        for batch in ensemble.batches(1):
            alive = [ref() is not None for ref in box_refs]
            assert alive == [False] * k + [True], alive
            del batch
            k += 1
        assert k == 3
    finally:
        gc.enable()


def test_single_n_batches():
    voids = make_single(n_voids=10)
    assert voids.n_batches(3) == len(list(voids.batches(3))) == 3
    with pytest.raises(ValueError):
        voids.n_batches(11)


@pytest.mark.parametrize("n", [1, 2, 5])
def test_ensemble_n_batches_loads_nothing(ensemble_parts, ensemble, n):
    _, sources = ensemble_parts
    filtered = ensemble.filter_by_index([0, 1, 14])  # member 1 empty
    for sample in (ensemble, filtered):
        loads = [s.loads for s in sources]
        expected = sample.n_batches(n)
        assert [s.loads for s in sources] == loads  # nothing loaded
        assert expected == len(list(sample.batches(n)))
    with pytest.raises(ValueError):
        ensemble.n_batches(0)


@pytest.mark.parametrize("n", [0, -1, True, 2.0])
def test_ensemble_batches_invalid(ensemble, n):
    with pytest.raises(ValueError):
        list(ensemble.batches(n))


# =============================================================================
# search_batches
# =============================================================================


def test_search_batches_single_matches_full_search():
    voids = make_single(n_voids=10)
    pairs = list(
        voids.search_batches(
            3, r_min=0.0, r_max=12.0, search_type="fixed_scale"
        )
    )
    assert [len(b) for b, _ in pairs] == [4, 3, 3]
    assert all(len(c.dist) == len(b) for b, c in pairs)
    n_found = np.concatenate([[len(d) for d in c.dist] for _, c in pairs])
    expected = brute_force_counts(
        voids.centers_, voids.box.xyz_, voids.box.size, 12.0
    )
    np.testing.assert_array_equal(n_found, expected)


def test_search_batches_ensemble_order_and_boxes(ensemble_parts, ensemble):
    singles, _ = ensemble_parts
    pairs = list(
        ensemble.search_batches(
            2, r_min=0.0, r_max=12.0, search_type="fixed_scale"
        )
    )
    # same order as properties_ / catalogue_id
    np.testing.assert_array_equal(
        np.concatenate([radius_of(b) for b, _ in pairs]),
        radius_of(ensemble),
    )
    # each batch is searched in its own member's box
    n_found = np.concatenate([[len(d) for d in c.dist] for _, c in pairs])
    expected = np.concatenate(
        [
            brute_force_counts(s.centers_, s.box.xyz_, s.box.size, 12.0)
            for s in singles
        ]
    )
    np.testing.assert_array_equal(n_found, expected)


def test_search_batches_ensemble_scaled_radius(ensemble_parts, ensemble):
    singles, _ = ensemble_parts
    pairs = ensemble.search_batches(2, r_min=0.0, r_max=1.5)  # scaled
    n_found = np.concatenate([[len(d) for d in c.dist] for _, c in pairs])
    expected = np.concatenate(
        [
            brute_force_counts(
                s.centers_, s.box.xyz_, s.box.size, 1.5 * radius_of(s)
            )
            for s in singles
        ]
    )
    np.testing.assert_array_equal(n_found, expected)


def test_search_batches_filtered_ensemble(ensemble_parts, ensemble):
    singles, _ = ensemble_parts
    out = ensemble.filter_by_index([12, 3, 0])
    pairs = list(
        out.search_batches(4, r_min=0.0, r_max=12.0, search_type="fixed_scale")
    )
    n_found = np.concatenate([[len(d) for d in c.dist] for _, c in pairs])
    member0, member2 = singles[0], singles[2]
    expected = np.concatenate(
        [
            brute_force_counts(
                member0.centers_[[3, 0]],
                member0.box.xyz_,
                member0.box.size,
                12.0,
            ),
            brute_force_counts(
                member2.centers_[[2]], member2.box.xyz_, member2.box.size, 12.0
            ),
        ]
    )
    np.testing.assert_array_equal(n_found, expected)


def test_search_batches_is_lazy(ensemble_parts, ensemble):
    _, sources = ensemble_parts
    gen = ensemble.search_batches(1, r_min=0.0, r_max=1.0)
    assert all(s.loads == 1 for s in sources)  # nothing loaded yet
    next(gen)
    assert [s.loads for s in sources] == [2, 1, 1]  # only the first member


def test_search_batches_forwards_validation():
    voids = make_single(with_radius=False)
    with pytest.raises(ValueError):  # scaled_radius without radius
        next(voids.search_batches(1, r_min=0.0, r_max=1.0))
    with pytest.raises(ValueError):
        next(
            make_single().search_batches(
                1, r_min=0.0, r_max=1.0, nn_search_method="bad"
            )
        )
