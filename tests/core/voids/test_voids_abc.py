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

"""Tests for voidfindertk.core.voids.voids_abc."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

import pytest

from voidfindertk.core.catalogue.catalogue import Box
from voidfindertk.core.voids import voids_abc
from voidfindertk.core.voids.distributions import VoidsDistributions
from voidfindertk.core.voids.periodic import VoidsSingle
from voidfindertk.core.voids.plots import VoidsPlotter
from voidfindertk.core.voids.properties import GlobalProperties, Radius
from voidfindertk.core.voids.voids_abc import VoidsABC

# =============================================================================
# HELPERS
# =============================================================================


@attrs.define
class _FakeBatch:
    """Batch that records the arguments of its pair search."""

    ids: np.ndarray = attrs.field()
    calls: list = attrs.field(factory=list)

    def nn_search(self, **kwargs):
        self.calls.append(kwargs)
        return ("counts", tuple(self.ids))


@attrs.define(frozen=True, repr=False, eq=False)
class _Dummy(VoidsABC):
    """Minimal concrete VoidsABC with ``n`` voids and fake batches."""

    _n: int = attrs.field(default=4, alias="n")
    _properties: GlobalProperties = attrs.field(
        factory=GlobalProperties, alias="properties_"
    )

    def __attrs_post_init__(self):
        self._check_properties()

    @property
    def catalogue_id(self):
        return np.zeros(len(self), dtype=int)

    def __len__(self):
        return self._n

    @property
    def volume(self):
        return 1000.0

    @property
    def n_tracers(self):
        return 250

    @property
    def n_catalogues(self):
        return 1

    def filter_by_index(self, index):
        index = np.asarray(index)
        return _Dummy(
            n=len(index), properties_=self._properties.filter_by_index(index)
        )

    def batches(self, n):
        for part in np.array_split(np.arange(len(self)), n):
            yield _FakeBatch(ids=part)

    def n_batches(self, n):
        return n


def _make_single(n_voids=6, n_tracers=1500, size=100.0, seed=0):
    rng = np.random.default_rng(seed)
    x, y, z = rng.uniform(0, size, (3, n_tracers))
    box = Box(size=size, x=x, y=y, z=z, vx=None, vy=None, vz=None, mass=None)
    props = GlobalProperties()
    props.radius = Radius(radius=rng.uniform(5, 10, n_voids))
    return VoidsSingle(
        method="test",
        box=box,
        centers_=rng.uniform(0, size, (n_voids, 3)),
        properties_=props,
    )


def _radius_props(n):
    props = GlobalProperties()
    props.radius = Radius(radius=np.arange(1.0, n + 1.0))
    return props


# =============================================================================
# ABSTRACT INTERFACE
# =============================================================================


def test_cannot_instantiate_abc():
    with pytest.raises(TypeError):
        VoidsABC()


@pytest.mark.parametrize(
    "name",
    [
        "catalogue_id",
        "__len__",
        "volume",
        "n_tracers",
        "n_catalogues",
        "filter_by_index",
        "batches",
        "n_batches",
    ],
)
def test_abstract_members(name):
    assert name in VoidsABC.__abstractmethods__


def test_partial_subclass_is_still_abstract():
    @attrs.define(frozen=True, repr=False, eq=False)
    class _Partial(VoidsABC):
        def __len__(self):
            return 0

    with pytest.raises(TypeError):
        _Partial()


def test_concrete_subclass_instantiates():
    voids = _Dummy()
    assert isinstance(voids, VoidsABC)
    assert len(voids) == 4


# =============================================================================
# PROPERTIES AND CHECKS
# =============================================================================


def test_properties_alias():
    props = _radius_props(4)
    voids = _Dummy(n=4, properties_=props)
    assert voids.properties_ is props


def test_empty_properties_are_allowed():
    assert len(_Dummy(n=5).properties_) == 0


def test_properties_must_be_global_properties():
    with pytest.raises(TypeError, match="GlobalProperties"):
        _Dummy(n=3, properties_={"radius": np.ones(3)})


def test_properties_length_must_match():
    with pytest.raises(ValueError, match="entries but there are"):
        _Dummy(n=3, properties_=_radius_props(4))


def test_mean_density():
    assert _Dummy().mean_density == pytest.approx(250 / 1000.0)


def test_mean_density_of_a_single_box():
    voids = _make_single()
    assert voids.mean_density == pytest.approx(voids.n_tracers / voids.volume)
    assert voids.mean_density == pytest.approx(1500 / 100.0**3)


def test_distribution_is_one_per_sample():
    voids = _Dummy(n=4, properties_=_radius_props(4))
    assert isinstance(voids.distribution, VoidsDistributions)
    assert voids.distribution is voids.distribution
    assert _Dummy().distribution is not voids.distribution


def test_plot_accessor():
    voids = _Dummy()
    plotter = voids.plot
    assert isinstance(plotter, VoidsPlotter)
    assert plotter._voids is voids


# =============================================================================
# SEARCH BATCHES
# =============================================================================


def test_search_batches_with_fake_batches():
    voids = _Dummy(n=5)
    out = list(voids.search_batches(2, r_min=0.0, r_max=3.0, search_type="x"))
    assert len(out) == 2
    ids = np.concatenate([batch.ids for batch, _ in out])
    np.testing.assert_array_equal(ids, np.arange(5))
    for batch, counts in out:
        assert batch.calls == [
            {"r_min": 0.0, "r_max": 3.0, "search_type": "x"}
        ]
        assert counts == ("counts", tuple(batch.ids))


def test_search_batches_is_lazy():
    gen = _Dummy(n=4).search_batches(4, r_min=0.0, r_max=1.0)
    batch, _ = next(gen)
    assert len(batch.ids) == 1


def test_search_batches_on_a_single_box_matches_nn_search():
    voids = _make_single()
    full = voids.nn_search(r_min=0.0, r_max=15.0, search_type="fixed_scale")
    parts = list(
        voids.search_batches(
            3, r_min=0.0, r_max=15.0, search_type="fixed_scale"
        )
    )
    assert len(parts) == voids.n_batches(3)
    sizes = [len(d) for _, counts in parts for d in counts.dist]
    assert sizes == [len(d) for d in full.dist]
    assert sum(len(batch) for batch, _ in parts) == len(voids)


# =============================================================================
# DELEGATION: STATS AND FRAMEWORK
# =============================================================================


def test_stats_delegates_to_void_statistics(monkeypatch):
    calls = {}

    def fake(voids, **kwargs):
        calls["voids"] = voids
        calls.update(kwargs)
        return "result"

    monkeypatch.setattr(voids_abc, "void_statistics", fake)
    voids = _Dummy()
    out = voids.stats(radial_bins=[0, 1, 2], batches=3, extra_kw=7)
    assert out == "result"
    assert calls["voids"] is voids
    assert calls["radial_bins"] == [0, 1, 2]
    assert calls["batches"] == 3
    assert calls["grid_n"] == 12
    assert calls["progress"] is False
    assert calls["extra_kw"] == 7
    np.testing.assert_array_equal(
        calls["sigma_pi_bins"][0], np.linspace(0, 60, 31)
    )
    np.testing.assert_array_equal(
        calls["mu_s_bins"][0], np.linspace(-1, 1, 20)
    )


def test_stats_runs_on_a_single_box():
    voids = _make_single()
    out = voids.stats(
        radial_bins=np.linspace(0, 20, 5),
        mu_s_bins=None,
        sigma_pi_bins=None,
    )
    assert out.single.integrated_density.shape == (len(voids), 4)
    assert out.single.xi_mu_s_map is None


def test_to_framework_delegates(monkeypatch):
    calls = {}

    def fake(voids, batches, **kwargs):
        calls["voids"] = voids
        calls["batches"] = batches
        calls.update(kwargs)
        return "new"

    monkeypatch.setattr(voids_abc._framework, "framework", fake)
    voids = _Dummy()
    out = voids.to_framework(
        4, preset="p", radius="r", geometry="g", r_max=200
    )
    assert out == "new"
    assert calls == {
        "voids": voids,
        "batches": 4,
        "preset": "p",
        "radius": "r",
        "denv": None,
        "tracers": None,
        "velocity": None,
        "geometry": "g",
        "r_max": 200,
    }
