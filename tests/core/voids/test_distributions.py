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

"""Tests for the distributions of a void sample (``voids.distribution``)
and the generic recipes (``distributions.d1``, ``d2``, ``vsf_vef``)."""

# =============================================================================
# IMPORTS
# =============================================================================

import inspect

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402

import numpy as np  # noqa: E402

import pytest  # noqa: E402

from voidfindertk.core.binning import BinArray  # noqa: E402
from voidfindertk.core.catalogue import Box  # noqa: E402
from voidfindertk.core.voids import VoidsDistributions  # noqa: E402
from voidfindertk.core.voids.periodic import VoidsSingle  # noqa: E402
from voidfindertk.core.voids.properties import (  # noqa: E402
    DeltaEnv,
    GlobalProperties,
    Radius,
    Tracers,
)
from voidfindertk.core.voids import distributions as generic  # noqa: E402
from voidfindertk.core.voids.properties.denv.distribution import (  # noqa: E402
    vef,
)
from voidfindertk.core.voids.properties.radius.distribution import (  # noqa: E402
    vsf,
)


# =============================================================================
# FIXTURES
# =============================================================================

N_VOIDS = 400
L_BOX = 100.0


@pytest.fixture
def voids():
    rng = np.random.default_rng(1)
    xyz = rng.uniform(0, L_BOX, size=(20, 3))
    box = Box(
        size=L_BOX, x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2],
        vx=None, vy=None, vz=None, mass=None,
    )
    props = GlobalProperties()
    props.radius = Radius(radius=rng.uniform(5.0, 25.0, N_VOIDS))
    props.denv = DeltaEnv(denv=rng.uniform(-1.0, 0.5, N_VOIDS))
    props.tracers = Tracers(tracers=[[0]] * N_VOIDS)
    centers = rng.uniform(0, L_BOX, size=(N_VOIDS, 3))
    yield VoidsSingle(
        method="t", box=box, centers_=centers, properties_=props
    )
    plt.close("all")


# =============================================================================
# GENERIC RECIPES
# =============================================================================


class TestGenericRecipes:

    def test_d1_matches_the_analytic_values(self):
        values = [0.5] * 4 + [1.5] * 9 + [3.0] * 16
        out = generic.d1(values, [0, 1, 2, 4], volume=10.0)
        expected = np.array([4, 9, 16]) / (10.0 * np.array([1, 1, 2]))
        np.testing.assert_allclose(out.dist, np.log10(expected))
        np.testing.assert_allclose(out.bins, [0.5, 1.5, 3.0])
        np.testing.assert_array_equal(out.counts, [4, 9, 16])

    def test_d1_equals_the_vef(self):
        values = np.random.default_rng(0).uniform(-1, 1, 500)
        edges = np.linspace(-1, 1, 6)
        np.testing.assert_allclose(
            generic.d1(values, edges, 7.0).dist, vef(values, edges, 7.0).vef
        )

    def test_d2_matches_the_analytic_values(self):
        x = [0.5, 0.5, 1.5, 1.5, 1.5]
        y = [0.5, 0.5, 0.5, 2.0, 2.0]
        out = generic.d2(x, y, [0, 1, 2], [0, 1, 3], volume=2.0)
        counts = np.array([[2, 0], [1, 2]])
        np.testing.assert_array_equal(out.counts, counts)
        expected = counts / (2.0 * np.outer([1, 1], [1, 2]))
        with np.errstate(divide="ignore"):
            np.testing.assert_allclose(
                out.dist, np.where(counts > 0, np.log10(expected), np.nan)
            )
        assert np.isnan(out.dist[0, 1])
        np.testing.assert_array_equal(out.edges_x, [0, 1, 2])

    def test_vsf_vef_uses_log10_of_the_radius(self):
        r = [2.0, 2.0, 20.0]
        d = [0.1, 0.1, 0.1]
        out = generic.vsf_vef(r, d, [1, 10, 100], [0, 0.5], volume=1.0)
        np.testing.assert_allclose(out.dist[:, 0], np.log10([2 / 0.5, 1 / 0.5]))

    def test_d2_marginal_over_y_is_the_vsf_counts(self):
        rng = np.random.default_rng(3)
        r, d = rng.uniform(5, 25, 300), rng.uniform(-1, 0, 300)
        edges_r = np.geomspace(5, 25, 6)
        out = generic.vsf_vef(r, d, edges_r, [-1, -0.5, 0], 1.0)
        counts, _ = np.histogram(r, edges_r)
        np.testing.assert_array_equal(out.counts.sum(axis=1), counts)


# =============================================================================
# voids.distribution
# =============================================================================


class TestVoidsDistributions:

    def test_accessor_is_kept_per_sample(self, voids):
        assert isinstance(voids.distribution, VoidsDistributions)
        assert voids.distribution is voids.distribution
        assert voids.distribution._voids is voids
        assert voids.filter_by_index([0]).distribution._voids is not voids

    def test_names_are_the_numeric_properties(self, voids):
        assert voids.distribution.names == ["radius", "denv"]

    def test_names_skip_not_available_properties(self, voids):
        voids.properties_.denv = DeltaEnv(denv=[np.nan] * N_VOIDS)
        assert voids.distribution.names == ["radius"]

    def test_live_view_of_the_properties(self, voids):
        new = Radius(radius=np.linspace(1, 2, N_VOIDS))
        voids.properties_.radius = new
        out = voids.distribution.single("radius")
        assert out.edges[0] == 1.0

    @pytest.mark.parametrize(
        "name, error",
        [("tracers", TypeError), ("velocity", TypeError),
         ("ellipticity", KeyError)],
    )
    def test_only_numeric_properties(self, voids, name, error):
        with pytest.raises(error):
            voids.distribution.single(name)
        with pytest.raises(error):
            voids.distribution.joint("radius", name)


# =============================================================================
# SET
# =============================================================================


class TestSet:

    def test_set_gives_a_property_a_distribution(self, voids):
        speed = Radius(radius=np.linspace(100, 500, N_VOIDS))
        voids.distribution.set(velocity=speed)
        assert voids.distribution.names == ["radius", "denv", "velocity"]
        out = voids.distribution.single("velocity")
        assert out.counts.sum() == N_VOIDS
        # properties_ is not changed
        assert not isinstance(voids.properties_.velocity, Radius)

    def test_set_replaces_the_property_only_here(self, voids):
        voids.distribution.set(radius=Radius(radius=np.full(N_VOIDS, 3.0)))
        np.testing.assert_array_equal(
            voids.distribution._numeric("radius"), 3.0
        )
        assert np.asarray(voids.properties_.radius).max() > 3.0

    @pytest.mark.parametrize(
        "kwargs, error",
        [
            ({"ellipticity": Radius(radius=np.ones(N_VOIDS))}, KeyError),
            ({"velocity": np.ones(N_VOIDS)}, TypeError),
            ({"velocity": Radius(radius=[1.0, 2.0])}, ValueError),
        ],
    )
    def test_set_validates_the_input(self, voids, kwargs, error):
        with pytest.raises(error):
            voids.distribution.set(**kwargs)

    def test_set_is_kept_when_filtering(self, voids):
        speed = Radius(radius=np.arange(N_VOIDS, dtype=float))
        voids.distribution.set(velocity=speed)
        voids.distribution.set_bins("velocity", [0, 100, 400])
        sub = voids.filter_by_index([0, 5, 10])
        np.testing.assert_array_equal(
            sub.distribution._numeric("velocity"), [0, 5, 10]
        )
        assert sub.distribution.bins.velocity == BinArray([0, 100, 400])


# =============================================================================
# BINS
# =============================================================================


class TestBins:

    def test_default_bins_are_50_between_min_and_max(self, voids):
        bins = voids.distribution.bins
        assert set(bins.to_dict) == {"radius", "denv"}
        r = np.asarray(voids.properties_.radius)
        assert len(bins.radius) == 51
        assert bins.radius[0] == r.min() and bins.radius[-1] > r.max()
        assert voids.distribution.single("radius").counts.sum() == N_VOIDS

    def test_set_bins(self, voids):
        voids.distribution.set_bins("radius", [5, 15, 25.1])
        voids.distribution.set_bins("denv", linspace=3)
        out = voids.distribution.joint("radius", "denv")
        assert out.dist.shape == (2, 3)

    def test_set_bins_with_arange_and_linspace(self, voids):
        r = np.asarray(voids.properties_.radius)
        voids.distribution.set_bins("radius", arange=5.0)
        edges = voids.distribution.bins.radius
        assert edges[0] == r.min() and edges[-1] > r.max()
        np.testing.assert_allclose(np.diff(edges), 5.0)
        voids.distribution.set_bins("denv", linspace=2)
        assert len(voids.distribution.bins.denv) == 3

    @pytest.mark.parametrize(
        "name, kwargs, error",
        [
            ("tracers", {"bins": [0, 1]}, TypeError),
            ("ellipticity", {"bins": [0, 1]}, KeyError),
            ("radius", {}, ValueError),
            ("radius", {"bins": [0, 1], "linspace": 3}, ValueError),
            ("radius", {"bins": [1.0]}, ValueError),
            ("radius", {"arange": 0.0}, ValueError),
            ("radius", {"linspace": 2.5}, TypeError),
        ],
    )
    def test_set_bins_validates_the_input(self, voids, name, kwargs, error):
        with pytest.raises(error):
            voids.distribution.set_bins(name, **kwargs)

    def test_set_resets_the_bins(self, voids):
        voids.distribution.set_bins("radius", [5, 15, 25.1])
        voids.distribution.set(
            radius=Radius(radius=np.linspace(1, 2, N_VOIDS))
        )
        assert len(voids.distribution.bins.radius) == 51


# =============================================================================
# GENERIC
# =============================================================================


class TestGeneric:

    def test_single_and_joint(self, voids):
        out = voids.distribution.single("radius")
        expected = generic.d1(
            voids.properties_.radius, voids.distribution.bins.radius,
            voids.volume,
        )
        np.testing.assert_allclose(out.dist, expected.dist)
        out = voids.distribution.joint("radius", "denv")
        assert out.dist.shape == out.counts.shape == (50, 50)
        assert out.counts.sum() == N_VOIDS


# =============================================================================
# PRESET
# =============================================================================


class TestPreset:

    def test_radius_is_the_vsf(self, voids):
        r = np.asarray(voids.properties_.radius)
        out = voids.distribution.preset.radius()
        assert len(out.edges) == 30 + 1
        assert out.edges[0] == r.min() and out.edges[-1] > r.max()
        edges = np.geomspace(5, 25, 5)
        np.testing.assert_allclose(
            voids.distribution.preset.radius(edges).vsf,
            vsf(voids.properties_.radius, edges, voids.volume).vsf,
        )

    def test_denv_is_the_vef(self, voids):
        out = voids.distribution.preset.denv()
        np.testing.assert_array_equal(out.edges, np.linspace(-1, 1, 20))
        np.testing.assert_allclose(
            out.vef,
            vef(voids.properties_.denv, np.linspace(-1, 1, 20),
                voids.volume).vef,
        )

    def test_joint_is_the_vsf_vef_in_both_orders(self, voids):
        rd = voids.distribution.preset.joint("radius", "denv")
        dr = voids.distribution.preset.joint("denv", "radius")
        assert rd.counts.sum() == N_VOIDS
        np.testing.assert_array_equal(dr.counts, rd.counts.T)
        np.testing.assert_array_equal(dr.edges_x, rd.edges_y)
        np.testing.assert_array_equal(dr.edges_y, rd.edges_x)
        np.testing.assert_array_equal(rd.edges_y, np.linspace(-1, 1, 20))

    @pytest.mark.parametrize(
        "pair", [("radius", "radius"), ("radius", "velocity"),
                 ("denv", "tracers")],
    )
    def test_joint_of_other_pairs_is_an_error(self, voids, pair):
        with pytest.raises(ValueError):
            voids.distribution.preset.joint(*pair)

    def test_preset_uses_the_set_properties(self, voids):
        voids.distribution.set(radius=Radius(radius=np.full(N_VOIDS, 3.0)))
        out = voids.distribution.preset.radius([1, 2, 4, 8])
        np.testing.assert_array_equal(out.counts, [N_VOIDS])


# =============================================================================
# GRID
# =============================================================================


class TestGrid:

    @pytest.mark.parametrize("n", [1, 2, 3, 4])
    def test_keys_and_every_void_once(self, voids, n):
        cells = voids.distribution.grid("radius", "denv", n=n)
        assert list(cells) == list(range(1, n * n + 1))
        all_idx = np.concatenate(list(cells.values()))
        np.testing.assert_array_equal(np.sort(all_idx), np.arange(N_VOIDS))

    def test_default_grid_is_12_by_12(self, voids):
        cells = voids.distribution.grid("radius", "denv")
        assert list(cells) == list(range(1, 145))

    def test_cells_hold_the_voids_in_their_ranges(self, voids):
        n = 3
        cells = voids.distribution.grid("radius", "denv", n=n)
        edges_r, edges_d = voids.distribution._grid_edges("radius", "denv", n)
        r = np.asarray(voids.properties_.radius)
        d = np.asarray(voids.properties_.denv)
        for i in range(n):
            for j in range(n):
                idx = cells[i * n + j + 1]
                r_i, d_j = r[idx], d[idx]
                assert np.all((r_i >= edges_r[i]) & (r_i < edges_r[i + 1]))
                assert np.all((d_j >= edges_d[j]) & (d_j < edges_d[j + 1]))

    def test_grid_of_a_set_property(self, voids):
        voids.distribution.set(
            velocity=Radius(radius=np.arange(N_VOIDS) + 1.0)
        )
        cells = voids.distribution.grid("radius", "velocity", n=2)
        assert sum(len(i) for i in cells.values()) == N_VOIDS

    @pytest.mark.parametrize("n, error", [(0, ValueError), (2.0, TypeError)])
    def test_n_is_validated(self, voids, n, error):
        with pytest.raises(error):
            voids.distribution.grid("radius", "denv", n=n)

    def test_only_numeric_properties(self, voids):
        with pytest.raises(TypeError):
            voids.distribution.grid("radius", "tracers")


# =============================================================================
# PLOTS
# =============================================================================


class TestPlots:

    def test_single(self, voids):
        _, ax = plt.subplots()
        assert voids.distribution.plot.single("denv", ax=ax) is ax
        assert "Delta" in ax.get_xlabel()

    def test_joint_map(self, voids):
        _, ax = plt.subplots()
        assert voids.distribution.plot.joint("radius", "denv", ax=ax) is ax
        (mesh,) = ax.collections
        assert mesh.get_array().shape == (50, 50)
        assert mesh.get_cmap().name == "RdBu_r"
        assert "R_V" in ax.get_xlabel() and "Delta" in ax.get_ylabel()
        assert len(ax.figure.axes) == 2  # map + colorbar

    def test_grid_draws_only_the_cells(self, voids):
        _, ax = plt.subplots()
        voids.distribution.plot.joint("radius", "denv", ax=ax)
        out = voids.distribution.plot.grid("radius", "denv", n=3, ax=ax)
        assert out is ax
        assert len(ax.collections) == 3  # map + vertical + horizontal lines
        assert len(ax.figure.axes) == 2
        assert len(ax.texts) == 0

    def test_grid_labels_are_the_keys(self, voids):
        _, ax = plt.subplots()
        voids.distribution.plot.grid("radius", "denv", 2, ax=ax, labels=True)
        assert [t.get_text() for t in ax.texts] == ["1", "2", "3", "4"]
        edges_r, edges_d = voids.distribution._grid_edges("radius", "denv", 2)
        x, y = ax.texts[1].get_position()
        assert edges_r[0] < x < edges_r[1] and edges_d[1] < y < edges_d[2]

    def test_preset_plots(self, voids):
        _, ax = plt.subplots()
        assert voids.distribution.plot.preset.radius(ax=ax) is ax
        np.testing.assert_allclose(
            ax.lines[0].get_ydata(), voids.distribution.preset.radius().vsf
        )
        _, ax = plt.subplots()
        assert voids.distribution.plot.preset.denv(ax=ax) is ax
        _, ax = plt.subplots()
        voids.distribution.plot.preset.joint("denv", "radius", ax=ax)
        assert "Delta" in ax.get_xlabel() and "R_V" in ax.get_ylabel()

    def test_no_bins_arguments_in_the_generic_plots(self, voids):
        for method in (voids.distribution.single, voids.distribution.joint,
                       voids.distribution.plot.single,
                       voids.distribution.plot.joint):
            params = inspect.signature(method).parameters
            assert not {"bins", "bins_x", "bins_y"} & set(params)
