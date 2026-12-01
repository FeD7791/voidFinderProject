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
and the generic recipes (``properties.distribution``)."""

# =============================================================================
# IMPORTS
# =============================================================================

import inspect

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402

import numpy as np  # noqa: E402

import pytest  # noqa: E402

from voidfindertk.core.catalogue import Box  # noqa: E402
from voidfindertk.core.voids import VoidsDistributions  # noqa: E402
from voidfindertk.core.voids.periodic import VoidsSingle  # noqa: E402
from voidfindertk.core.voids.properties import (  # noqa: E402
    DeltaEnv,
    GlobalProperties,
    Radius,
    Tracers,
)
from voidfindertk.core.voids.properties import (  # noqa: E402
    distribution as generic,
)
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

    def test_accessor(self, voids):
        assert isinstance(voids.distribution, VoidsDistributions)
        assert voids.distribution._voids is voids
        assert voids.filter_by_index([0]).distribution._voids is not voids

    def test_names_are_the_numeric_properties(self, voids):
        assert voids.distribution.names == ["radius", "denv"]

    def test_names_skip_not_available_properties(self, voids):
        voids.properties_.denv = DeltaEnv(denv=[np.nan] * N_VOIDS)
        assert voids.distribution.names == ["radius"]

    def test_d1_and_d2_default_bins_are_those_of_the_properties(self, voids):
        bins = voids.properties_.bins
        out = voids.distribution.d1("radius")
        np.testing.assert_array_equal(out.edges, bins.radius)
        assert out.counts.sum() == N_VOIDS  # the max is in the last bin

        voids.properties_.set_bins("denv", linspace=4)
        out = voids.distribution.d2("radius", "denv")
        np.testing.assert_array_equal(out.edges_y, voids.properties_.bins.denv)

    def test_vsf_default_bins_are_30_log_spaced(self, voids):
        r = np.asarray(voids.properties_.radius)
        edges = voids.distribution.vsf().edges
        assert len(edges) == 30 + 1
        assert edges[0] == r.min() and edges[-1] > r.max()
        np.testing.assert_allclose(np.diff(np.log10(edges)),
                                   np.diff(np.log10(edges))[0])
        # independent of properties_.bins
        voids.properties_.set_bins("radius", linspace=4)
        np.testing.assert_array_equal(voids.distribution.vsf().edges, edges)

    def test_vef_default_bins(self, voids):
        np.testing.assert_array_equal(
            voids.distribution.vef().edges, np.linspace(-1, 1, 20)
        )

    def test_vsf_vef_default_bins(self, voids):
        out = voids.distribution.vsf_vef()
        np.testing.assert_array_equal(
            out.edges_x, voids.distribution.vsf().edges
        )
        np.testing.assert_array_equal(out.edges_y, np.linspace(-1, 1, 20))

    def test_vsf_and_vef_get_the_property_and_volume(self, voids):
        edges_r, edges_d = np.geomspace(5, 25, 5), np.linspace(-1, 0.5, 4)
        out = voids.distribution.vsf(edges_r)
        expected = vsf(voids.properties_.radius, edges_r, voids.volume)
        np.testing.assert_allclose(out.vsf, expected.vsf)
        out = voids.distribution.vef(edges_d)
        expected = vef(voids.properties_.denv, edges_d, voids.volume)
        np.testing.assert_allclose(out.vef, expected.vef)

    def test_d2_and_vsf_vef(self, voids):
        out = voids.distribution.d2("radius", "denv")
        n = 50
        assert out.dist.shape == out.counts.shape == (n, n)
        assert out.counts.sum() == N_VOIDS
        out = voids.distribution.vsf_vef([5, 10, 30], [-1, 0, 1])
        assert out.counts.sum() == N_VOIDS

    @pytest.mark.parametrize(
        "name, error", [("tracers", TypeError), ("ellipticity", KeyError)]
    )
    def test_only_numeric_properties(self, voids, name, error):
        with pytest.raises(error):
            voids.distribution.d1(name)
        with pytest.raises(error):
            voids.distribution.d2("radius", name)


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

    def test_cells_hold_the_voids_in_their_ranges(self, voids):
        n = 3
        cells = voids.distribution.grid("radius", "denv", n=n)
        edges_r, edges_d = voids.distribution.grid_edges("radius", "denv", n)
        r = np.asarray(voids.properties_.radius)
        d = np.asarray(voids.properties_.denv)
        for i in range(n):
            for j in range(n):
                idx = cells[i * n + j + 1]
                assert np.all((r[idx] >= edges_r[i]) & (r[idx] < edges_r[i + 1]))
                assert np.all((d[idx] >= edges_d[j]) & (d[idx] < edges_d[j + 1]))

    def test_edges_span_min_to_max(self, voids):
        edges_r, _ = voids.distribution.grid_edges("radius", "denv", 4)
        r = np.asarray(voids.properties_.radius)
        assert len(edges_r) == 5
        assert edges_r[0] == r.min() and edges_r[-1] > r.max()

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

    def test_vsf_and_vef(self, voids):
        _, ax = plt.subplots()
        assert voids.distribution.plot.vsf(ax=ax) is ax
        np.testing.assert_allclose(
            ax.lines[0].get_ydata(), voids.distribution.vsf().vsf
        )
        _, ax = plt.subplots()
        assert voids.distribution.plot.vef(ax=ax) is ax
        assert len(ax.lines) == 1

    def test_d1(self, voids):
        _, ax = plt.subplots()
        assert voids.distribution.plot.d1("denv", ax=ax) is ax
        assert "Delta" in ax.get_xlabel()

    def test_d2_map(self, voids):
        _, ax = plt.subplots()
        assert voids.distribution.plot.d2("radius", "denv", ax=ax) is ax
        (mesh,) = ax.collections
        n = 50
        assert mesh.get_array().shape == (n, n)
        assert "R_V" in ax.get_xlabel() and "Delta" in ax.get_ylabel()
        assert len(ax.figure.axes) == 2  # map + colorbar

    def test_maps_use_rdbu_r_by_default(self, voids):
        _, ax = plt.subplots()
        voids.distribution.plot.d2("radius", "denv", ax=ax)
        assert ax.collections[0].get_cmap().name == "RdBu_r"
        _, ax = plt.subplots()
        voids.distribution.plot.d2("radius", "denv", ax=ax, cmap="viridis")
        assert ax.collections[0].get_cmap().name == "viridis"

    def test_grid_draws_only_the_cells(self, voids):
        _, ax = plt.subplots()
        voids.distribution.plot.d2("radius", "denv", ax=ax)
        out = voids.distribution.plot.grid("radius", "denv", n=3, ax=ax)
        assert out is ax
        assert len(ax.collections) == 3  # map + vertical + horizontal lines
        assert len(ax.figure.axes) == 2  # one colorbar only
        assert len(ax.texts) == 0

    def test_grid_alone_has_no_map(self, voids):
        _, ax = plt.subplots()
        voids.distribution.plot.grid("radius", "denv", n=2, ax=ax, colors="r")
        vlines, hlines = ax.collections
        assert len(ax.figure.axes) == 1
        np.testing.assert_allclose(vlines.get_colors()[0][:3], [1, 0, 0])

    def test_grid_labels_are_the_keys(self, voids):
        _, ax = plt.subplots()
        voids.distribution.plot.grid("radius", "denv", 2, ax=ax, labels=True)
        assert [t.get_text() for t in ax.texts] == ["1", "2", "3", "4"]
        edges_r, edges_d = voids.distribution.grid_edges("radius", "denv", 2)
        # key 2: first radius cell, second denv cell
        x, y = ax.texts[1].get_position()
        assert edges_r[0] < x < edges_r[1] and edges_d[1] < y < edges_d[2]

    def test_grid_uses_the_current_axes_by_default(self, voids):
        _, ax = plt.subplots()
        assert voids.distribution.plot.grid("radius", "denv") is ax

    def test_d2_map_uses_only_the_bins_of_the_properties(self, voids):
        voids.properties_.set_bins("radius", [5, 15, 25.1])
        voids.properties_.set_bins("denv", linspace=3)
        _, ax = plt.subplots()
        voids.distribution.plot.d2("radius", "denv", ax=ax)
        # the mesh holds (y, x): 3 denv bins, 2 radius bins
        assert ax.collections[0].get_array().shape == (3, 2)
        for method in (voids.distribution.d1, voids.distribution.d2,
                       voids.distribution.plot.d1, voids.distribution.plot.d2):
            params = inspect.signature(method).parameters
            assert not {"bins", "bins_x", "bins_y"} & set(params)

    def test_default_grid_is_12_by_12(self, voids):
        cells = voids.distribution.grid("radius", "denv")
        assert list(cells) == list(range(1, 145))
