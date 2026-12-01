#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.
# =============================================================================
# =============================================================================
# DOCS
# =============================================================================
# =============================================================================
# DOCS
# =============================================================================

"""Tests for the plot accessor of the void samples (``voids.plot``)."""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402

import numpy as np  # noqa: E402

import pytest  # noqa: E402

from voidfindertk.core.catalogue import Box  # noqa: E402
from voidfindertk.core.frameworks.strategies.geometry import (  # noqa: E402
    sphere_geometry,
)
from voidfindertk.core.voids import VoidsPlotter  # noqa: E402
from voidfindertk.core.voids.periodic import VoidsSingle  # noqa: E402
from voidfindertk.core.voids.properties import (  # noqa: E402
    DeltaEnv,
    Geometry,
    GlobalProperties,
    Radius,
    Velocity,
)
from voidfindertk.utils.plot_utils import paper_style, slab_frame  # noqa: E402,E501


# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture
def voids():
    """Three spherical voids in a box of side 100: two in the slab (50, 60),
    one of them crossing the edge of the box, and one outside it."""
    rng = np.random.default_rng(0)
    xyz = rng.uniform(0, 100, size=(50, 3))
    box = Box(
        size=100.0, x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2],
        vx=None, vy=None, vz=None, mass=None,
    )
    vertices, faces = sphere_geometry([5.0, 5.0, 5.0], n_points=200)
    props = GlobalProperties()
    props.radius = Radius(radius=[5.0, 5.0, 5.0])
    props.denv = DeltaEnv(denv=[-0.5, 0.1, 0.3])
    props.geometry = Geometry(vertices=vertices, faces=faces)
    props.velocity = Velocity(
        velocity=[[100.0, 0.0, 5.0], [np.nan] * 3, [0.0, 1.0, 0.0]]
    )
    centers = [[50.0, 50.0, 55.0], [2.0, 50.0, 54.0], [50.0, 50.0, 20.0]]
    yield VoidsSingle(
        method="t", box=box, centers_=centers, properties_=props
    )
    plt.close("all")


# =============================================================================
# TESTS
# =============================================================================


def test_voids_have_a_plotter(voids):
    assert isinstance(voids.plot, VoidsPlotter)
    assert voids.plot._voids is voids
    assert voids.filter_by_index([0]).plot._voids is not voids
    assert "geometry" in repr(voids.plot)


def test_geometry_slice_gets_centers_and_box(voids):
    fig, ax = plt.subplots()
    out = voids.plot.geometry.slice(50, 60, ax=ax)
    assert out is ax
    assert len(ax.patches) == 3  # one void + one wrapped twice
    assert ax.get_xlim() == (0, 100.0)


def test_velocity_slice_projects_on_the_plane(voids):
    fig, ax = plt.subplots()
    out = voids.plot.velocity.slice(50, 60, ax=ax)
    assert out is ax
    (arrows,) = ax.collections
    # void 1 has no velocity, void 2 is out of the slab
    np.testing.assert_array_equal(arrows.get_offsets(), [[50, 50]])
    np.testing.assert_array_equal(arrows.U, [100.0])
    np.testing.assert_array_equal(arrows.V, [0.0])


def test_slab_plots_along_x(voids):
    fig, ax = plt.subplots()
    voids.plot.centers.slice(45, 55, ax=ax, direction="x")
    voids.plot.velocity.slice(45, 55, ax=ax, direction="x")
    voids.plot.geometry.slice(45, 55, ax=ax, direction="x")
    points, arrows = ax.collections
    # voids 0 and 2 (x = 50), in the axes (y, z)
    np.testing.assert_array_equal(points.get_offsets(), [[50, 55], [50, 20]])
    np.testing.assert_array_equal(arrows.U, [0.0, 1.0])
    np.testing.assert_array_equal(arrows.V, [5.0, 0.0])
    assert len(ax.patches) == 2


def test_slab_plots_on_the_same_axes_as_the_box(voids):
    fig, ax = plt.subplots()
    voids.box.plot.slice(min=50, max=60, ax=ax)
    voids.plot.geometry.slice(min=50, max=60, ax=ax)
    voids.plot.centers.slice(min=50, max=60, ax=ax)
    box_points, centers = ax.collections
    z = voids.box.xyz_[:, 2]
    assert len(box_points.get_offsets()) == np.sum((z >= 50) & (z < 60))
    assert len(centers.get_offsets()) == 2


def test_box_slice_oblique_direction(voids):
    fig, ax = plt.subplots()
    voids.box.plot.slice(40, 80, ax=ax, direction=(0, 1, 1))
    frame = slab_frame((0, 1, 1))
    s = voids.box.xyz_ @ frame[2]
    (points,) = ax.collections
    assert len(points.get_offsets()) == np.sum((s >= 40) & (s < 80))


@pytest.mark.parametrize("direction", ["w", (0, 0, 0), (1, 0)])
def test_invalid_direction(voids, direction):
    with pytest.raises(ValueError, match="direction"):
        voids.plot.centers.slice(50, 60, direction=direction)


def test_slab_frame():
    np.testing.assert_array_equal(slab_frame("z"), np.eye(3))
    np.testing.assert_array_equal(slab_frame("x")[:2], [[0, 1, 0], [0, 0, 1]])
    np.testing.assert_array_equal(slab_frame("y")[:2], [[0, 0, 1], [1, 0, 0]])
    frame = slab_frame((0, 2, 2))
    np.testing.assert_allclose(frame @ frame.T, np.eye(3), atol=1e-12)
    np.testing.assert_allclose(np.linalg.det(frame), 1.0)
    np.testing.assert_allclose(frame[2], [0, 1, 1] / np.sqrt(2))


@pytest.mark.parametrize(
    "direction, labels",
    [("z", "xy"), ("x", "yz"), ("y", "zx"), ((0, 1, 1), "uw")],
)
def test_slab_plots_label_the_plane_axes(voids, direction, labels):
    fig, ax = plt.subplots()
    voids.plot.centers.slice(40, 60, ax=ax, direction=direction)
    assert f"${labels[0]}$" in ax.get_xlabel()
    assert f"${labels[1]}$" in ax.get_ylabel()
    assert ax.get_aspect() == 1.0


def test_slab_plots_accept_labels_and_text(voids):
    fig, ax = plt.subplots()
    voids.box.plot.slice(50, 60, ax=ax, xlabel="a", ylabel="b", text="t")
    assert (ax.get_xlabel(), ax.get_ylabel()) == ("a", "b")
    assert ax.texts[0].get_text() == "t"


def test_slab_plots_do_not_change_rc_params(voids):
    before = dict(matplotlib.rcParams)
    fig, ax = plt.subplots()
    voids.plot.geometry.slice(50, 60, ax=ax)
    assert ax.xaxis.label.get_size() == 12
    assert dict(matplotlib.rcParams) == before


@pytest.mark.parametrize("turned_on", [False, True])
def test_paper_style_keeps_the_interactive_mode_set_while_plotting(turned_on):
    """IPython turns the interactive mode on when the first figure of a
    notebook is created; if that happens inside the plot, it must stay on
    after it (otherwise no later figure is shown automatically)."""

    @paper_style()
    def a_plot(ax=None):
        if turned_on:
            matplotlib.interactive(True)  # what IPython does
        return plt.gca() if ax is None else ax

    was = matplotlib.is_interactive()
    matplotlib.interactive(False)
    a_plot()
    assert matplotlib.is_interactive() is turned_on
    matplotlib.interactive(was)
