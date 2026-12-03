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

"""Tests for voidfindertk.utils.plot_utils."""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import colors

import numpy as np

import pytest

from voidfindertk.utils import plot_utils

# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture
def ax():
    fig, ax = plt.subplots()
    yield ax
    plt.close(fig)


@pytest.fixture
def ax3d():
    fig = plt.figure()
    ax = fig.add_subplot(111, projection="3d")
    yield ax
    plt.close(fig)


# =============================================================================
# STYLE
# =============================================================================


def test_property_labels():
    assert set(plot_utils.PROPERTY_LABELS) == {
        "radius",
        "denv",
        "velocity",
        "ellipticity",
    }


def test_set_paper_rc():
    with mpl.rc_context():
        plot_utils.set_paper_rc()
        assert mpl.rcParams["font.size"] == 10
        assert mpl.rcParams["axes.labelsize"] == 12
        assert mpl.rcParams["xtick.labelsize"] == 10
        assert mpl.rcParams["ytick.labelsize"] == 10
        assert mpl.rcParams["legend.fontsize"] == 9


def test_paper_style_default_label(ax):
    before = dict(mpl.rcParams)

    @plot_utils.paper_style("LABEL")
    def my_plot(ax):
        """My doc."""
        ax.plot([0, 1], [0, 1])
        ax.set_xlabel("x")
        return ax

    assert my_plot.__name__ == "my_plot"
    assert my_plot.__doc__ == "My doc."

    out = my_plot(ax)
    assert out is ax
    assert [t.get_text() for t in ax.texts] == ["LABEL"]
    text = ax.texts[0]
    assert text.get_position() == (0.97, 0.97)
    assert text.get_ha() == "right"
    assert ax.xaxis.label.get_size() == 12
    major = ax.xaxis.get_major_ticks()[0]
    assert major.tick1line.get_markersize() == 5
    assert major.label1.get_size() == 10
    # minor ticks were turned on
    assert len(ax.xaxis.get_minorticklocs()) > 0
    # global rcParams are unchanged
    assert mpl.rcParams["axes.labelsize"] == before["axes.labelsize"]
    assert mpl.rcParams["font.size"] == before["font.size"]


def test_paper_style_text_override_and_hide(ax):
    @plot_utils.paper_style("LABEL")
    def my_plot(ax):
        return ax

    my_plot(ax, text="custom")
    assert [t.get_text() for t in ax.texts] == ["custom"]

    fig, ax2 = plt.subplots()
    my_plot(ax2, text=None)
    assert len(ax2.texts) == 0
    plt.close(fig)


def test_paper_style_without_label_keeps_interactive(ax):
    @plot_utils.paper_style()
    def my_plot(ax):
        mpl.interactive(True)
        return ax

    was = mpl.is_interactive()
    try:
        my_plot(ax)
        assert len(ax.texts) == 0
        # the interactive mode set during the plot survives rc_context
        assert mpl.is_interactive()
    finally:
        mpl.interactive(was)


# =============================================================================
# KWARGS
# =============================================================================


def test_kwargs_manager():
    kws = {"a": 1, "b": 2, "c": 3}
    removed = plot_utils.kwargs_manager(kws, ["a", "c", "missing"])
    assert removed == {"a": 1, "c": 3}
    assert kws == {"b": 2}


def test_kwargs_manager_nothing_removed():
    kws = {"a": 1}
    assert plot_utils.kwargs_manager(kws, []) == {}
    assert kws == {"a": 1}


def test_colorbar_levels_without_norm():
    out = plot_utils.colorbar_levels(vmin=None, vmax=1, center=0, levels=7)
    assert out.norm is None
    assert out.levels == 7


def test_colorbar_levels_with_norm():
    out = plot_utils.colorbar_levels(vmin=-1, vmax=3, center=0, levels=5)
    assert isinstance(out.norm, colors.TwoSlopeNorm)
    assert out.norm.vmin == -1
    assert out.norm.vcenter == 0
    assert out.norm.vmax == 3
    np.testing.assert_allclose(out.levels, [-1, 0, 1, 2, 3])


def test_colorbar_levels_requires_int():
    with pytest.raises(TypeError, match="levels"):
        plot_utils.colorbar_levels(vmin=0, vmax=1, center=0.5, levels=5.0)


def test_vgcf_xi_map_plot_input_handler_defaults():
    plot_kws = {}
    contour, fcontour, cbar = plot_utils.vgcf_xi_map_plot_input_handler(
        plot_kws
    )
    assert plot_kws == {
        "levels": 10,
        "flevels": 50,
        "center": None,
        "vmin": None,
        "vmax": None,
    }
    assert contour == {
        "levels": 10,
        "colors": "black",
        "linestyles": "--",
        "vmin": None,
        "vmax": None,
    }
    assert fcontour == {"cmap": "RdBu_r", "norm": None}
    assert cbar.norm is None
    assert cbar.levels == 50


def test_vgcf_xi_map_plot_input_handler_custom():
    plot_kws = {
        "levels": 4,
        "flevels": 3,
        "center": 0.0,
        "vmin": -2.0,
        "vmax": 2.0,
        "colors": "red",
        "linestyles": ":",
        "cmap": "viridis",
        "alpha": 0.5,
        "other": "ignored",
    }
    contour, fcontour, cbar = plot_utils.vgcf_xi_map_plot_input_handler(
        plot_kws
    )
    assert contour == {
        "levels": 4,
        "colors": "red",
        "linestyles": ":",
        "vmin": None,
        "vmax": None,
    }
    assert fcontour["cmap"] == "viridis"
    assert fcontour["alpha"] == 0.5
    assert fcontour["norm"] is cbar.norm
    assert isinstance(cbar.norm, colors.TwoSlopeNorm)
    np.testing.assert_allclose(cbar.levels, [-2.0, 0.0, 2.0])


# =============================================================================
# 3D
# =============================================================================


def test_set_axes_equal(ax3d):
    ax3d.set_xlim3d(0, 10)
    ax3d.set_ylim3d(-1, 1)
    ax3d.set_zlim3d(5, 7)
    plot_utils.set_axes_equal(ax3d)
    np.testing.assert_allclose(ax3d.get_xlim3d(), (0, 10))
    np.testing.assert_allclose(ax3d.get_ylim3d(), (-5, 5))
    np.testing.assert_allclose(ax3d.get_zlim3d(), (1, 11))


def test_plot_sphere_on_given_axes(ax3d):
    out = plot_utils.plot_sphere(1.0, 2.0, 3.0, 2.0, alpha=0.3, ax=ax3d)
    assert out is ax3d
    assert len(ax3d.collections) == 1
    assert ax3d.collections[0].get_alpha() == 0.3
    np.testing.assert_allclose(ax3d.get_xlim(), (-2.0, 4.0))
    np.testing.assert_allclose(ax3d.get_ylim(), (-1.0, 5.0))
    np.testing.assert_allclose(ax3d.get_zlim(), (0.0, 6.0))


def test_plot_sphere_creates_axes():
    ax = plot_utils.plot_sphere(0, 0, 0, 1, color="red")
    try:
        assert ax.name == "3d"
        assert len(ax.collections) == 1
    finally:
        plt.close(ax.figure)


# =============================================================================
# GRID / INDEX
# =============================================================================


def test_build_grid_for_contour():
    # a linear field is interpolated exactly by the cubic scheme
    yy, xx = np.mgrid[0:4, 0:5]
    matrix = 2.0 * xx + 3.0 * yy
    X, Y, Z = plot_utils.build_grid_for_contour(matrix, n_dots=9)  # noqa
    assert X.shape == Y.shape == Z.shape == (9, 9)
    np.testing.assert_allclose(X[0], np.linspace(0, 4, 9))
    np.testing.assert_allclose(Y[:, 0], np.linspace(0, 3, 9))
    np.testing.assert_allclose(Z, 2.0 * X + 3.0 * Y, atol=1e-10)


def test_idx():
    assert plot_utils.idx(3) == [3]
    assert plot_utils.idx([1, 2]) == [1, 2]
    arr = np.array([0, 4], dtype=np.int64)
    assert plot_utils.idx(arr) is arr


@pytest.mark.parametrize("bad", [[1.0, 2], ["a"], (1, None)])
def test_idx_error(bad):
    with pytest.raises(ValueError, match="Wrong Index Values"):
        plot_utils.idx(bad)


# =============================================================================
# SLABS
# =============================================================================


@pytest.mark.parametrize(
    "direction, expected",
    [
        ("z", [[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
        ("x", [[0, 1, 0], [0, 0, 1], [1, 0, 0]]),
        ("y", [[0, 0, 1], [1, 0, 0], [0, 1, 0]]),
        ((0, 0, 5), [[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
    ],
)
def test_slab_frame_axes(direction, expected):
    np.testing.assert_allclose(plot_utils.slab_frame(direction), expected)


def test_slab_frame_oblique_is_rotation():
    rng = np.random.default_rng(1)
    for _ in range(5):
        n = rng.normal(size=3)
        frame = plot_utils.slab_frame(n)
        np.testing.assert_allclose(frame @ frame.T, np.eye(3), atol=1e-12)
        np.testing.assert_allclose(np.linalg.det(frame), 1.0)
        np.testing.assert_allclose(frame[2], n / np.linalg.norm(n))
        np.testing.assert_allclose(np.cross(frame[0], frame[1]), frame[2])


@pytest.mark.parametrize("bad", ["w", (0, 0, 0), (1, 2), [[1, 0, 0]]])
def test_slab_frame_errors(bad):
    with pytest.raises(ValueError, match="direction must be"):
        plot_utils.slab_frame(bad)


def test_in_slab():
    points = np.array(
        [[0, 0, 0.0], [0, 0, 1.0], [5, 5, 1.99], [0, 0, 2.0], [0, 0, -1]]
    )
    frame = plot_utils.slab_frame("z")
    mask = plot_utils.in_slab(points, 1.0, 2.0, frame)
    np.testing.assert_array_equal(mask, [False, True, True, False, False])

    frame = plot_utils.slab_frame((1, 1, 0))
    mask = plot_utils.in_slab([[1, 1, 0], [3, 3, 0]], 0.0, 2.0, frame)
    np.testing.assert_array_equal(mask, [True, False])


def test_is_axis_frame():
    assert plot_utils.is_axis_frame(plot_utils.slab_frame("x"))
    assert plot_utils.is_axis_frame(plot_utils.slab_frame((0, 2, 0)))
    assert not plot_utils.is_axis_frame(plot_utils.slab_frame((1, 1, 0)))


@pytest.mark.parametrize(
    "direction, names",
    [("z", ("x", "y")), ("x", ("y", "z")), ("y", ("z", "x"))],
)
def test_slab_labels_axes(direction, names):
    labels = plot_utils.slab_labels(direction)
    assert labels == tuple(rf"Position, ${n}$ [Mpc/h]" for n in names)


def test_slab_labels_oblique():
    assert plot_utils.slab_labels((1, 1, 1)) == (
        r"Position, $u$ [Mpc/h]",
        r"Position, $w$ [Mpc/h]",
    )


@plot_utils.slab_axes
def _slab_plot(points, ax=None, direction="z"):
    ax.scatter(points[:, 0], points[:, 1])
    return ax


def test_slab_axes_default_labels(ax):
    out = _slab_plot(np.zeros((2, 3)), ax=ax, direction="x")
    assert out is ax
    assert ax.get_xlabel() == r"Position, $y$ [Mpc/h]"
    assert ax.get_ylabel() == r"Position, $z$ [Mpc/h]"
    assert ax.get_aspect() == 1.0


def test_slab_axes_positional_direction(ax):
    _slab_plot(np.zeros((2, 3)), ax, "y")
    assert ax.get_xlabel() == r"Position, $z$ [Mpc/h]"


def test_slab_axes_custom_labels(ax):
    _slab_plot(np.zeros((2, 3)), ax=ax, xlabel="A", ylabel="B")
    assert ax.get_xlabel() == "A"
    assert ax.get_ylabel() == "B"


def test_slab_axes_direction_omitted_uses_z(ax):
    _slab_plot(np.zeros((2, 3)), ax=ax)
    assert ax.get_xlabel() == r"Position, $x$ [Mpc/h]"
    assert ax.get_ylabel() == r"Position, $y$ [Mpc/h]"


@pytest.mark.xfail(
    reason="slab_axes uses bound.arguments without apply_defaults(), so "
    "the decorated function's own default direction is ignored ('z' used)",
    strict=True,
)
def test_slab_axes_respects_function_default_direction(ax):
    @plot_utils.slab_axes
    def plot_x(ax=None, direction="x"):
        return ax

    plot_x(ax=ax)
    assert ax.get_xlabel() == r"Position, $y$ [Mpc/h]"
