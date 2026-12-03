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

"""Tests for voidfindertk.core.voids.accessors.accessors_grid_utils."""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib.pyplot as plt

import numpy as np

import pytest

from voidfindertk.core.voids.accessors import accessors_grid_utils as agu

# =============================================================================
# TESTS
# =============================================================================


def test_index_list_array_handler_list():
    index = [np.array([0, 1]), np.array([2])]
    assert agu.index_list_array_handler(index) is index


def test_index_list_array_handler_array():
    index = np.array([0, 1, 2])
    out = agu.index_list_array_handler(index)
    assert isinstance(out, list)
    assert len(out) == 1
    assert out[0] is index


@pytest.mark.parametrize("bad", [3, "abc", (1, 2), None])
def test_index_list_array_handler_invalid(bad):
    with pytest.raises(ValueError, match="index must be list"):
        agu.index_list_array_handler(bad)


def test_apply_smoothing_sigma_zero_is_identity():
    rng = np.random.default_rng(42)
    matrices = rng.normal(size=(4, 7))
    out = agu.apply_smoothing(list(matrices), sigma=0)
    assert out.shape == (4, 7)
    np.testing.assert_allclose(out, matrices)


def test_apply_smoothing_constant_matrix_unchanged():
    matrices = np.full((5, 6), 3.5)
    out = agu.apply_smoothing(matrices, sigma=1.0)
    np.testing.assert_allclose(out, 3.5)


def test_apply_smoothing_reduces_variance():
    rng = np.random.default_rng(1)
    matrices = rng.normal(size=(10, 10))
    out = agu.apply_smoothing(matrices)
    assert out.shape == matrices.shape
    assert out.std() < matrices.std()
    np.testing.assert_allclose(out.mean(), matrices.mean(), atol=0.1)


def test_mids():
    arr = np.array([0.0, 2.0, 4.0, 10.0])
    np.testing.assert_allclose(agu._mids(arr), [1.0, 3.0, 7.0])


def test_plot_single():
    radial_bins = np.linspace(0.0, 2.0, 6)
    # profiles shape: (n_radial_bins, n_profiles) -> transposed inside
    rng = np.random.default_rng(0)
    profiles = rng.normal(size=(5, 3))
    global_cmap_bins = np.array([10.0, 20.0, 30.0, 40.0])
    cmap_bins = np.array([15.0, 25.0, 35.0])

    fig, ax = plt.subplots()
    out = agu.plot_single(
        profiles=profiles,
        radial_bins=radial_bins,
        global_cmap_bins=global_cmap_bins,
        cmap_bins=cmap_bins,
        ax=ax,
    )

    assert out is ax
    assert len(ax.lines) == 3
    for line, prof in zip(ax.lines, profiles.T):
        np.testing.assert_allclose(line.get_xdata(), agu._mids(radial_bins))
        np.testing.assert_allclose(line.get_ydata(), prof)
    # Colors are different since they map different values
    colors = {tuple(line.get_color()) for line in ax.lines}
    assert len(colors) == 3
    assert ax.cbar.mappable.norm.vmin == 10.0
    assert ax.cbar.mappable.norm.vmax == 40.0
    plt.close(fig)


def test_plot_single_default_ax():
    fig = plt.figure()
    profiles = np.ones((4, 2))
    ax = agu.plot_single(
        profiles=profiles,
        radial_bins=np.arange(5.0),
        global_cmap_bins=np.array([0.0, 1.0]),
        cmap_bins=np.array([0.2, 0.8]),
        ax=None,
    )
    assert ax is fig.axes[0]
    assert len(ax.lines) == 2
    plt.close(fig)
