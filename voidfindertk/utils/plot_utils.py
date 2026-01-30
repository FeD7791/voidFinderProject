#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================

"""Plot utilities."""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib.pyplot as plt
from matplotlib import colors

import numpy as np

from scipy.interpolate import griddata


from . import format_outputs, validators


# =============================================================================
# FUNCTIONS
# =============================================================================


def kwargs_manager(plot_kws:dict, removed_keywords:list):
    """Removes keywords from plot_kws and returns them in a new dictionary."""
    new_dict = {}
    for key in removed_keywords:
        if key in plot_kws:
            new_dict = new_dict | {key : plot_kws.pop(key)}
    return new_dict


def vgcf_xi_map_plot_input_handler(plot_kws: dict):

    plot_kws.setdefault("levels", 10)
    plot_kws.setdefault("flevels", 50)
    plot_kws.setdefault("center", None)
    plot_kws.setdefault("vmin", None)
    plot_kws.setdefault("vmax", None)

    contour_kws = format_outputs.kwargs_filter(
        plot_kws, filter_values=["colors", "linestyles", "levels"]
    )
    contour_kws.setdefault("colors", "black")
    contour_kws.setdefault("linestyles", "--")
    contour_kws.setdefault("vmin", None)
    contour_kws.setdefault("vmax", None)

    fcontour_kws = format_outputs.kwargs_filter(
        plot_kws, filter_values=["cmap", "alpha"]
    )

    fcontour_kws.setdefault("cmap", "RdBu_r")
    cbar_levels = colorbar_levels(
        vmin=plot_kws["vmin"],
        vmax=plot_kws["vmax"],
        center=plot_kws["center"],
        levels=plot_kws["flevels"],
    )

    fcontour_kws.setdefault("norm", cbar_levels.norm)

    return contour_kws, fcontour_kws, cbar_levels


def colorbar_levels(vmin, vmax, center, levels):
    """Returns colorbar norm"""
    validators.integer_validator(levels, name="levels")
    if vmin is None or vmax is None or center is None:
        norm = None
        levels = levels
    else:
        norm = colors.TwoSlopeNorm(vmin=vmin, vcenter=center, vmax=vmax)
        levels = np.linspace(vmin, vmax, levels)
    return format_outputs.Namespace(norm=norm, levels=levels)


def set_axes_equal(ax):
    """Set equal aspect ratio for 3D plot axes."""
    x_limits = ax.get_xlim3d()
    y_limits = ax.get_ylim3d()
    z_limits = ax.get_zlim3d()

    x_range = abs(x_limits[1] - x_limits[0])
    x_middle = np.mean(x_limits)
    y_range = abs(y_limits[1] - y_limits[0])
    y_middle = np.mean(y_limits)
    z_range = abs(z_limits[1] - z_limits[0])
    z_middle = np.mean(z_limits)

    plot_radius = 0.5 * max([x_range, y_range, z_range])

    ax.set_xlim3d([x_middle - plot_radius, x_middle + plot_radius])
    ax.set_ylim3d([y_middle - plot_radius, y_middle + plot_radius])
    ax.set_zlim3d([z_middle - plot_radius, z_middle + plot_radius])


def plot_sphere(x, y, z, r, alpha=0.5, ax=None, color="blue"):
    """
    Plot a 3D sphere centered at (x, y, z) with radius r and given \
    transparency.

    Parameters:
    - x, y, z: float — Center coordinates of the sphere
    - r: float — Radius of the sphere
    - alpha: float — Transparency (0 to 1)
    - ax: matplotlib 3D Axes — Optional; if None, a new figure is created
    - color: str — Sphere color

    Returns:
    - ax: The matplotlib 3D Axes with the plotted sphere
    """
    # Sphere surface parameterization
    u = np.linspace(0, 2 * np.pi, 50)
    v = np.linspace(0, np.pi, 50)
    xs = x + r * np.outer(np.cos(u), np.sin(v))
    ys = y + r * np.outer(np.sin(u), np.sin(v))
    zs = z + r * np.outer(np.ones_like(u), np.cos(v))

    # Create a new figure/axes if needed
    if ax is None:
        fig = plt.figure()
        ax = fig.add_subplot(111, projection="3d")

    # Plot the sphere surface
    ax.plot_surface(xs, ys, zs, color=color, alpha=alpha, edgecolor="k")

    # Optional: Adjust limits to fit the sphere (if user doesn't set their own)
    max_range = r * 1.5
    ax.set_xlim(x - max_range, x + max_range)
    ax.set_ylim(y - max_range, y + max_range)
    ax.set_zlim(z - max_range, z + max_range)
    # ax.set_box_aspect([1, 1, 1])  # Equal aspect ratio (Matplotlib ≥3.3)

    return ax


def build_grid_for_contour(matrix, n_dots):

    # Grid of original data
    x = np.arange(matrix.shape[1])
    y = np.arange(matrix.shape[0])
    X, Y = np.meshgrid(x, y)  # noqa: N806

    # Create fine grid
    x_fine = np.linspace(x.min(), x.max(), n_dots)
    y_fine = np.linspace(y.min(), y.max(), n_dots)
    X_fine, Y_fine = np.meshgrid(x_fine, y_fine)  # noqa: N806

    # Interpolate onto fine grid
    Z_fine = griddata(  # noqa: N806
        (X.ravel(), Y.ravel()),  # noqa: N806
        matrix.ravel(),  # values at those points
        (X_fine, Y_fine),  # noqa: N806
        method="cubic",
    )

    return X_fine, Y_fine, Z_fine  # noqa: N806


def build_full_quadrants_shape_for_countour(matrix, n_dots):
    X_fine, Y_fine, Z_fine = build_grid_for_contour(  # noqa: N806
        matrix=matrix, n_dots=n_dots
    )

    Z_upper = np.concatenate(  # noqa: N806
        [
            np.rot90(Z_fine, k=2),  # noqa: N806
            np.rot90(np.flip(Z_fine, axis=1), k=2),  # noqa: N806
        ],
        axis=1,
    )
    Z_lower = np.concatenate(  # noqa: N806
        [np.rot90(np.flip(Z_fine, axis=1), k=0), Z_fine], axis=1  # noqa: N806
    )
    Z_full = np.concatenate([Z_upper, Z_lower], axis=0)  # noqa: N806

    # Build full X and Y grids
    n = Z_fine.shape[0]  # noqa: N806
    x = np.linspace(-n, n, Z_full.shape[1])  # noqa: N806
    y = np.linspace(-n, n, Z_full.shape[0])  # noqa: N806
    X_full, Y_full = np.meshgrid(x, y)  # noqa: N806

    return X_full, Y_full, Z_full  # noqa: N806


def idx(idx):
    """Manages index for multiplots (diff profiles)."""
    if isinstance(idx, int):
        idx_ = [idx]
    else:
        if np.all(list(map(lambda x: isinstance(x, (int, np.int64)), idx))):
            idx_ = idx
        else:
            raise ValueError("Wrong Index Values")
    return idx_
