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

"""Plot utilities."""

# =============================================================================
# IMPORTS
# =============================================================================

import functools
import inspect

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import colors

import numpy as np

from scipy.interpolate import griddata


from . import format_outputs, validators

# =============================================================================
# STYLE
# =============================================================================


#: Axis label of each property, by its ``properties_`` name.
PROPERTY_LABELS = {
    "radius": r"Void radius, $R_V$ [Mpc/h]",
    "denv": r"Environment, $\Delta_{\rm env}$",
    "velocity": r"Void velocity, $v_V$ [km/s]",
    "ellipticity": r"Ellipticity, $e$",
}


def set_paper_rc():
    """Set the matplotlib font sizes used for paper figures.

    Updates the global ``matplotlib.rcParams`` (font, axis label and tick
    label sizes), so later figures keep this style. Use
    ``matplotlib.rc_context()`` around your code to keep it local (as
    :func:`paper_style` does).
    """
    mpl.rcParams.update(
        {
            "font.size": 10,
            "axes.labelsize": 12,
            "xtick.labelsize": 10,
            "ytick.labelsize": 10,
            "legend.fontsize": 9,
        }
    )


def paper_style(label=None):
    r"""Decorate a plotting function that returns an ``Axes``.

    The decorated function:

    1. plots inside ``matplotlib.rc_context()`` with :func:`set_paper_rc`,
       so the global ``rcParams`` (and later figures) are not changed;
       only the interactive mode is kept, as the plot left it (IPython
       turns it on with the first figure of a notebook),
    2. sizes the axis labels and tick labels with those rcParams (also when
       the user passes an ``ax`` created before),
    3. draws major and minor ticks pointing inwards on every side,
    4. writes ``label`` in the upper right corner of the axes.

    Parameters
    ----------
    label : str, optional
        Default text written inside the axes. ``None`` writes nothing.

    Returns
    -------
    callable
        The decorator. The decorated function accepts an extra keyword
        ``text`` that replaces ``label`` (``text=None`` hides it).

    Examples
    --------
    >>> @paper_style(r"$\\xi(r)$")
    ... def my_plot(ax):
    ...     ax.plot([0, 1], [0, 1])
    ...     return ax
    >>> my_plot(ax)                 # with the default label
    >>> my_plot(ax, text="custom")  # replace the label
    """

    def decorator(method):
        @functools.wraps(method)
        def wrapper(*args, text=label, **kwargs):
            with mpl.rc_context():
                set_paper_rc()
                ax = method(*args, **kwargs)
                ax.xaxis.label.set_size(mpl.rcParams["axes.labelsize"])
                ax.yaxis.label.set_size(mpl.rcParams["axes.labelsize"])
                ax.minorticks_on()
                ax.tick_params(
                    axis="both",
                    which="major",
                    direction="in",
                    length=5,
                    width=1.0,
                    top=True,
                    right=True,
                    labelsize=mpl.rcParams["xtick.labelsize"],
                )
                ax.tick_params(
                    axis="both",
                    which="minor",
                    direction="in",
                    length=2.5,
                    width=0.8,
                    top=True,
                    right=True,
                )
                if text:
                    ax.text(
                        0.97,
                        0.97,
                        text,
                        transform=ax.transAxes,
                        ha="right",
                        va="top",
                        fontsize=12,
                    )
                interactive = mpl.is_interactive()
            # rc_context reverts every rcParam, also "interactive". IPython
            # turns it on when the first figure of the session is created,
            # which may happen inside the context: keep it, or no later
            # figure is shown automatically in a notebook.
            mpl.interactive(interactive)
            return ax

        return wrapper

    return decorator


# =============================================================================
# FUNCTIONS
# =============================================================================


def kwargs_manager(plot_kws: dict, removed_keywords: list):
    """Removes keywords from plot_kws and returns them in a new dictionary."""
    new_dict = {}
    for key in removed_keywords:
        if key in plot_kws:
            new_dict = new_dict | {key: plot_kws.pop(key)}
    return new_dict


def vgcf_xi_map_plot_input_handler(plot_kws: dict):
    """Split ``plot_kws`` into the arguments of a contour plot.

    Sets defaults in ``plot_kws`` (``levels=10``, ``flevels=50`` and
    ``center``, ``vmin``, ``vmax`` to None) and builds the keyword arguments
    of the line contours and of the filled contours.

    Parameters
    ----------
    plot_kws : dict
        Plot keyword arguments; it is modified in place.

    Returns
    -------
    contour_kws : dict
        ``colors`` (default ``"black"``), ``linestyles`` (default ``"--"``)
        and ``levels`` for the line contours, plus ``vmin`` and ``vmax`` set
        to None.
    fcontour_kws : dict
        ``cmap`` (default ``"RdBu_r"``), ``alpha`` and ``norm`` for the
        filled contours.
    cbar_levels : Namespace
        Output of :func:`colorbar_levels` (``norm`` and ``levels``).
    """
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
    """Returns colorbar norm."""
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
    """Plot a 3D sphere centered at (x, y, z) with radius r.

    Plot a 3D sphere centered at (x, y, z) with radius r and given \
    transparency.

    Parameters
    ----------
    - x, y, z: float — Center coordinates of the sphere
    - r: float — Radius of the sphere
    - alpha: float — Transparency (0 to 1)
    - ax: matplotlib 3D Axes — Optional; if None, a new figure is created
    - color: str — Sphere color

    Returns
    -------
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
    """Interpolate a matrix onto a finer regular grid.

    The matrix is taken as the values on the grid of its column (x) and row
    (y) indices and interpolated with cubic ``scipy.interpolate.griddata``.

    Parameters
    ----------
    matrix : numpy.ndarray, shape (ny, nx)
        Values to interpolate.
    n_dots : int
        Number of points of the fine grid along each axis.

    Returns
    -------
    X_fine, Y_fine, Z_fine : numpy.ndarray, shape (n_dots, n_dots)
        Coordinates of the fine grid and the interpolated values.
    """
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


# =============================================================================
# SLABS
# =============================================================================

_SLAB_AXES = {"x": (1.0, 0.0, 0.0), "y": (0.0, 1.0, 0.0), "z": (0.0, 0.0, 1.0)}


def slab_frame(direction):
    """Axes of a slab with normal ``direction``, rows ``(u, w, n)``.

    ``n`` is the unit normal; ``(u, w)`` are the axes of the plots of the
    slab, with ``u x w = n``. For the coordinate axes they are the other two
    coordinates in cyclic order: ``"z"`` -> (x, y), ``"x"`` -> (y, z),
    ``"y"`` -> (z, x).

    Parameters
    ----------
    direction : {"x", "y", "z"} or array_like, shape (3,)
        Normal of the slab; it does not need to be a unit vector.

    Returns
    -------
    numpy.ndarray, shape (3, 3)
        A rotation: ``points @ frame.T`` are the coordinates ``(u, w, n)``.
    """
    if isinstance(direction, str):
        if direction not in _SLAB_AXES:
            raise ValueError(
                f"direction must be 'x', 'y', 'z' or a 3D vector, "
                f"got {direction!r}."
            )
        direction = _SLAB_AXES[direction]
    n = np.asarray(direction, dtype=float)
    if n.shape != (3,) or not np.linalg.norm(n) > 0:
        raise ValueError(
            f"direction must be 'x', 'y', 'z' or a non-null 3D vector, "
            f"got {direction!r}."
        )
    n = n / np.linalg.norm(n)
    # the coordinate axis after the one closest to n, made normal to n
    ref = np.roll(np.eye(3), -1, axis=0)[np.argmax(np.abs(n))]
    u = ref - (ref @ n) * n
    u = u / np.linalg.norm(u)
    return np.array([u, np.cross(n, u), n])


def in_slab(points, min, max, frame):
    """Which points lie in the slab ``min <= p . n < max``.

    ``frame`` comes from :func:`slab_frame`; ``points`` has shape (k, 3).
    """
    s = np.asarray(points, dtype=float) @ frame[2]
    return (s >= min) & (s < max)


def is_axis_frame(frame):
    """Whether the slab axes are coordinate axes (normal "x", "y" or "z")."""
    return np.count_nonzero(frame) == 3


def slab_labels(direction):
    """Default axis labels of a slab plot with normal ``direction``.

    The coordinates of the plane (``"z"`` -> x, y; ``"x"`` -> y, z;
    ``"y"`` -> z, x) or, for any other normal, its axes ``u`` and ``w``
    (see :func:`slab_frame`).
    """
    frame = slab_frame(direction)
    if is_axis_frame(frame):
        names = ["xyz"[np.argmax(np.abs(row))] for row in frame[:2]]
    else:
        names = ["u", "w"]
    return tuple(rf"Position, ${name}$ [Mpc/h]" for name in names)


def slab_axes(method):
    """Decorate a slab plot.

    Decorate a slab plot (a function with a ``direction`` argument that returns
    an ``Axes``).

    After plotting, the axes get the labels of :func:`slab_labels` and an
    equal aspect ratio. The decorated function accepts the extra keywords
    ``xlabel`` and ``ylabel``, which replace the default labels.
    """
    signature = inspect.signature(method)

    @functools.wraps(method)
    def wrapper(*args, xlabel=None, ylabel=None, **kwargs):
        ax = method(*args, **kwargs)
        bound = signature.bind(*args, **kwargs)
        default_x, default_y = slab_labels(
            bound.arguments.get("direction", "z")
        )
        ax.set_xlabel(default_x if xlabel is None else xlabel)
        ax.set_ylabel(default_y if ylabel is None else ylabel)
        ax.set_aspect("equal")
        return ax

    return wrapper
