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

"""Plots shared by the properties.

Error band, slab selection and the generic distributions (``plot_d1``,
``plot_d2``, ``plot_grid``).
"""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib.pyplot as plt

import numpy as np


from ....utils import plot_utils


def voids_in_slab(centers, min, max, frame):
    """Indices of the voids whose center lies in the slab ``min <= c.

    N < max`` (the selection of every slab plot).


    ``frame`` is ``plot_utils.slab_frame(direction)``.
    """
    return np.flatnonzero(plot_utils.in_slab(centers, min, max, frame))


def errorband(profile, bins, error, ax=None, **plot_kws):
    """Line plot with an asymmetric error band (``error = (pos, neg)``)."""
    ax = plt.gca() if ax is None else ax

    (line,) = ax.plot(bins, profile, **plot_kws)
    ax.fill_between(
        bins,
        profile + error[0],
        profile - error[1],
        alpha=0.3,
        color=line.get_color(),
    )
    return ax


@plot_utils.paper_style()
def plot_d1(profile, name, ax=None, **plot_kws):
    """Plot a one-property distribution (output of ``distribution.d1``, e.g.

    ``voids.distribution.single``) with its error band. ``name`` is the
    property, for the labels.
    """
    ax = errorband(
        profile=profile.dist,
        bins=profile.bins,
        error=(profile.err_pos, profile.err_neg),
        ax=ax,
        **plot_kws,
    )
    ax.set_xlabel(plot_utils.PROPERTY_LABELS.get(name, name))
    ax.set_ylabel(
        rf"$\log_{{10}}\left(\frac{{1}}{{V}}"
        rf"\frac{{dN_v}}{{d\,{name}}}\right)$"
    )
    return ax


@plot_utils.paper_style()
def plot_d2(
    profile,
    name_x,
    name_y,
    ax=None,
    cmap="RdBu_r",
    colorbar=True,
    label=None,
    **pcolormesh_kws,
):
    """Plot a two-property distribution as a map.

    Plot a two-property distribution (output of ``distribution.d2`` or
    ``distribution.vsf_vef``) as a map, ``name_x`` on x and ``name_y`` on y.
    Empty cells are left blank.

    Returns
    -------
    matplotlib.axes.Axes
    """
    ax = plt.gca() if ax is None else ax
    pcm = ax.pcolormesh(
        profile.edges_x,
        profile.edges_y,
        np.ma.masked_invalid(profile.dist).T,
        shading="flat",
        cmap=cmap,
        **pcolormesh_kws,
    )
    if colorbar:
        ax.figure.colorbar(
            pcm,
            ax=ax,
            label=(
                r"$\log_{10}\left(\frac{1}{V}\frac{dN_v}{dx\,dy}\right)$"
                if label is None
                else label
            ),
        )
    ax.set_xlabel(plot_utils.PROPERTY_LABELS.get(name_x, name_x))
    ax.set_ylabel(plot_utils.PROPERTY_LABELS.get(name_y, name_y))
    return ax


def plot_grid(
    edges_x, edges_y, ax=None, labels=False, label_kws=None, **line_kws
):
    """Draw the cells of ``distribution.grid`` (edges of each side) on ``ax``.

    With ``labels=True`` each cell shows its key (1, 2, ...: the y cells of the
    first x cell, then of the second, ...).
    """
    ax = plt.gca() if ax is None else ax
    line_kws.setdefault("colors", "k")
    line_kws.setdefault("linewidths", 0.8)
    ax.vlines(edges_x, edges_y[0], edges_y[-1], **line_kws)
    ax.hlines(edges_y, edges_x[0], edges_x[-1], **line_kws)
    if labels:
        label_kws = {"ha": "center", "va": "center", **(label_kws or {})}
        mids_x = 0.5 * (edges_x[1:] + edges_x[:-1])
        mids_y = 0.5 * (edges_y[1:] + edges_y[:-1])
        n_y = len(mids_y)
        for i, x in enumerate(mids_x):
            for j, y in enumerate(mids_y):
                ax.text(x, y, str(i * n_y + j + 1), **label_kws)
    return ax
