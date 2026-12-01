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

"""Plots of the radius and of its distribution (VSF)."""

# =============================================================================
# IMPORTS
# =============================================================================

from . import distribution as radius_distribution
from ..plot import errorband
from .....utils import plot_utils

# =============================================================================
# METHODS
# =============================================================================


@plot_utils.paper_style("VSF")
def plot_vsf(profile, ax=None, **plot_kws):
    """Plot a VSF (output of ``vsf``) with its error band.

    If the VSF has the shot-noise fit (``vsf(..., shot_noise=True)`` that
    converged), the power law, the Schechter function and the shot-noise
    radius are drawn too.
    """
    ax = errorband(
        profile=profile.vsf,
        bins=profile.bins,
        error=(profile.err_pos, profile.err_neg),
        ax=ax,
        **plot_kws,
    )
    if getattr(profile, "shot_noise_radius", None) is not None:
        ax.plot(profile.bins, profile.power_law, ls="--", label="Power law")
        ax.plot(profile.bins, profile.schechter, ls=":", label="Schechter")
        ax.axvline(
            profile.shot_noise_radius,
            ls="--",
            c="0.4",
            lw=1.0,
            label=rf"$R_{{\rm sn}} = {profile.shot_noise_radius:.2f}$",
        )
        ax.legend()
    ax.set_xlabel(r"Void radius, $R_V$ [Mpc/h]")
    ax.set_ylabel(
        r"$\log_{10}\left(\frac{1}{V}\frac{dN_v}{d\log_{10}R_v}\right)$"
    )
    return ax


def distribution(
    radius,
    bins,
    volume,
    ax=None,
    shot_noise=False,
    fit_kws=None,
    **plot_kws,
):
    """Plot the void size function of ``radius`` (see ``plot_vsf``).

    Parameters
    ----------
    radius : array_like
        Radii of the voids (``voids.properties_.radius``).
    bins : iterable
        Radius bin edges, at least 2.
    volume : float
        Volume of the sample, e.g. ``voids.volume``.
    ax : matplotlib.axes.Axes, optional
        Default: the current axes.
    shot_noise : bool, default=False
        Also fit and draw the shot-noise radius.
    fit_kws : dict, optional
        Keyword arguments of the shot-noise fit (``n_top``, ``n_tail``,
        ``remove_first_n``, ``tol``; see ``distribution.with_shot_noise``).
    **plot_kws
        Passed to ``plot_vsf``.

    Returns
    -------
    matplotlib.axes.Axes
    """
    profile = radius_distribution.vsf(
        radius, bins, volume, shot_noise=shot_noise, **(fit_kws or {})
    )
    return plot_vsf(profile, ax=ax, **plot_kws)
