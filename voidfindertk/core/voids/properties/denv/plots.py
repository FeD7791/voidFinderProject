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

"""Plots of ``denv`` and of its distribution (VEF)."""

# =============================================================================
# IMPORTS
# =============================================================================

from . import distribution as denv_distribution
from ..plot import errorband
from .....utils import plot_utils


# =============================================================================
# METHODS
# =============================================================================


@plot_utils.paper_style("VEF")
def plot_vef(profile, ax=None, **plot_kws):
    """Plot a VEF (output of ``vef``) with its error band."""
    ax = errorband(
        profile=profile.vef,
        bins=profile.bins,
        error=(profile.err_pos, profile.err_neg),
        ax=ax,
        **plot_kws,
    )
    ax.set_xlabel(r"Environment, $\Delta_{\rm env}$")
    ax.set_ylabel(
        r"$\log_{10}\left(\frac{1}{V}\frac{dN_v}{d\Delta_{env}}\right)$"
    )
    return ax


def distribution(denv, bins, volume, ax=None, **plot_kws):
    """Plot the void environment function of ``denv`` (see ``plot_vef``).

    Parameters
    ----------
    denv : array_like
        Environment density contrast of the voids
        (``voids.properties_.denv``).
    bins : iterable
        ``denv`` bin edges, at least 2.
    volume : float
        Volume of the sample, e.g. ``voids.volume``.
    ax : matplotlib.axes.Axes, optional
        Default: the current axes.
    **plot_kws
        Passed to ``plot_vef``.

    Returns
    -------
    matplotlib.axes.Axes
    """
    return plot_vef(
        denv_distribution.vef(denv, bins, volume), ax=ax, **plot_kws
    )
