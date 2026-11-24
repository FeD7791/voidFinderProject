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

from ..plot import errorband


# =============================================================================
# METHODS
# =============================================================================


def plot_vef(profile, ax=None, **plot_kws):
    """Plot a ``VoidEnvironmentFunction`` with its error band."""
    ax = errorband(
        profile=profile.vef,
        bins=profile.bins,
        error=(profile.err_pos, profile.err_neg),
        ax=ax,
        **plot_kws,
    )
    ax.set_xlabel(r"$\Delta_{env}$")
    ax.set_ylabel(
        r"$\log_{10}\left(\frac{1}{V}\frac{dN_v}{d\Delta_{env}}\right)$"
    )
    return ax
