#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

"""Void Environment Profile."""

# =============================================================================
# IMPORTS
# =============================================================================

from ....utils import format_outputs

import numpy as np

# =============================================================================
# VEP
# =============================================================================

def simple_vef(
    *,
    mean_dens,
    boxsize,
    bins,
):
    """Void Size Function calculator.

    Parameters
    ----------
        radius: numpy.ndarray
            Radius value of each void.
        boxsize: float
            Size of the box, used to compute the volume and density.
        bins: list, numpy,ndarray, int
            Values of bins to elaborate the histogram. Input bins if array or
            list must not be logarithmic, since bins are mapped to log scale.
    """
    # Volume of the simulation (Box volume)
    vol = boxsize**3

    # Histogram calculation
    counts, bin_edges = np.histogram(mean_dens, bins=bins)
    # Mid values of the histogram
    mids = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    # Differential number density
    n = counts / (vol * np.diff(bin_edges))

    return format_outputs.Namespace(
        mean_dens=mids,
        vef=np.log10(n)
    )