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

"""Distribution of ``denv``: the void environment function (VEF)."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np


from ..properties_abc import check_volume
from ....binning import BinArray
from .....utils import format_outputs


# =============================================================================
# VOID ENVIRONMENT FUNCTION
# =============================================================================


def vef(denv, bins, volume):
    """Void environment function: ``dN / (V dDelta_env)`` in each bin.

    Parameters
    ----------
    denv : array_like
        ``denv`` of each void (e.g. ``voids.properties_.denv``).
    bins : iterable
        ``denv`` bin edges, at least 2 (any iterable or ``BinArray``).
    volume : float
        Volume of the sample, e.g. ``voids.volume`` (summed over
        catalogues for an ensemble).

    Returns
    -------
    Namespace
        See ``_vef``.
    """
    bins = BinArray(bins)
    counts, _ = np.histogram(np.asarray(denv), bins=bins.values)
    return _vef(counts, check_volume(volume), bins)


def _vef(hist_counts, volume_catalog, dens_bins):
    """VEF of histogram counts, in the valid bins.

    Returns a ``Namespace`` with, for the bins with a positive VEF and
    finite errors:

    - ``bins``: centers of the bins.
    - ``vef``: ``log10`` of the VEF.
    - ``err_pos``, ``err_neg``: Poisson errors of ``vef`` (in dex).
    - ``counts``: number of voids in each bin.
    - ``edges``: all the bin edges (also of the bins left out).
    - ``mask``: which bins (of all ``edges``) are kept.
    """
    dens_bins = BinArray(dens_bins)
    vef = hist_counts / (volume_catalog * dens_bins.diff)
    error = vef / np.sqrt(hist_counts)
    error_pos = np.log10(vef + error) - np.log10(vef)
    error_neg = np.log10(vef) - np.log10(vef - error)
    mask = (
        (vef > 0.0)
        & (error_pos > 0.0)
        & (error_neg > 0.0)
        & np.isfinite(vef)
        & np.isfinite(error_pos)
        & np.isfinite(error_neg)
    )

    return format_outputs.Namespace(
        bins=dens_bins.mids[mask],
        vef=np.log10(vef[mask]),
        err_pos=error_pos[mask],
        err_neg=error_neg[mask],
        counts=np.asarray(hist_counts)[mask],
        edges=dens_bins.values,
        mask=mask,
    )
