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

"""Generic distributions of numeric properties and the combined ones.

- ``d1(values, bins, volume)``: ``dN / (V dx)`` of one property.
- ``d2(x, y, bins_x, bins_y, volume)``: ``dN / (V dx dy)`` of two.
- ``vsf_vef(radius, denv, bins_r, bins_denv, volume)``: the joint VSF-VEF,
  ``dN / (V dlog10 R dDelta_env)`` (custom recipe: log measure on R).

The one-property custom recipes are ``radius.distribution.vsf`` and
``denv.distribution.vef``.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

from .properties_abc import check_volume
from ...binning import BinArray
from ....utils import format_outputs


# =============================================================================
# ONE PROPERTY
# =============================================================================


def d1(values, bins, volume):
    """Distribution of one property, ``dN / (V dx)``, in the valid bins.

    Parameters
    ----------
    values : array_like
        One value per void.
    bins : iterable
        Bin edges, at least 2.
    volume : float
        Volume of the sample, e.g. ``voids.volume``.

    Returns
    -------
    Namespace
        For the bins with a positive distribution and finite errors:
        ``bins`` (centers), ``dist`` (``log10`` of the distribution),
        ``err_pos`` / ``err_neg`` (Poisson errors, in dex) and ``counts``;
        also ``edges`` (all of them) and ``mask`` (the bins kept).
    """
    bins = BinArray(bins)
    counts, _ = np.histogram(np.asarray(values), bins=bins.values)
    dist = counts / (check_volume(volume) * bins.diff)
    error = dist / np.sqrt(counts)
    err_pos = np.log10(dist + error) - np.log10(dist)
    err_neg = np.log10(dist) - np.log10(dist - error)
    mask = (
        (dist > 0.0)
        & (err_pos > 0.0)
        & (err_neg > 0.0)
        & np.isfinite(dist)
        & np.isfinite(err_pos)
        & np.isfinite(err_neg)
    )
    return format_outputs.Namespace(
        bins=bins.mids[mask],
        dist=np.log10(dist[mask]),
        err_pos=err_pos[mask],
        err_neg=err_neg[mask],
        counts=counts[mask],
        edges=bins.values,
        mask=mask,
    )


# =============================================================================
# TWO PROPERTIES
# =============================================================================


def _d2(x, y, bins_x, bins_y, volume, width_x, width_y):
    """``log10(counts / (V * width_x * width_y))``; NaN in empty cells."""
    bins_x, bins_y = BinArray(bins_x), BinArray(bins_y)
    counts, _, _ = np.histogram2d(
        np.asarray(x), np.asarray(y), bins=[bins_x.values, bins_y.values]
    )
    dist = counts / (
        check_volume(volume) * np.outer(width_x(bins_x), width_y(bins_y))
    )
    return format_outputs.Namespace(
        dist=np.log10(dist, out=np.full_like(dist, np.nan), where=dist > 0),
        counts=counts,
        edges_x=bins_x.values,
        edges_y=bins_y.values,
    )


def _linear_width(bins):
    return bins.diff


def _log10_width(bins):
    return np.diff(np.log10(bins.values))


def d2(x, y, bins_x, bins_y, volume):
    """Joint distribution of two properties, ``dN / (V dx dy)``.

    Parameters
    ----------
    x, y : array_like
        One value per void of each property.
    bins_x, bins_y : iterable
        Bin edges of each property, at least 2.
    volume : float
        Volume of the sample, e.g. ``voids.volume``.

    Returns
    -------
    Namespace
        ``dist``: ``log10`` of the distribution, shape
        ``(len(bins_x) - 1, len(bins_y) - 1)``, NaN in empty cells;
        ``counts`` (same shape); ``edges_x``, ``edges_y``.
    """
    return _d2(x, y, bins_x, bins_y, volume, _linear_width, _linear_width)


def vsf_vef(radius, denv, bins_r, bins_denv, volume):
    """Joint VSF-VEF, ``dN / (V dlog10 R dDelta_env)``.

    Same output as ``d2`` (``x`` is the radius, ``y`` is ``denv``), with
    the radius measured in ``log10``, as in the VSF.
    """
    return _d2(
        radius, denv, bins_r, bins_denv, volume, _log10_width, _linear_width
    )
