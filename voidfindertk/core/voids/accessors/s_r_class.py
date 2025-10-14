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

"""Void classification in S,R module."""

# =============================================================================
# IMPORTS
# =============================================================================
from functools import partial


import numpy as np


from ....utils import format_outputs

# =============================================================================
# FUNCTIONS
# =============================================================================


def interface(method):
    """Interface selection for classification method."""
    if method == "tertiles":
        return partial(
            _density_classification,
            classification_method=_rho_tertiles_classification,
        )
    if method == "percentile":
        return partial(
            _density_classification,
            classification_method=_rho_percentile_classification,
        )


def _mean_rho(*, rho):
    classification = np.array([np.sum(r_) for r_ in rho])
    return classification


def _rho_tertiles_classification(*, rho, method=np.mean, **kwargs):
    """Perform tertiles classification based on density."""
    # For each void we get method(rho_tracers)

    all_rho_values = list(map(method, rho))
    tertiles = 100 / 3, 200 / 3

    t1, t2 = np.percentile(all_rho_values, [tertiles[0], tertiles[1]])
    tertile_indices = np.digitize(all_rho_values, bins=[t1, t2])
    values = {
        "w": np.where(tertile_indices == 0)[0],  # anomalous void
        "r": np.where(tertile_indices == 1)[0],  # r void
        "s": np.where(tertile_indices == 2)[0],  # s void
    }
    values["perc_vals"] = t1, t2
    return values


def _rho_percentile_classification(
    *, rho, method=np.mean, percentile=[100 / 3, 200 / 3], **kwargs
):
    """Perform any kind of percentile classification based on density."""
    # For each void we get method(rho_tracers)

    all_rho_values = list(map(method, rho))

    perc_values = np.percentile(all_rho_values, percentile)
    percentile_indices = np.digitize(all_rho_values, bins=perc_values)
    values = {
        f"a{idx}": np.where(percentile_indices == idx)[0]
        for idx in np.unique(percentile_indices)
    }
    values["perc_vals"] = perc_values
    return values


def _density_classification(
    *, density_profile, n_bins, search_range, classification_method, **kwargs
):
    """Perform S,R void classification using the density profile of voids.

    Parameters
    ----------
        density_profile : voidfindertk.core.density_profile.VoidsDensityProfile
            Density profile object.
        n_bins : int or numpy.ndarray
            Bins where the profile is computed.
        range : iterable of len(range)=2.
            min and max values for the range of bins.
    Returns
    -------
        types.SimpleNamespace
            Profiles classified in: s: delta positive, r: delta negative \
            w: none of the above.
    """
    out = density_profile.diff_profile(bins=n_bins, range=search_range)
    # Returns possitive indexes of rho values bigget than 0
    # classification = _density_class(rho=out.profile, method=method)
    classification = classification_method(
        rho=out.profile, method=np.mean, **kwargs
    )
    return format_outputs.Namespace(**classification)
