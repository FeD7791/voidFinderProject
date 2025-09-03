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

import re


import numpy as np


from ..utils import format_outputs

# =============================================================================
# FUNCTIONS
# =============================================================================

def  interface(method):
    if method == "density":
        return _density_classification


def _mean_rho(*, rho):
    classification = np.array([np.sum(r_) for r_ in rho])
    return classification


def _rho_tertiles_classification(*, rho, method=np.mean):
    """Perform tertiles classification based on density.
    """
    # For each void we get method(rho_tracers)

    all_rho_values = list(map(method, rho))
    tertiles = 100/3 , 200/3


    t1, t2 = np.percentile(all_rho_values, [tertiles[0], tertiles[1]])
    tertile_indices = np.digitize(all_rho_values, bins=[t1, t2])
    return {
        'w': np.where(tertile_indices == 0)[0],  # anomalous void
        'r': np.where(tertile_indices == 1)[0],  # r void
        's': np.where(tertile_indices == 2)[0],  # s void
    }

def _number_elements(*, rho):
    classification = np.array([len(np.where(r_>0)[0]) - len(np.where(r_<0)[0]) for r_ in rho])
    return classification

def _density_classification(*, density_profile, n_bins, range, method=_mean_rho):
    """Performs S,R void classification using the density profile of voids.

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
    out = density_profile.diff_profile(bins=n_bins, range=range)
    # Returns possitive indexes of rho values bigget than 0
    # classification = _density_class(rho=out.profile, method=method)
    classification = _rho_tertiles_classification(rho=out.profile, method=np.mean)
    return format_outputs.Namespace(
        s=classification['s'],
        r=classification['r'],
        w=classification['w']
        )



def _density_class(*, rho, method):
    """
    Classify each density profile as predominantly positive, negative, or \
        neutral.

    For each profile in ``rho``, this function counts the number of positive
    and negative values. If the number of positive values exceeds the number
    of negative values, the profile is classified as **positive**. If the
    number of negative values exceeds the positive ones, it is classified as
    **negative**. Profiles with equal counts of positive and negative values
    are classified as **neutral**.

    Parameters
    ----------
    rho : array_like of shape (n_profiles, n_points)
        Sequence of density profiles. Each profile is expected to be a 1D \
        array-like 
        of numerical values (e.g., radial density contrast values).

    Returns
    -------
    dict of str -> ndarray
        Dictionary containing integer index arrays for each classification:
        
        - ``'s'`` : indices of profiles classified as positive.
        - ``'r'`` : indices of profiles classified as negative.
        - ``'w'`` : indices of profiles classified as neutral (equal positives and negatives).

    {'s': array([0]), 'r': array([1]), 'w': array([2])}
    """
    classification = method(rho=rho)
    idx_positive = np.where(classification > 0)[0]
    idx_negative = np.where(classification < 0)[0]
    none_ = np.where(classification==0)[0]
    return {'s':idx_positive, 'r':idx_negative, 'w':none_}


