#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================

"""Void-Galaxy Correlation Function Module."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np



from . import estimators
from ..utils import box_to_grid, periodicity, counters, coordinates


# =============================================================================
# FUNCTIONS
# =============================================================================


def vgcf_statistic(
    *,
    centers,
    box,
    box_randoms,
    max_rad,
    weights,
    centers_random,
    estimator,
    counter,
):
    

    output_estimator = _interface(
    centers=centers,
    box=box,
    box_randoms=box_randoms,
    max_rad=max_rad,
    weights=weights,
    centers_random=centers_random,
    # Strategies
    counter_=counters.select_counter(value=counter),
    estimator_=estimators.select_estimator(value=estimator)
)

    return output_estimator





def _interface(
    centers,
    box,
    box_randoms,
    max_rad,
    weights,
    centers_random,
    # Strategies
    counter_,
    estimator_
):

    counter = counter_(
        box_tracers=box,
        xyz_centers=centers,
        box_tracers_random=box_randoms,
        xyz_centers_random=centers_random
    )

    n_voids = len(centers)
    n_tracers = len(box)
    box_volume = box.size() ** 3

    dd_  = counter.get_dd_counts(max_rad=max_rad, radial=True)

    mus = coordinates.MuS(normalized_distance_vectors=dd_)
    sigmapi = coordinates.SigmaPi(normalized_distance_vectors=dd_)

    if weights is not None:
        mus = _normalize_to_void_radius(arr=mus, weights=weights)
        sigmapi = _normalize_to_void_radius(arr=sigmapi, weights=weights)

    # TODO : This does not work with all estimators, fix required.
    estimator = estimator_(
        dr_factor = n_voids * n_tracers / box_volume,
        dd_s_mu = mus,
        dd_sigma_pi = sigmapi
    )
    return estimator




def _normalize_to_void_radius(arr, weights):
    return [a_/w_ for a_,w_ in zip(arr,weights)]