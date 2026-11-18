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

# =============================================================================
# IMPORTS
# =============================================================================


import numpy as np


from ....utils import validators

# =============================================================================
# METHODS
# =============================================================================


def integrated_delta_radius(
        distances:list,
        delta_threshold:float,
        mean_dens:float):
    # distances : counts.dist

    validators.isinstance_of(value=distances, obj=list, name="distances")
    validators.isinstance_of(
        value=delta_threshold, obj=float, name="delta_threshold")
    validators.isinstance_of(
        value=mean_dens, obj=(float, np.floating), name="mean_dens")

    radius = []

    for dist in distances:

        n_tracers = np.arange(len(dist)) + 1.

        sorted_dist = np.sort(dist)

        dist_ = (sorted_dist[1:] + sorted_dist[:-1]) / 2

        vol = (4/3) * np.pi * dist_**3


        delta = (n_tracers[:-1] / vol ) / mean_dens - 1


        boolvalue = delta < delta_threshold

        if np.any(boolvalue):
            radius.append(dist_[boolvalue][-1])
        else:
            radius.append(np.nan)

    return np.array(radius)