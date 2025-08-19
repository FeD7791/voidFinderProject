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

"""Void Stacking profile."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

from voidfindertk.utils import coordinates

# =============================================================================
# FUNCTIONS
# =============================================================================

def density_stacking(sigma_pi_counts, sigma_bins, pi_bins, sigma_range, pi_range, radius, box):
    sigmapi = sigma_pi_counts.sigma_pi
    h, abin, bbin = coordinates.histogram2d(
        alpha=sigmapi.sigma,
        beta=sigmapi.pi,
        alpha_bins= sigma_bins,
        beta_bins=pi_bins,
        a_range=sigma_range,
        b_range=pi_range,
        rad=radius
        )
    
    volumes = []
    for a,b in zip(abin, bbin):
        volumes.append(coordinates.volume_per_bins(map_="sigma_pi", factor=1, alpha_bins=a, beta_bins=b))

    rho_med = box.rho_med_
    rho = [h_/v_ for h_,v_ in zip(h, volumes)]
    return np.mean(rho, axis=0) / rho_med - 1, abin[0]/radius[0], bbin[0]/radius[0]