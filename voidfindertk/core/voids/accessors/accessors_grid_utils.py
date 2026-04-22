#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

from scipy.ndimage import gaussian_filter

import matplotlib.pyplot as plt

# =============================================================================
# UTILS
# =============================================================================


def index_list_array_handler(index):
    if isinstance(index, list):
        return index
    elif isinstance(index, np.ndarray):
        return [index]
    else:
        raise ValueError("index must be list or numpy.ndarray")
    

def apply_smoothing(matrices, sigma=0.6):
    matrices = np.array(matrices).T
    matrix = np.rot90(np.flipud(matrices), 3)
    smoothed = gaussian_filter(matrix, sigma=sigma)
    return smoothed



# =============================================================================
# PLOT UTIS
# =============================================================================


def _mids(arr):
    return (arr[:-1] + arr[1:]) / 2

def  plot_single(profiles:list, radial_bins, global_cmap_bins, cmap_bins, ax):

    ax = plt.gca() if ax is None else ax

    cmap = plt.get_cmap('RdBu_r')

    norm = plt.Normalize(
        vmin=global_cmap_bins.min(), vmax=global_cmap_bins.max())
    for profile, color in zip(profiles.T, cmap_bins):
        ax.plot(
            _mids(radial_bins),
            profile,
            color=cmap(norm(color))
            )
    
    # Colorbar
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array(cmap_bins)

    cbar = plt.colorbar(sm, ax=ax)
    ax.cbar = cbar

    return ax