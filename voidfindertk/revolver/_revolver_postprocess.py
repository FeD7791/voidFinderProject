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

"""Revolver Postrprocess module."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pandas as pd

from ..utils.void_finder_utils import find_tracers_on_radius_based_void, compute_density_on_spherical_voids

# =============================================================================
# POSTPROCESS
# =============================================================================


def get_revolver_properties(properties_filepath):
    return pd.read_csv(
        properties_filepath,
        sep=r"\s+",
        skiprows=2,
        names=[
            "id",
            "x", "y", "z", "radius",
            "delta_min", "delta_avg", "lambda_v", "dens_ratio"]
    )

def compute_density(tracers_idx:list, radius:np.ndarray):
    return compute_density_on_spherical_voids(
        tracers=tracers_idx,
        radius=radius
        )


def find_tracers(centers, radius, box):
    return find_tracers_on_radius_based_void(
        void_radius=radius,
        counter_method="grispy_bubble",
        box=box,
        centers=centers
    )
