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

"""Sparkling postprocessing module."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pandas as pd

from voidfindertk.io import read_table
from voidfindertk.utils import counters

# =============================================================================
# FUNCTIONS
# =============================================================================


def read_output(path):
    names = [
        "radius",
        "x",
        "y",
        "z",
        "vx",
        "vy",
        "vz",
        "delta",
        "delta_r_2_3",
        "poisson_prob",
        "sigma",
    ]
    df = pd.read_table(filepath_or_buffer=path, names=names, sep=r"\s+")
    return df


def find_tracers_in_voids(box, centers, radius):
    """Finds tracers within voids, and provides various values.

    Parameters
    ----------
        box : voidfindertk.box
            Box object with tracers properties.
        centers : numpy.ndarray , shape=(m,3)
            Array of centers of voids.
        radius : numpy.ndarray , shape (m,)
            Array of void radius.

    Returns
    -------
        counts : object - {xyz, dist, index}
            xyz : list of arrays , shape (k,3) of positions of tracers \
            within a void for each void.
            dist : list of arrays, shape (k,) of distances of tracers \
            within a void.
            index : list of tracers indexes.
        rho_void : list
            List of rho density values
    """
    counter = counters.GrispyBubbleCounter(tracers=box, centers=centers)
    counts = counter.get_counts(
        max_rad=radius, min_image_conv=False, radial=False
    )
    rho_void = _delta(tracers=counts.xyz, radius=radius)
    return counts, rho_void


def _delta(tracers, radius):
    """Computes density in each void.

    Parameters
    ----------
        n_tracers : list
            list of n numpy.ndarray
        radius : list
            list of float
    """
    n_ = list(map(len, tracers))

    sphere_factor = (4 / 3) * np.pi
    v_ = [sphere_factor * r**3 for r in radius]

    return [n / v for n, v in zip(n_, v_)]


def read_sparkling_tracers(path):
    """Module for reading sparkling tracers file."""
    box = read_table(
        path_or_buffer=path,
        names=["x", "y", "z", "vx", "vy", "vz"],
        sep=r"\s+",
        usecols=[0, 1, 2, 3, 4, 5],
    )
    return box
