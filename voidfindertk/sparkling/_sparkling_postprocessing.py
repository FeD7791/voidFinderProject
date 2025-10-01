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
from voidfindertk.utils import counters, format_outputs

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


def _read_profile(path):
    """Returns profile data in each row.
    Parameters
    ----------
        path : pathlike
            Path to the file.
    Returns
    -------
        numpy.ndarray , shape (4,30)
        Output data of the profile with the following values based on rows
        1: mids
        2: rho_dif
        3: rho_cum
        4: vel_profile
    """
    data = np.loadtxt(path)
    columns = [1, 3, 4, 5]
    return data.T[columns]


def build_profiles(path, n_voids):
    """Build void several Void Profiles.

    Parameters
    ----------
        path : pathlike
            Path to the profiles Directory.
        n_voids : int
            Number of available Voids
    Returns
    -------
        types.format_outputs.Namespace
            Output mids and profiles: mids, rho_diff, rho_cum and vel_profile \
            rho_diff, rho_cum, vel_profile are numpy.ndarrays of shape \
            (n_voids, n_bins)
    """
    rho_dif = []
    rho_cum = []
    vel_profile = []
    mids = []
    for i in range(n_voids):
        data = _read_profile(path=path / f"profile_void_{i}.dat")
        rho_dif.append(data[1])
        rho_cum.append(data[2])
        vel_profile.append(data[3])
        mids.append(data[0])

    rho_diff_ = format_outputs.Namespace(
        radius=mids, rho_diff=np.vstack(rho_dif)
    )
    rho_cum_ = format_outputs.Namespace(
        radius=mids, rho_cum=np.vstack(rho_cum)
    )
    vel_profile_ = format_outputs.Namespace(
        radius=mids, velocity_profile=np.vstack(vel_profile)
    )
    return rho_diff_, rho_cum_, vel_profile_


def volume(radius):
    """Performs radius to volume mapping.

    Parameters
    ----------
        radius : numpy.ndarray
            radius of voids.
    Return
    ------
        numpy.ndarray
            Void volumes.
    """
    factor = (4 / 3) * np.pi
    return factor * radius**3
