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

"""Module for various counting methods based on counter object.

This methods are based on any of: xyz, dist, index attributes obtained
from a counter.
"""

# =============================================================================
# IMPORTS
# =============================================================================


import numpy as np

# =============================================================================
# METHODS
# =============================================================================


def void_radius_dist(counts, radius):
    """Distances of the tracers to each void center in units of its radius.

    Parameters
    ----------
    counts : CountsWrapper
        Counts with the per void distances ``dist``.
    radius : array_like
        Radius of each void.

    Returns
    -------
    list of numpy.ndarray
        Per void, ``dist`` divided by the void radius.
    """
    rv_dist = [d / r for d, r in zip(counts.dist, radius)]
    return rv_dist


def mean_velocity(v_xyz_, counts, range, radius):
    """Mean velocity vector of the tracers around each void.

    Compute the mean velocity vector of tracers around each void within a
    specified radial range (in units of the void radius).

    Parameters
    ----------
    box : object
        Simulation box object containing tracer velocities. Must have
        an attribute `v_xyz_` of shape (N, 3), where N is the total
        number of tracers and each row corresponds to a 3D velocity vector.
    counts : object
        Object containing per-void tracer data. Must have the following
        attributes:

        - `dist` : list of numpy.ndarray
            Distances of tracers from each void center.
        - `index` : list of numpy.ndarray
            Indices of tracers belonging to each void.
        - `radius` : numpy.ndarray
            Radii of the voids. Required to compute the scaled range.

        Additionally, `counts._extra` must contain the key `"radius"`.
    range : list or tuple of float
        Two-element sequence defining the lower and upper bounds of the
        radial shell to average over, expressed as multiples of each void’s
        radius. For example, `(0.8, 1.2)` selects tracers between 0.8R_void
        and 1.2R_void.

    Returns
    -------
    numpy.ndarray of shape (n_voids, 3)
        Mean velocity vectors for each void, computed by averaging tracer
        velocities within the specified radial range. Each row corresponds
        to a void, and columns represent the x, y, and z components.

    Raises
    ------
    ValueError
        If the `'radius'` key is missing from `counts._extra`.
    """
    v_xyz = v_xyz_
    dist = counts.dist
    index = counts.index
    radius = radius

    range_ = np.array([[range[0] * rv, range[1] * rv] for rv in radius])
    v_mean = [
        np.mean(
            v_xyz[idx][np.where((d_ > ran[0]) & (d_ <= ran[1]))[0]], axis=0
        )
        for d_, ran, idx in zip(dist, range_, index)
    ]

    return np.array(v_mean)


# =============================================================================
# PERIODICITY
# =============================================================================


def min_image_convention(*, arr, box_length, ref):
    """Implements min image convention for periodicity calculations.

    Parameters
    ----------
        arr : numpy.ndarray, shape=(n,3)
            Array of (x,y,z) coordinates of the set of tracers within a void.

        box_length : float
            Length of the side of the box, used to compute periodicity

    Returns
    -------
        cluster_coordinates : numpy.ndarray, shape=(n,3)
            New coordinates, with the tracers "clustered" (real spatial
            location - without the periodicity division).

    Notes
    -----
        - The function expects that only a set of tracers from a single void
        are -re mapped to cluster coordinates at a time.

        - It works on the asumption that tracers are relatively clustered
        inside the void and that this void is smaller than half size of the
        box.
    """
    if ref is None:
        ref = arr[0]  # pick first tracer as reference

    # # Validate ref
    # validators.validator_mic(ref=ref)

    # Shift all the tracers by ref
    delta = arr - ref

    # apply MIC relative to ref
    delta -= box_length * np.round(delta / box_length)

    # Unshift all the tracers by ref
    cluster_coordinates = ref + delta
    return cluster_coordinates


def find_barycenter(*, arr, box_length, ref, weights):
    """Finds the barycenter for periodic tracers.

    Parameters
    ----------
        arr : numpy.ndarray, shape=(n,3)
            Array of (x,y,z) coordinates of the set of tracers within a void.

        box_length : floatref=ref
        weights: numpy.ndarray, shape=(n,3)
            Weights used to compute the average.

    Returns
    -------
        barycenter : numpy.ndarray, shape=(3,)
            Barycenter calculation.
    """
    # Get cluster coordinates
    cluster_coordinates = min_image_convention(
        arr=arr, box_length=box_length, ref=ref
    )

    # Calculate center (barycenter)
    center = np.average(cluster_coordinates, weights=weights, axis=0)

    # Shift center to the box
    barycenter = center % box_length

    return barycenter
