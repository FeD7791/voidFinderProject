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

"""Periodicity utils."""

# =============================================================================
# IMPORTS
# =============================================================================
import warnings

import numpy as np


# =============================================================================
# FUNCTIONS
# =============================================================================


def validator_mic(ref):
    if not isinstance(ref, np.ndarray):
        raise ValueError("ref value is not a numpy.ndarray")


def distances_box_length_validator(arr, box_length):
    max_dist = np.max(np.linalg.norm(arr, axis=1))
    if max_dist >= box_length / 2:
        warnings.warn("Void spans a length > boxsize/2!")


def single_mic(arr, box_length):
    return arr - box_length * np.round(arr / box_length)


def min_image_convention(*, arr, box_length, ref):
    """
    Implements min image convention for periodicity calculations.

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

    # Validate ref
    validator_mic(ref=ref)

    # Shift all the tracers by ref
    delta = arr - ref

    # apply MIC relative to ref
    delta -= box_length * np.round(delta / box_length)

    # Unshift all the tracers by ref
    cluster_coordinates = ref + delta
    return cluster_coordinates


def find_barycenter(*, arr, box_length, ref, weights):
    """
    Finds the barycenter for periodic tracers.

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
