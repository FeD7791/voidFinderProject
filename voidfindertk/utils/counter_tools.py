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

def bins(dist:list, n_bins:int, counter_type):
    """Builds bins for each void based in void radius unit.
    
    Parameters
    ----------
        dist : list
            Counter dist.
        n_bins : int
            Number of bins.
        r_void : numpy.ndarray
            Array of void radius. Or n*r_void
    Returns
    -------
        tuple of:
            numpy.ndarray , shape=(n_vois, n_bins)
                Bins for each void.
            numpy.ndarray , shape=(n_voids, n_bins)
                Normalized bins for each void.
    """
    if counter_type=="GrispyBubbleCounter":
        min_ = 0.
    else:
        # min_ = np.floor(list(map(np.min, dist)))
        min_ = np.zeros(len(dist))
    max_ = np.ceil(list(map(np.max, dist)))

    bins = [np.linspace(minval, maxval, n_bins+1) for minval, maxval in zip(min_, max_)]
    return np.array(bins)


def remove_bulk(arr, index, mean):
    """Perform arr - mean for each void."""
    return [arr[idx] - mean_ for idx, mean_ in zip(index, mean)]


def single_property_by_index(arr, index):
    """Given a property arr, get all the arr[index]
    """
    return arr[index]

def get_property_by_index(arr, index):
    
    props = [arr[idx] for idx in index]
    return props



def normalize_counts_by_weight(xyz, weights):

    """Normalize counter coordinates by weights."""

    return [arr/w for arr,w in zip(xyz, weights)]


def get_unitary_xyz(xyz, dist):
    """ Transforms each position vector to unitary vector.

    Parameters
    ----------
        counter : Counter object
            A counter object.
    Returns
    -------
        list
            List of (x,y,z) unitary vectors for tracers within voids.
    """

    return [(x.T/d).T for x,d in zip(xyz,dist)]


def digitize_by_attribute(attribute, bins):
    """Build bins and indexes by digitizing the attribute of tracers to \
    void center.

    Parameters
    ----------
        bins : int or arraylike
            Bins to divide the distances.
        attribute : list
            List of array distances.
    Returns
    -------
        bins : numpy.ndarray
            Array of bins.
        index : list
            List of digitize indexes for each void. Each index here, is a
            int value that indicates which bin the tracer belongs to.
        available_indexes : numpy.ndarray
            Array of all the posible values of indexes, if we have n bins
            then we will have indexes from 1 to n.
    """

    max_rad = np.max(np.concatenate(attribute))

    # If the bins provided where int, then build them artificially
    if isinstance(bins, int):
        bins = np.linspace(0, max_rad, bins + 1)

    index = [
        np.digitize(d_, bins=bins) - 1 for d_ in attribute
    ]  # With this index starts from 0
    available_indexes = np.arange(0, len(bins) - 1)

    return bins, index, available_indexes