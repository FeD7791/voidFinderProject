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

import itertools


import numpy as np

from tqdm import tqdm


from ....utils import format_outputs, statistics

# =============================================================================
# FUNCTIONS
# =============================================================================


def stack_voids_by_dist(
    *, concatenated_dist, concatenated_property, bins, range
):
    """Build list of properties of tracers based on distance binning.

    Parameters
    ----------
        concatenated_dist : numpy.ndarray
            Array of distance property of all voids.
        concatenated_property : numpy.ndarray
            Array of some other poperty of all voids.
        bins_ : iterable or int. shape=(n_bins,)
            Distance bins used for calculation.
        range : float.
            Range values for bins.
    Returns
    -------
        props_per_bin : list , len(props_per_bin) = n_bins
            list of numpy.ndarrays with the properties for each tracer within
            each bin.
    """
    bins_ = np.histogram(concatenated_dist, bins=bins, range=range)[1]

    rbin = np.arange(len(bins_))

    digitize_index = np.digitize(concatenated_dist, bins=bins_) - 1

    props_per_bin = []
    for i in rbin[:-1]:
        props_per_bin.append(concatenated_property[digitize_index == i])
    return format_outputs.Namespace(bins=bins_, properties=props_per_bin)


def jackknife(
    *, dist, property, bins_: np.ndarray, n_batches: int, estimator, range
):
    """Perform jackknife error calculation.

    Parameters
    ----------
        dist : list
            List of lists of float numbers that represent the distance from a
            tracer to a void center.
        bins_ : numpy.ndarray
            Arrays of bins.
        n_batches : int
            Number of batches used to divide the input dist list.
        estimator : Any
            The desired estimator for performing the jackknife.
    Returns
    -------
        cov : numpy.ndarray, shape = (n_bins, n_bins)
            Covariance matrix.
    """
    # Split Into batches
    dist_batches = statistics.split_list(lst=dist, n=n_batches)
    prop_batches = statistics.split_list(lst=property, n=n_batches)

    # Perform concatenation on the batches.
    dist_batches = list(map(np.concatenate, dist_batches))
    prop_batches = list(map(np.concatenate, prop_batches))

    theta_i = []
    for i in tqdm(np.arange(n_batches), desc="Jackknife progress"):

        dist_subbatch = dist_batches[:i] + dist_batches[i + 1 :]
        prop_subbatch = prop_batches[:i] + prop_batches[i + 1 :]
        props_ = stack_voids_by_dist(
            concatenated_dist=np.concatenate(dist_subbatch),
            concatenated_property=np.concatenate(prop_subbatch),
            bins=bins_,
            range=range,
        )

        # len(props_) = n_bins
        theta_i.append(np.array(list(map(estimator, props_.properties))))

    theta_i = np.array(theta_i)  # shape = (n_batches, n_bins)
    theta_mean = np.mean(theta_i, axis=0)  # shape = (n_bins,)

    coef = (n_batches - 1) / n_batches  # float

    jack = theta_i - theta_mean  # shape = (n_batches, n_bins)

    jack2 = [np.outer(j_, j_) for j_ in jack]  # list of n_bins x n_bins

    cov = coef * np.sum(jack2, axis=0)  # shape=(n_bins, n_bins)

    return cov


# =============================================================================
# SCALED RADIUS
# =============================================================================


def scaled_radius_bins(*, bins, range, radius):
    """
    Generate scaled radius bins for multiple voids.

    Creates distance bins normalized by void radius for scaled radius profiles.
    Each void can have its own binning scaled by its radius.

    Parameters
    ----------
    bins : int or array-like
        Number of bins or specific bin edges. If integer, creates linearly
        spaced bins between the range scaled by each void's radius.
    range : None, list, or array-like
        Radial range as multiples of void radius. Can be:
        - None: Uses default [0, 1] for all voids
        - List of 2 elements: Applies same range to all voids [min, max]
        - Array of shape (n_voids, 2): Different range for each void
    radius : array-like
        Array of void radii used for scaling the bins.

    Returns
    -------
    bins_ : numpy.ndarray
        Array of bin edges for each void, shape (n_voids, n_bins+1)
    range : numpy.ndarray
        Array of ranges used for each void, shape (n_voids, 2)
    mids : numpy.ndarray
        Array of bin centers for each void, shape (n_voids, n_bins)

    Examples
    --------
    >>> # Create bins scaled by void radii
    >>> bins, ranges, mids = scaled_radius_bins(
    ...     bins=10,
    ...     range=[0, 2],  # From 0 to 2 times void radius
    ...     radius=void_radii
    ... )
    >>> 
    >>> # Use different ranges for different voids
    >>> custom_ranges = [[0, 1.5], [0, 2.0], [0, 1.8]]  # for 3 voids
    >>> bins, ranges, mids = scaled_radius_bins(
    ...     bins=15,
    ...     range=custom_ranges,
    ...     radius=void_radii
    ... )

    Notes
    -----
    - Scaled radius profiles allow comparison across voids of different sizes
    - The function handles both uniform and void-specific binning ranges
    - Bin centers (mids) are useful for plotting and analysis
    """
    if range is None:
        range = []
        for _ in radius:
            range.append([0, 1])
    if len(range) == 2:
        range_ = []
        for _ in radius:
            range_.append([range[0], range[1]])
    if len(range) == len(radius):
        range_ = range
    if isinstance(bins, int):
        bins_ = []
        for rad, ran in zip(radius, range_):
            bins_.append(np.linspace(rad * ran[0], rad * ran[1], bins))
    else:
        bins_ = bins

    bins_ = np.array(bins_)
    range = np.array(range)

    mids = (bins_[:, 1:] + bins_[:, :-1]) / 2
    return bins_, range, mids


def property_profile_based_on_dist(*, dist, prop, bins, profile_type):
    """Return, for each void, the values of some proerty [prop] for a tracer \
    within a bin, for all bins defined by distance.

    Parameters
    ----------
        dist : list
            List of float numbers that represent the distance from a tracer
            to a defined void center.
        prop : list
            List of Any values that represent some property for a tracer
            related to a void center.
        bins : numpy.ndarray
            Array of bin values.
        profile_type : str ; {"scaled_radius", "fixed_scale"}
            Type of the desired profile.
    Returns
    -------
        properties : dict
            Properties, with key values as int, where each key represents a
            single void. The values for each key, is a list, of n_bin lists
            where each individual list has the properties for a tracer within
            a bin.
        n_tracers_matrix : numpy.ndarray, shape=(n_voids, n_binss)
            Matrix with the number of tracers in each bin for each void.
    """
    # First we digitize based on input bins a and profile type:
    if profile_type == "fixed_scale":
        digi_idx = [np.digitize(d_, bins=bins) - 1 for d_ in dist]
    if profile_type == "scaled_radius":
        digi_idx = [np.digitize(d_, bins=b_) - 1 for d_, b_ in zip(dist, bins)]

    # Array of all the available indexes representing the bins
    # We take out last index since digitize will place non belongin bins
    # elements with last index
    available_index = np.arange(len(bins[0]))[:-1]

    # Properties: each key represents a single void:
    # properties[i] = [void_i_values(bin1), void_i_values(bin2)]
    # where void_i_values(binj) is a list of values of property for each tracer
    properties = {}
    n_tracers_matrix = []
    counter = 0
    for idx, p_ in zip(digi_idx, prop):

        # Output the list of lists in props_:
        props_ = _properties_single_void(
            idx=idx, prop=p_, available_index=available_index
        )
        # Append this to properties dict:
        properties[str(counter)] = props_

        # Count the number of tracers in each bin and add that to
        # n_tracers_matrix
        n_tracers_matrix.append(list(map(len, props_)))

        counter = counter + 1
    return properties, np.array(n_tracers_matrix)


def _properties_single_void(idx, available_index, prop):
    """Return a property of all tracers within single void.

    Parameters
    ----------
        idx : np.array
            array of digitize indexes of all tracers within a void.
        available_index : np.array
            array of all the available indexes within a void.
        prop : np.array
            array of property values for tracers within voids.
    """
    properties = [prop[idx == i] for i in available_index]
    return properties


def concatenate_props(properties_dict, n_bins):
    """
    Concatenate properties across voids by bin.

    Takes a dictionary of binned properties for multiple voids and concatenates
    them bin-by-bin, creating a list where each element contains all property
    values for that distance bin across all voids.

    Parameters
    ----------
    properties_dict : dict
        Dictionary from property_profile_based_on_dist where keys are void
        indices and values are lists of property arrays per bin.
    n_bins : int
        Number of distance bins (should match the binning used originally).

    Returns
    -------
    list
        List of concatenated property arrays, one per bin. Each element
        contains all property values for that bin across all voids.

    Examples
    --------
    >>> # Concatenate velocity properties across voids
    >>> all_bin_properties = concatenate_props(void_properties, n_bins=20)
    >>> 
    >>> # Calculate mean velocity in each bin across all voids
    >>> mean_velocities = [np.mean(bin_props) for bin_props in
    all_bin_properties]
    >>> 
    >>> # Properties in first bin across all voids
    >>> all_bin1_props = all_bin_properties[0]

    Notes
    -----
    - Useful for creating stacked profiles while preserving bin structure
    - The output length is n_bins (typically n_bins-1 to exclude overflow)
    - Uses itertools.chain for efficient concatenation of lists
    - Result can be used for statistical analysis per bin
    """
    concatenated_values = []

    for i in np.arange(n_bins)[:-1]:

        concatenated_values.append(
            list(
                itertools.chain.from_iterable(
                    d[i] for d in properties_dict.values()
                )
            )
        )
    return concatenated_values
