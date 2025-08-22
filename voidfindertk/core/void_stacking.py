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

from tqdm import tqdm

import numpy as np

from ..utils import statistics, format_outputs

# =============================================================================
# FUNCTIONS
# =============================================================================


def interface(dist:list, property:list, bins, range, n_batches):

    concatenated_dist = np.concatenate(dist)
    concatenated_property = np.concatenate(property)
    bins_ = np.histogram(concatenated_dist, bins=bins, range=range)[1]

    props_per_bin = stack_voids_by_dist(concatenated_dist=concatenated_dist, concatenated_property=concatenated_property, bins_=bins_)

    cov = jackknife(dist=dist, property=property, bins_=bins_, n_batches=n_batches, estimator=np.mean)
    return format_outputs.Namespace(property=props_per_bin, cov=cov)


def stack_voids_by_dist(*, concatenated_dist, concatenated_property, bins, range):
    """Builds list of properties of tracers based on distance binning.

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
        props_per_bin.append(concatenated_property[digitize_index==i])
    return format_outputs.Namespace(bins=bins_, properties=props_per_bin)

def jackknife(*, dist, property, bins_:np.ndarray, n_batches:int, estimator, range):

    """Performs jackknife error calculation.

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

        dist_subbatch = dist_batches[:i] + dist_batches[i+1:]
        prop_subbatch = prop_batches[:i] + prop_batches[i+1:]
        props_ = stack_voids_by_dist(
            concatenated_dist=np.concatenate(dist_subbatch),
            concatenated_property=np.concatenate(prop_subbatch),
            bins=bins_,
            range=range
            )

        # len(props_) = n_bins
        theta_i.append(np.array(list(map(estimator, props_.properties))))


    theta_i = np.array(theta_i) # shape = (n_batches, n_bins)
    theta_mean = np.mean(theta_i, axis=0) # shape = (n_bins,)

    coef = (n_batches - 1) / n_batches # float

    jack = theta_i - theta_mean # shape = (n_batches, n_bins)

    jack2 = [np.outer(j_, j_) for j_ in jack] # list of n_bins x n_bins

    cov = coef* np.sum(jack2, axis=0) # shape=(n_bins, n_bins)

    return cov

