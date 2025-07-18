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

"""Statistics module."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np


# =============================================================================
# JACKKNIFE
# =============================================================================

# Block Jacknife
def matrix_block_jackknife(matrix, n_batches):
    """
    Perform block jackknife resampling to estimate the covariance.

    This function assumes that you have samples on the row of the matrix, and
    that this samples have different values for each bin (columns).

    Divides the input data into `n_batches` blocks (along axis 0
    ), computes leave-one-block-out estimates (`theta_i`), and then estimates
    the jackknife mean (`theta_jack`) and covariance matrix of the statistic.

    Parameters
    ----------
    matrix : list
        A list of lenght n_samples (voids usually) of numpy.ndarray of shape
        (n_bins,).

    n_batches : int
        The number of batches (blocks) to split `matrix` into for
        jackknife resampling.

    Returns
    -------
    theta_jack_2d : ndarray of shape (1, n_bins)
        The mean jackknife estimate of the binned statistic, reshaped as 2D.

    covariance : ndarray of shape (n_bins, n_bins)
        The covariance matrix estimated from the jackknife resampling.
    """
    n_bins = len(matrix[0])
    # hist matrix is a np.ndarray shape (n_samples, n_bins)
    # 1. Split the matrix in n_batches, it returns a list
    batches = np.array_split(matrix, n_batches, axis=0)

    # 2. Built theta_i removing a batch at a time
    # theta_i is a list of arrays
    theta_i = _theta_i(batches=batches, n_samples=len(matrix))

    # 3. Calculate theta_jack
    theta_jack = (1 / n_batches) * np.sum(theta_i, axis=0)

    # 4. Cast theta_jack from 1xn_bins to 2D
    theta_jack_2d = theta_jack.reshape(-1, n_bins)

    # 5. Compute Block Jackknife factor:
    factor = ((n_batches - 1) / n_batches)

    # 6. Compute Jackknife covariance.
    covariance = factor * (
        theta_jack_2d.T @ theta_jack_2d
    )

    return theta_jack_2d, covariance




def _theta_i(batches, n_samples):
    """
    Compute leave-one-batch-out estimates.

    This function calculates the theta(i) for a block jackknife resampling.

    Parameters
    ----------
    batches : list of lists
        List where each element is a list of k (k may vary from list to list)
        numpy.ndarray of shape (n_bin,). The total number of arrays in batches
        is equal to n_samples (Usually voids).

    n_samples : int
        Total number of voids across all batches, i.e., sum of all `n_i`.

    Returns
    -------
    theta_i : list of ndarray
        List of arrays, each corresponding to the statistic computed by
        removing one batch from the full set.

    Notes
    -----
    This function is used in the context of a block jackknife calculation.
    """
    # Get the total contribution of all the batches.
    full_sum = np.sum(np.concatenate(batches), axis=0)

    theta_i = []
    for batch in batches:
        # "Remove" batch
        # This is equivalent to remove its contribution to the total sum
        sum_without_single_batch = full_sum - np.sum(batch, axis=0)


        factor = 1 / np.where(
            (n_samples - len(batch))>0, # Allowed values
            (n_samples - len(batch)), 
            1 # 1 if zero or negative values
            )
        theta_i.append(factor * sum_without_single_batch)
    return theta_i




def jackknife_velocity_profile(V, C):
    """
    Jackknife error estimation for stacked velocity profile.

    Parameters
    ----------
    V : ndarray of shape (n_voids, n_bins)
        Per-void sum of radial velocities.
    C : ndarray of shape (n_voids, n_bins)
        Per-void count of tracers.

    Returns
    -------
    profile : ndarray of shape (n_bins,)
        Stacked velocity profile (tracer-weighted mean).
    jk_error : ndarray of shape (n_bins,)
        Jackknife standard error per bin.
    """
    n_voids, n_bins = V.shape
    # Full profile
    total_V = np.sum(V, axis=0)
    total_C = np.sum(C, axis=0)
    with np.errstate(divide='ignore', invalid='ignore'):
        full_profile = np.where(total_C > 0, total_V / total_C, 0.0)

    # Jackknife resamples
    jk_profiles = np.zeros((n_voids, n_bins))
    for i in range(n_voids):
        V_jk = total_V - V[i]
        C_jk = total_C - C[i]
        with np.errstate(divide='ignore', invalid='ignore'):
            jk_profiles[i] = np.where(C_jk > 0, V_jk / C_jk, 0.0)

    # Jackknife error
    mean_jk = np.mean(jk_profiles, axis=0)
    squared_diffs = (jk_profiles - mean_jk) ** 2
    jk_error = np.sqrt((n_voids - 1) / n_voids * np.sum(squared_diffs, axis=0))

    return full_profile, jk_error