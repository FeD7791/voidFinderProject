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
import itertools
import math

import numpy as np

# TODO : agregar a alvaro a todos los header

# =============================================================================
# JACKKNIFE
# =============================================================================


def estimator_wrapper(estimator, **kwargs):
    """
    Wrap an estimator function to accept a single `values` argument.

    This wrapper is useful for adapting functions that take additional keyword
    arguments, so they can be used in contexts that require a unary function.

    Parameters
    ----------
    estimator : callable
        The function to be wrapped. It must accept `values` as its first
        argument and optionally any number of keyword arguments.
    **kwargs : dict
        Additional keyword arguments to be passed to `estimator` when the
        wrapped function is called.

    Returns
    -------
    callable
        A function that takes a single argument `values` and internally calls
        `estimator(values, **kwargs)`.
    """
    def _estimator_(values):
        return estimator(values, **kwargs)
    return _estimator_


# Block Jacknife
def jackknife_1d(matrix, n_batches, estimator):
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

    estimator : callable
        The estimator that is going to be used for the jackknife calculation.
        Examples: np.mean, np.sum or any other.

    Returns
    -------

    cov : ndarray of shape (n_bins, n_bins)
        The covariance matrix estimated from the jackknife resampling.
    """


    coef, theta_i_theta_dot = _block(
        matrix=matrix,
        n_batches=n_batches,
        estimator= estimator
        )
    
    # Covariance Matrix: This matrix is n_bins x n_bins
    cov = (coef * theta_i_theta_dot.T) @ theta_i_theta_dot


    return cov



def _split_list(lst, n):
    """
    Split a list into n parts as evenly as possible.

    Parameters:
        lst (list): The list to split.
        n (int): The number of parts to split into.

    Returns:
        List of lists: A list containing n sublists.
    """
    k, r = divmod(len(lst), n)
    return [
        lst[i * k + min(i, r) : (i + 1) * k + min(i + 1, r)] for i in range(n)
    ]


# TODO : finish this for vgcf
# def _block_2d()

# def _block_jackknife(var_: list, n_blocks: int):
#     """
#     Parameters
#     ----------
#         var_ : list
#             List of the estochastic variable var to be used to calculate the
#             covariance matrix.
#         n_blocks : int
#             Number of blocks the list input of var_ is going to be devided.
#             Each batch will contain m var_ elements.
#     Notes
#     -----
#         We are asuming that var_ has a list of N values, and the covariance
#         matrix is calculted using the remove 1 element at a time.
#     """
#     # 1) Divide data in B blocks
#     blocks = _split_list(var_, n_blocks)

#     # 2) For each block we remove block i and calculate theta(i)
#     list_of_theta_i = _remove_single_block_and_calculate_theta_i(
#         blocks=blocks, n_var=len(var_)
#     )

#     # 3) Build theta_jack summing over the theta_i (This is the mean)
#     theta_jack = (1 / n_blocks) * np.sum(list_of_theta_i, axis=0)

#     # 4) Compute the variance factor
#     var_factor = (n_blocks - 1) / n_blocks

#     # 5) Construct theta(i)-theta_{jack}
#     theta_blocks = list_of_theta_i - theta_jack

#     # 6)Flatten mean and each block (Generate B 1d arrays of abin+bbin long)
#     blocks_reshaped = np.reshape(theta_blocks, (n_blocks, -1))

#     # Finally calculate matrix for variance, this should be  abin+bbin x
#     # abin+bbin
#     matrix = blocks_reshaped.T @ blocks_reshaped
#     # Multiply by factor to get the final covariance
#     covariance = var_factor * matrix
#     return theta_jack, covariance


# =============================================================================
# BLOCK
# =============================================================================

def _batches_block(matrix, n_batches):
    return np.array_split(matrix, n_batches, axis=0)

def _block(*, matrix, n_batches, estimator):

    batches = _batches_block(matrix=matrix, n_batches=n_batches)

    theta_i_theta_dot = _calculate_theta_i_block(
        batches=batches, estimator=estimator
        )

    # Calcualte coef
    # coef = [_coef_remove_d(n_elements=n_elements, d_removed=d) for d in d_]
    coef = _coef_block(n_batches=n_batches)

    return coef, theta_i_theta_dot



def _calculate_theta_i_block(*, batches, estimator):
    """Applies the estimator to the variables in batches to obtain theta(i).

    Parameters
    ----------
        batches: list, lenght: n_batches.
            List of array elements, where each array are values in bins for
            a variable. Each array element has shape=(k,n_bins).
        estimator: callable
            A function that symbolizes an estimator. Example: the np.mean.
    Returns
    -------
        theta_i_theta_dot: numpy.ndarray , shape(n_batches, n_bins)
            Here 
    """
    theta_i = []
    for indx_, batch_ in enumerate(batches):
        # TODO find better way to do this
        arr = np.vstack(batches[:indx_] + batches[indx_+1:])
        theta_i.append(estimator(arr)) # axis=0

    theta_dot = np.mean(theta_i, axis=0)

    theta_i_theta_dot = np.array([ti -td for ti,td in zip(theta_i, theta_dot)])

    return theta_i_theta_dot

def _coef_block(*, n_batches):
    coef = (n_batches - 1) / n_batches
    return coef


def simple_1d_jackknife(matrix, n_batches, estimator=np.mean):
    """Block Jackknife.

    Parameters
    ----------
        matrix : numpy.ndarray, shape=(n_voids, n_bins)
            Matrix with voids property divided by bin. In this case density.
        n_batches : int
            Number of batches to split the matrix into
        estimator : function
            Estimator desired for calculation.
    Returns
    -------
        cov : numpy.ndarray, shape=(n_bins, n_bins)
            Final covariance.
    """
    splits = np.array_split(matrix, n_batches, axis=0)

    splits = [np.vstack(comb) for comb in list(itertools.combinations(splits, n_batches - 1))]

    theta_i = np.array([estimator(split, axis=0) for split in splits])

    theta_mean = estimator(theta_i, axis=0)

    coef = (n_batches - 1) / n_batches

    jack = theta_i - theta_mean

    jack2 = [np.outer(j_, j_) for j_ in jack]

    cov = coef* np.sum(jack2, axis=0)

    return cov


def _combs(splits):
    indexes = np.arange(len(splits))
    combs = list(itertools.combinations(splits, 3))

# =============================================================================
# LEAVE D Out
# =============================================================================


def _coef_remove_d(*, n_elements, d_removed):
    """Calculates the Jackknife coefficient of the case leave d out.
    Parameters
    ----------
        n_elements: int.
            Number of total elements in the sample, wihout dividing
            them. This is the whole sample.
        d_removed: int.
            Number of removed elements for the leave d out.
    
    returns
    -------
        coef : float
            Value of the coefficient
    """
    coef = (n_elements - d_removed)/ (d_removed * math.comb(n_elements, d_removed))
    return coef



# TODO : Terminar de separar esto y llevarlo todo a un objeto.

def _leave_d(*, matrix, n_batches, estimator):

    n = matrix.shape[0]
    d = 2  # number of elements to leave out

    # Generate all indices of length d to leave out
    all_combinations = list(itertools.combinations(range(n), d))

    theta_i = []
    for indices_to_remove in all_combinations:
        # Select rows NOT in indices_to_remove
        indices_to_keep = [i for i in range(n) if i not in indices_to_remove]
        submatrix = matrix[indices_to_keep, :]
        
        theta_i.append(estimator(submatrix))

    theta_dot = np.mean(theta_i, axis=0)

    theta_i_theta_dot = np.array([ti -td for ti,td in zip(theta_i, theta_dot)])

    return theta_i_theta_dot

# =============================================================================
# UTILS
# =============================================================================

def std(cov:np.ndarray):
    return np.sqrt(np.diag(cov))
