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

"""Maps to coordinate module."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np


from . import mapping_abc


@attrs.define(repr=False)
class MuS(mapping_abc.Mapping):
    """
    Mapping implementation for the (μ, s) coordinate system.

    Attributes
    ----------
    normalized_distance_vectors : list of np.ndarray
        List of arrays, each with shape (N_i, 3), containing normalized
        (x, y, z) distance vectors from void centers to tracers.

    alpha_beta_ : list of np.ndarray of shape (N_i, 2)
        List of 2D arrays where each array contains the (μ, s) coordinates for
        the tracers in a given void. These are computed automatically during
        initialization.

    Methods
    -------
    _alpha_mapping()
        Computes μ = |z / r| for each tracer distance vector.

    _beta_mapping()
        Computes s = r, the Euclidean distance for each tracer.

    """

    def mu(self):
        return self._alpha_mapping()
    
    def s(self, rv):
        return self._beta_mapping(rv=rv)


    def _alpha_mapping(self):
        # Use this to map to the mu coordinate
        # $\mu = |cos(\theta)| = |z/r|$ ; xyz_void.T[2] = z , dist = r
        # mu = cos(\theta)
        # First calculate r for each distance
        cos_mu = [
            # np.linalg.norm(xyz, axis=0) : for (x,y,z) --> r
            # xyz.T[2] = z coordinate of (x,y,z)
            # The below expression is then: z/r
            # np.abs(xyz.T[2] / np.linalg.norm(xyz, axis=1))
            xyz[:,2] / np.linalg.norm(xyz, axis=1)
            for xyz in self._xyz
        ]

        return cos_mu

    def _beta_mapping(self, rv):
        # Use this to map to the s coordinate
        s = [
            np.linalg.norm(xyz, axis=1)
            for xyz in self._xyz
        ]

        if rv==True:
            return [s_ / rv_ for s_, rv_ in zip(s, self._rv)]
        else:
            return s

    def __repr__(self):
        return "<MuS>"


@attrs.define(repr=False)
class SigmaPi(mapping_abc.Mapping):
    """
    Mapping implementation for the (σ, π) coordinate system.

    Attributes
    ----------
    normalized_distance_vectors : list of np.ndarray
        List of arrays, each with shape (N_i, 3), containing normalized
        (x, y, z) distance vectors from void centers to tracers.

    alpha_beta_ : list of np.ndarray of shape (N_i, 2)
        List of 2D arrays where each array contains the (σ, π) coordinates for
        the tracers in a given void.

    Methods
    -------
    _alpha_mapping()
        Computes σ = sqrt(x² + y²) for each tracer distance vector.

    _beta_mapping()
        Computes π = |z| for each tracer distance vector.

    """

    def sigma(self, rv):
        return self._alpha_mapping(rv=rv)
    
    def pi(self, rv):
        return self._beta_mapping(rv=rv)


    def _alpha_mapping(self, rv):
        # sigma = sqrt(x**2 + y**2)
        sigma = [
            np.sqrt(xyz[:,0] ** 2 + xyz[:,1] ** 2)
            for xyz in self._xyz
        ]
        if rv==True:
            return [sigma_ / rv_ for sigma_, rv_ in zip(sigma, self._rv)]
        else:
            return sigma

    def _beta_mapping(self, rv):
        # pi = z
        pi = [np.abs(xyz[:,2]) for xyz in self._xyz]
        if rv==True:
            return [pi_ / rv_ for pi_, rv_ in zip(pi, self._rv)]
        else:
            return pi

    def __repr__(self):
        return "<SigmaPi>"


def stacked_histogram_2d(alpha, beta, alpha_bins, beta_bins, a_range, b_range):
    
    if a_range is None and b_range is None:
        range_ = None
    else:
        range_ = [(a_range[0], a_range[1]), (b_range[0], b_range[1])]

    hist2d = []
    abins = []
    bbins = []

    for a, b in zip(alpha, beta):
        h, abin, bbin = np.histogram2d(
            x=a,
            y=b,
            bins=[alpha_bins, beta_bins],
            range=range_,
        )
        hist2d.append(h)
        abins.append(abin)
        bbins.append(bbin)

    return hist2d, np.array(abins), np.array(bbins)


def histogram2d(alpha, beta, alpha_bins, beta_bins, a_range, b_range, rad):
    # each xy_alpha_beta_counts has a list of (N,2) arrays (alpha, beta):
    # (mu,s) or (sigma, pi)
    # Here N = number of voids
    """Calculates histogram2d for a given void
    Parameters
    ----------
        xy_alpha_beta_counts : list
            List of (alpha, beta) coordinates for each void. The list has
            length of N, where N is the number of voids
    Returns
    -------
        hist2d, abin, bbin : tuple
        hist2d : List of 2d histograms for each of the N voids.
        abin : np.ndarray of alpha coordinates bins
        bbin : np.ndarray of beta coordinates bins
    """
    a_range = np.array(a_range)
    b_range = np.array(b_range)
    a_range = np.array([a_range * r for r in rad])
    b_range = np.array([b_range * r for r in rad])

    hist2d = []
    abins = []
    bbins = []
    for a, b, ar, br in zip(alpha, beta, a_range, b_range):
        h, abin, bbin = np.histogram2d(
            x=a,
            y=b,
            bins=[alpha_bins, beta_bins],
            # range=[(np.min(a), np.max(a)), (np.min(b), np.max(b))],
            range=[(ar[0], ar[1]), (br[0], br[1])],
        )
        hist2d.append(h)
        abins.append(abin)
        bbins.append(bbin)

    return hist2d, np.array(abins), np.array(bbins)


def volume_per_bins(map_, factor, alpha_bins, beta_bins):
    """Calculates DR, based on bins.

    Parameters
    ----------
        map_: str , [mu_s, sigma_pi]
            Mapping selection
        n_box : int
            Number of tracers in the box (len(box))
        box_volume : float
            Volume of the box (box.size**3)
        n_voids : int
            Number of voids
        alpha_bins : numpy.ndarray
        beta_bins : numpy.ndarray
    Returns
    -------
        dr : numpy.ndarray
    """

    if map_ == "mu_s":
        mu = alpha_bins[1:] - alpha_bins[:-1]
        rad3 = (beta_bins**3)[1:] - (beta_bins**3)[:-1]
        dr = 2 * 2 * np.pi * (1 / 3) * np.outer(mu, rad3)

    if map_ == "sigma_pi":
        sigma = (alpha_bins**2)[1:] - (alpha_bins**2)[:-1]
        pi = beta_bins[1:] - beta_bins[:-1]
        dr = 2 * np.pi * np.outer(sigma, pi)

    return factor * dr


def dot_product_2d(arr1, arr2):
    """Performs dot product to a list of 2D numpy.ndarray rowwise.
    Parameters
    ----------
        arr1 : list
            List of arrays of shape (n,3).

        arr2 : list
            List of arrays of shape (n,3).
    Returns
    -------
        dot_product : list
            List of arrays of shape (n,).
    """

    dot_product = [single_2d_dot_product(a1, a2) for a1, a2 in zip(arr1, arr2)]

    return dot_product


def single_2d_dot_product(arr1, arr2):
    """Perform dot product to two 2D numpy.ndarray rowwise."""
    return np.einsum("ij,ij->i", arr1, arr2)
