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

    mu = attrs.field(init=False)
    s = attrs.field(init=False)

    def __attrs_post_init__(self):
        super().__attrs_post_init__()
        self.mu = self.alpha_
        self.s = self.beta_

    def _alpha_mapping(self):
        # Use this to map to the mu coordinate
        # $\mu = |cos(\theta)| = |z/r|$ ; xyz_void.T[2] = z , dist = r
        # First calculate r for each distance
        cos_mu = [
            # np.linalg.norm(xyz, axis=0) : for (x,y,z) --> r
            # xyz.T[2] = z coordinate of (x,y,z)
            # The below expression is then: z/r
            np.abs(xyz.T[2] / np.linalg.norm(xyz, axis=1))
            for xyz in self.normalized_distance_vectors
        ]

        return cos_mu

    def _beta_mapping(self):
        # Use this to map to the s coordinate
        s = [
            np.linalg.norm(xyz, axis=1)
            for xyz in self.normalized_distance_vectors
        ]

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

    sigma = attrs.field(init=False)
    pi = attrs.field(init=False)

    def __attrs_post_init__(self):
        super().__attrs_post_init__()
        self.sigma = self.alpha_
        self.pi = self.beta_

    def _alpha_mapping(self):
        # sigma = sqrt(x**2 + y**2)
        sigma = [
            np.sqrt(xyz.T[0] ** 2 + xyz.T[1] ** 2)
            for xyz in self.normalized_distance_vectors
        ]
        return sigma

    def _beta_mapping(self):
        # pi = z
        pi = [np.abs(xyz.T[2]) for xyz in self.normalized_distance_vectors]
        return pi

    def __repr__(self):
        return "<SigmaPi>"
    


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


    dot_product = [
        single_2d_dot_product(a1, a2) for a1,a2 in zip(arr1, arr2)
    ]

    return dot_product

def single_2d_dot_product(arr1, arr2):
    """Perform dot product to two 2D numpy.ndarray rowwise.
    
    """
    return np.einsum("ij,ij->i", arr1, arr2)