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

"""Maps to coordinate module."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np


from . import mapping_abc


@attrs.define(repr=False)
class MuS(mapping_abc.Mapping):
    """Mapping implementation for the (μ, s) coordinate system.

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

    @property
    def mu(self):
        """μ = z / s of each tracer, per void."""
        return self._alpha_mapping

    @property
    def s(self):
        """Distance s = sqrt(x**2 + y**2 + z**2) of each tracer, per void."""
        return self._beta_mapping

    @property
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
            xyz[:, 2] / np.linalg.norm(xyz, axis=1)
            for xyz in self._xyz
        ]

        return cos_mu

    @property
    def _beta_mapping(self):
        # Use this to map to the s coordinate
        s = [np.linalg.norm(xyz, axis=1) for xyz in self._xyz]

        return s

    def __repr__(self):
        """Return the string representation."""
        return "<MuS>"


@attrs.define
class SurveyMuS(MuS):
    """Mapping to (μ, s) with μ taken along a line of sight.

    μ is the projection of each tracer vector on the line of sight of its
    void, divided by s.

    Parameters
    ----------
    xyz : list of numpy.ndarray
        Per void, the (n_i, 3) tracer vectors relative to the void center.
    los : numpy.ndarray, shape (n_voids, 3) or (1, 3)
        Line of sight of each void, or a single one for all of them.

    Raises
    ------
    ValueError
        If ``los`` does not have 3 columns.
    """

    _los = attrs.field()

    def __attrs_post_init__(self):
        """Finish the initialization after the attrs ``__init__``."""
        if isinstance(self._los, np.ndarray):
            if self._los.shape[1] != 3:
                raise ValueError(
                    " 'los' parameter should be shape (n_voids, 3) or (1, 3)"
                )
            elif self._los.shape == (1, 3):
                self._los = np.repeat(
                    self._los[None, :], len(self._xyz), axis=0
                )

    def __repr__(self):
        """Return the string representation."""
        return super().__repr__()

    @property
    def _pi(self):
        """Project vectors on the line of sight.

        Tipically los can be the unitary vector pointing towards the void
        centre
        """
        pi = [
            np.sum(xyz * los_, axis=1)
            for xyz, los_ in zip(self._xyz, self._los)
        ]
        return pi

    @property
    def mu(self):
        """μ = π / s, with π the projection on the line of sight."""
        pi = self._pi
        mu = [pi_ / s_ for pi_, s_ in zip(pi, self.s)]
        return mu


@attrs.define(repr=False)
class SigmaPi(mapping_abc.Mapping):
    """Mapping implementation for the (σ, π) coordinate system.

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

    @property
    def sigma(self):
        """σ = sqrt(x**2 + y**2) of each tracer, per void."""
        return self._alpha_mapping

    @property
    def pi(self):
        """π = |z| of each tracer, per void."""
        return self._beta_mapping

    @property
    def _alpha_mapping(self):
        # sigma = sqrt(x**2 + y**2)
        sigma = [np.sqrt(xyz[:, 0] ** 2 + xyz[:, 1] ** 2) for xyz in self._xyz]

        return sigma

    @property
    def _beta_mapping(self):
        # pi = z
        pi = [np.abs(xyz[:, 2]) for xyz in self._xyz]

        return pi

    def __repr__(self):
        """Return the string representation."""
        return "<SigmaPi>"
