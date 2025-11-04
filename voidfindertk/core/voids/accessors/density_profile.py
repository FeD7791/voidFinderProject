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

"""Density Profile module."""

# =============================================================================
# IMPORTS
# =============================================================================


import attr

import numpy as np

from ..counters import counter_tools
from . import density_profile_abc
from ....utils import format_outputs

# =============================================================================
# FUNCTIONS
# =============================================================================


def interface(counts, box, radius):
    """
    Return a density profile object based on the specified type.

    Parameters
    ----------
    counts : object
        Object containing distances of tracers from void centers. Must have
        attribute `dist`.
    box : object
        Box object containing the tracer mean density `rho_med_`.
    radius : float or array-like
        Radius of the void(s).
    profile_type : str
        Type of profile. Supported values: "fixed_scale", "scaled_radius".

    Returns
    -------
    density_profile_abc.VoidsDensityProfile
        Instance of a density profile subclass (fixed scale or scaled radius).
    """
    
    counts_ = counts.copy(
        rv_dist=counter_tools.void_radius_dist(counts=counts, radius=radius)
        )

    return DensityProfile(
        counts=counts_,
        rho_mean=box.rho_med_,
        radius=radius
    )

@attr.define(repr=False)
class DensityProfile(density_profile_abc.VoidsDensityProfile):



    def integrated(self, bins, rv=False):  # noqa: A002
        """
        Compute the cumulative density profile.

        Parameters
        ----------
        bins : int
            Number of radial bins.
        range : list or None
            Minimum and maximum distances for histogramming. If None, the
            range is computed from the tracer distances.

        Returns
        -------
        format_outputs.Namespace
            Object containing `radius` (bin midpoints) and `profile`
            (cumulative delta rho / rho_mean).
        """


        if rv:
            dist = self._counts.rv_dist


        else:
            dist = self._counts.dist


        n_tracers_matrix = []
        for d_ in dist:
            n_tracers, bins_ = np.histogram(d_, bins=bins)
            n_tracers_matrix.append(n_tracers)

        if rv:
            volumes = np.array([_volume_1d(bins=bins_*r) for r in self._radius])
            volumes = np.cumsum(volumes, axis=1)
        else:
            volumes = _volume_1d(bins=bins_)
            volumes = np.cumsum(volumes)

        n_tracers_matrix = np.array(n_tracers_matrix)


        # VERIFIED OK
        single_profiles = np.cumsum(
            n_tracers_matrix, axis=1
            ) / volumes
        stacked_profile = np.mean(single_profiles , axis=0)

        return format_outputs.Namespace(
            radius=_mids(bins=bins_),
            stacked=stacked_profile / self._rho_mean - 1,
            single=single_profiles / self._rho_mean - 1
        )
    
    def differential(self, bins, rv=False):
        """
        Compute the differential density profile.

        Parameters
        ----------
        bins : int
            Number of radial bins.
        range : list or None
            Minimum and maximum distances for histogramming. If None, the
            range is computed from the tracer distances.

        Returns
        -------
        format_outputs.Namespace
            Object containing `radius` (bin midpoints) and `profile`
            (delta rho / rho_mean).
        """
        if rv:
            dist = self._counts.rv_dist



        else:
            dist = self._counts.dist



        n_tracers_matrix = []
        for d_ in dist:
            n_tracers, bins_ = np.histogram(d_, bins=bins)
            n_tracers_matrix.append(n_tracers)

        if rv:
            volumes = np.array([_volume_1d(bins=bins_*r) for r in self._radius])
        else:
            volumes = _volume_1d(bins=bins_)


        single_profiles = np.array(n_tracers_matrix) / volumes
        stacked_profile = np.mean(single_profiles, axis=0)

        return format_outputs.Namespace(
            radius=_mids(bins=bins_),
            stacked=stacked_profile / self._rho_mean - 1,
            single=single_profiles / self._rho_mean -1
        )


# =============================================================================
# UTILS
# =============================================================================


def _volume_1d(*, bins):
    dr = bins[1:] ** 3 - bins[:-1] ** 3
    volumes = (4 / 3) * np.pi * dr
    return volumes



def _mids(*, bins: np.ndarray):
    if len(bins.shape) == 2:
        return (bins[:, 1:] + bins[:, :-1]) / 2
    if len(bins.shape) == 1:
        return (bins[1:] + bins[:-1]) / 2



