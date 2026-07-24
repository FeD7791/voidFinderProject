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
from collections.abc import Iterable

import attr

import numpy as np

from scipy.stats import entropy

from . import density_plot
from ..counters import counter_tools
from ....utils import format_outputs, validators
from .environment_analyzer import GridProfile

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
    

    return DensityProfile(
        dist=counts.dist,
        box_mean_density=box.rho_med_,
        void_radius=radius,
        rv_dist=counter_tools.void_radius_dist(counts=counts, radius=radius),
        distance_unit=str(box.x.unit)
    )

@attr.define(repr=False)
class DensityProfile:

    _dist:object = attr.field()
    _box_mean_density:float = attr.field()
    _void_radius:np.ndarray = attr.field()
    _rv_dist:np.ndarray = attr.field()
    _distance_unit:str = attr.field()

    # Plot accessor
    plot: "density_plot.VoidsDensityProfilePlotter" = attr.field(
        init=False,
        default=attr.Factory(
            lambda self: density_plot.VoidsDensityProfilePlotter(self),
            takes_self=True,
        ),
    )

    def __repr__(self):
        """
        Return string representation of the density profile.

        Returns
        -------
        str
            Formatted string with class name and key attributes.
        """
        repr = format_outputs.repr(self_class=self)
        return repr
    
    def _index_handler(self, index):
        if index is None:
            index = np.arange(0, len(self._dist), 1)
        else:
            validators.isinstance_of(value=index, obj=Iterable, name="index")
            validators.array_dtype_validator(
                array=index, dtype=np.integer, name="index")
        return index



    def integrated(self, bins, rv=False, index=None, clean_n=5):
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
        # validators.isinstance_of(value=bins, obj=Iterable, name="bins")


        if rv:
            dist = self._rv_dist
        else:
            dist = self._dist
        void_radius = self._void_radius


        n_tracers_matrix = []
        for d_ in dist:
            n_tracers, bins_ = np.histogram(d_, bins=bins)
            n_tracers_matrix.append(n_tracers)

        if rv:
            volumes = np.array([_volume_1d(bins=bins_*r) for r in void_radius])
            volumes = np.cumsum(volumes, axis=1)
        else:
            volumes = _volume_1d(bins=bins_)
            volumes = np.cumsum(volumes)

        n_tracers_matrix = np.array(n_tracers_matrix)
        
        sum_n_tracers_matrix = np.cumsum(n_tracers_matrix, axis=1)

        mask = sum_n_tracers_matrix < clean_n

        single_profiles = sum_n_tracers_matrix / volumes


        single = single_profiles / self._box_mean_density - 1

        single[mask] = -1

        single = single[self._index_handler(index)]
        stacked_profile = np.mean(single_profiles , axis=0)



        return format_outputs.Namespace(
            radius=_mids(bins=bins_),
            stacked=stacked_profile / self._box_mean_density - 1,
            single=single
        )
    
    
    def differential(self, bins, rv=False, index=None):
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
        validators.isinstance_of(value=bins, obj=Iterable)

        if rv:
            dist = self._rv_dist
        else:
            dist = self._dist
        void_radius = self._void_radius

        n_tracers_matrix = []
        for d_ in dist:
            n_tracers, bins_ = np.histogram(d_, bins=bins)
            n_tracers_matrix.append(n_tracers)

        if rv:
            volumes = np.array([_volume_1d(bins=bins_*r) for r in void_radius])
        else:
            volumes = _volume_1d(bins=bins_)


        single_profiles = np.array(n_tracers_matrix) / volumes
        single_profiles = single_profiles[self._index_handler(index)]
        stacked_profile = np.mean(single_profiles, axis=0)

        return format_outputs.Namespace(
            radius=_mids(bins=bins_),
            stacked=stacked_profile / self._box_mean_density - 1,
            single=single_profiles / self._box_mean_density -1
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



