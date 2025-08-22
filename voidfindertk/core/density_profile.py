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

from . import density_profile_abc
from ..utils import statistics, format_outputs

# =============================================================================
# FUNCTIONS
# =============================================================================

def interface(counts, box, radius, profile_type="fixed_scale"):
    dist = counts.dist
    rho_mean = box.rho_med_

    if profile_type=="fixed_scale":
        return DensityProfileFixedScale(dist=dist, rho_mean=rho_mean, radius=radius)
    if profile_type=="scaled_radius":
        return DensityProfileScaledRadius(dist=dist, rho_mean=rho_mean, radius=radius)



@attr.define(repr=False)
class DensityProfileFixedScale(density_profile_abc.VoidsDensityProfile):
    def diff_profile(self, bins, range):

        n_tracers_matrix = []
        for d_ in self._dist:
            n_tracers, bins_ = np.histogram(d_, bins=bins, range=range)
            n_tracers_matrix.append(n_tracers)
        
        rho = np.array(n_tracers_matrix) / _volume_1d(bins=bins_)

        return format_outputs.Namespace(
            radius = bins_,
            rho=rho
        )


@attr.define(repr=False)
class DensityProfileScaledRadius(density_profile_abc.VoidsDensityProfile):
    # TODO: Add plot accesor and repr

    _radius = attr.field()

    @property
    def radius(self):
        return self._radius
    
    def diff_profile(self, bins, range=None):

        range = _range(range=range, radius=self._radius)
        rho, bins_ = _diff_profile(dist=self._dist, bins=bins, range=range)
        return format_outputs.Namespace(
            r_v=_mids(bins=bins_) / self.radius[:, None],
            rho=_rho(rho=rho, rho_mean=self._rho_mean)
        )

    
    def cum_profile(self, bins, range=None):

        range = _range(range=range, radius=self._radius)
        rho, bins_ = _cum_profile(dist=self._dist, bins=bins, range=range)
        return format_outputs.Namespace(
            r_v=_mids(bins=bins_) / self.radius[:, None],
            rho=_rho(rho=rho, rho_mean=self._rho_mean)
        )

    
    def stacked_profile(self, bins, n_batches, range=None, idx=None):

        range = _range(range=range, radius=self._radius)
        rho, bins_ =_stacked_profile(dist=self._dist, bins=bins, range=range)



        if idx is not None:
            rho = rho[idx]
            bins_ = bins_[idx]
            radius = self._radius[idx]

            cov = statistics.simple_1d_jackknife(
                matrix=_rho(rho=rho, rho_mean=self._rho_mean),
                n_batches=n_batches,
                )
            return format_outputs.Namespace(
                r_v=(_mids(bins=bins_) / radius[:, None])[0],
                rho=np.average(_rho(rho=rho, rho_mean=self._rho_mean), axis=0),
                cov=cov
            )
        else:

            cov = statistics.simple_1d_jackknife(
                matrix=_rho(rho=rho, rho_mean=self._rho_mean),
                n_batches=n_batches,
                )
            return format_outputs.Namespace(
                r_v=(_mids(bins=bins_) / self.radius[:, None])[0],
                rho=np.average(_rho(rho=rho, rho_mean=self._rho_mean), axis=0),
                cov=cov
            )





def _diff_profile(*, dist:list, bins:int, range):
    """dist: normalized dist ; bins : [0 , rv]"""

    
    n_tracers_matrix, bins_ = _histogram_1d(dist=dist, bins=bins, range=range)
    volumes = _volumes_from_bins(bins=bins_)

    return n_tracers_matrix / volumes, bins_

def _cum_profile(*, dist:list, bins:int, range):


    n_tracers_matrix, bins_ = _histogram_1d(dist=dist, bins=bins, range=range)
    volumes = _volumes_from_bins(bins=bins_)
    cum_n_tracers_matrix = np.cumsum(n_tracers_matrix, axis=1)

    return cum_n_tracers_matrix / volumes, bins_


def _stacked_profile(*, dist:list, bins:int, range):

    n_tracers_matrix, bins_ = _histogram_1d(dist=dist, bins=bins, range=range)
    volumes = _volumes_from_bins(bins=bins_)

    densities = n_tracers_matrix / volumes

    # cov = statistics.jackknife_1d(
    #     matrix=n_tracers_matrix,
    #     n_batches=n_batches,
    #     estimator=statistics.estimator_wrapper(estimator=np.mean, axis=0)
    #     )
    return densities, bins_







def _histogram_1d(*, dist, bins, range):
    """Perform np.histogram per void."""
    n_tracers = []
    bins_ = []

    for d_, r_  in zip(dist, range):
        counts, bin_ = np.histogram(d_, bins=bins, range=r_)
        n_tracers.append(counts)
        bins_.append(bin_)
    # Transform to matrix of shape: n_tracers.shape = (n_voids, n_bins)
    n_tracers = np.array(n_tracers)
    bins_ = np.array(bins_)

    return n_tracers, bins_

def _volume_1d(*, bins):
    dr = bins[1:]**3 - bins[:-1]**3
    volumes = (4/3) * np.pi * dr
    return volumes

def _volumes_from_bins(*, bins:np.ndarray):
    """Maps bins to spherical volume.

    Parameters
    ----------
        bins : numpy.ndarray
            2D array of bins for each void.
    Returns
    -------
        volumes : numpy.ndarray
            2D array of spherical volumes per bin for each void.
    """

    dr = (bins[:, 1:]**3 - bins[:, :-1]**3)

    volumes = (4 / 3) * np.pi * dr
    return volumes

def _mids(*, bins:np.ndarray):
    if len(bins.shape) == 2:
        return (bins[:, 1:] + bins[:, :-1]) / 2
    if len(bins.shape) == 1:
        return (bins[1:] + bins[:-1]) / 2

def _rho(*, rho:np.ndarray, rho_mean:float):
    return rho/ rho_mean - 1

def _range(*, range, radius):
    if range is not None:
        min_ = range[0] * radius
        max_ = range[1] * radius
        range = np.column_stack((min_, max_))
    else:
        range = len(radius) * [None]
    return range