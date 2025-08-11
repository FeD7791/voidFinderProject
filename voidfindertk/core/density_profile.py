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

from voidfindertk.utils import statistics, counter_tools



# @attr.define(repr=False)
# class VoidsDensityProfile:

# =============================================================================
# FUNCTIONS
# =============================================================================

def interface(counts, box, radius):
    dist = counts.dist
    rho_mean = box.rho_med_
    return VoidsDensityProfile(dist=dist, rho_mean=rho_mean, count_type=str(counts.__class__.__name__), radius=radius)


@attr.define(repr=False)
class VoidsDensityProfile:

    _rho_mean = attr.field()
    _dist = attr.field()
    _count_type = attr.field()
    _radius = attr.field()

    @property
    def dist(self):
        return self._dist
    @property
    def rho_mean(self):
        return self._rho_mean
    @property
    def count_type(self):
        return self._count_type
    @property
    def radius(self):
        return self._radius
    
    def diff_profile(self, bins):
        bins_= _bins(bins=bins, dist=self._dist, counter_type=self._count_type)

        rho = _diff_profile(dist=self._dist, bins=bins_)

        return _rho(rho=rho, rho_mean=self._rho_mean) , _mids(bins=bins_) / self.radius[:, None]
    
    def cum_profile(self, bins):
        bins_= _bins(bins=bins, dist=self._dist, counter_type=self._count_type)

        rho = _cum_profile(dist=self._dist, bins=bins_)
        return _rho(rho=rho, rho_mean=self._rho_mean) , _mids(bins=bins_) / self.radius[:, None]
    
    def stacked_profile(self, bins, n_batches):
        bins_= _bins(bins=bins, dist=self._dist, counter_type=self._count_type)

        rho =_stacked_profile(dist=self._dist, bins=bins_)
        return np.average(_rho(rho=rho, rho_mean=self._rho_mean), axis=0) , (_mids(bins=bins_) / self.radius[:, None])[0] #, statistics.std(cov=cov)





def _diff_profile(dist:list, bins:int):
    """dist: normalized dist ; bins : [0 , rv]"""



    n_tracers_matrix = _histogram_1d(dist=dist, bins=bins)
    volumes = _volumes_from_bins(bins=bins)

    return n_tracers_matrix / volumes

def _cum_profile(dist:list, bins:int):


    n_tracers_matrix = _histogram_1d(dist=dist, bins=bins)
    volumes = _volumes_from_bins(bins=bins)
    cum_n_tracers_matrix = np.cumsum(n_tracers_matrix, axis=1)

    return cum_n_tracers_matrix / volumes


def _stacked_profile(dist:list, bins:int):

    n_tracers_matrix = _histogram_1d(dist=dist, bins=bins)
    volumes = _volumes_from_bins(bins=bins)

    densities = n_tracers_matrix / volumes

    # cov = statistics.jackknife_1d(
    #     matrix=n_tracers_matrix,
    #     n_batches=n_batches,
    #     estimator=statistics.estimator_wrapper(estimator=np.mean, axis=0)
    #     )
    return densities







def _histogram_1d(*, dist, bins):
    """Perform np.histogram per void."""
    n_tracers = []

    for d_, b_ in zip(dist,bins):
        counts, _ = np.histogram(d_, bins=b_)
        n_tracers.append(counts)
    # Transform to matrix of shape: n_tracers.shape = (n_voids, n_bins)
    n_tracers = np.array(n_tracers)

    return n_tracers

def _volumes_from_bins(*, bins):
    if len(bins.shape) == 2:
        dr = (bins[:, 1:]**3 - bins[:, :-1]**3)
    if len(bins.shape) == 1:
        dr = (bins[1:]**3 - bins[:-1]**3)
    volumes = (4 / 3) * np.pi * dr
    return volumes

def _mids(*, bins:np.ndarray):
    if len(bins.shape) == 2:
        return (bins[:, 1:] + bins[:, :-1]) / 2
    if len(bins.shape) == 1:
        return (bins[1:] + bins[:-1]) / 2

def _rho(*, rho:np.ndarray, rho_mean:float):
    return rho/ rho_mean - 1

def _bins(*, bins, dist, counter_type):
    if not isinstance(bins,int):
        return bins
    else:
        bins_= counter_tools.bins(dist=dist, n_bins=bins, counter_type=counter_type)
        return bins_