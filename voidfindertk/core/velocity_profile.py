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

"""Velocity Profile."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np


from . import plot_acc
from ..utils import statistics

from ..utils import format_outputs
from ..core import void_stacking

# =============================================================================
# FUNCTIONS
# =============================================================================

def interface(counts, v_xyz, radius, range):
    v_mean = _mean_velocity(v_xyz=v_xyz, dist=counts.dist, range=range, radius=radius, index=counts.index)

    counts.velocity = [v_xyz[id] for id in counts.index]

    rho_vel = _radial_velocity(counts=counts, v_mean=v_mean)

    counts.rho_vel = rho_vel

    return VelocityProfile(counts=counts, radius=radius, v_mean=v_mean)


def _mean_velocity(v_xyz, dist, range, radius, index):
    range_ = np.array([[range[0]*rv, range[1]*rv] for rv in radius])
    v_mean = [np.mean(v_xyz[idx][np.where((d_>ran[0])&(d_<= ran[1]))[0]], axis=0) for d_,ran, idx in zip(dist, range_, index)]
    return np.array(v_mean)

@attrs.define
class VelocityProfile:
    _counts = attrs.field()
    _radius = attrs.field()
    _v_mean = attrs.field()

    @property
    def counts(self):
        return self._counts
    @property
    def radius(self):
        return self._radius

    # Plot accessor
    plot: "plot_acc.VelocityProfilePlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: plot_acc.VelocityProfilePlotter(self), takes_self=True
        ),
    )

    def differential_profile(self, bins, range=[0,1]):

        profile_, mids_, bins_, n_tracers_, std_ = _velocity_profile(
            counts=self._counts,
            bins_=bins,
            r_v=self._radius,
            range=range
            )


        n_tracers_[n_tracers_ == 0 ] = 1 # Avoid dividing by 0

        return format_outputs.Namespace(
            mids = mids_/self._radius[:, None],
            profile = profile_/n_tracers_,
            bins = bins_,
            std = std_
        )

    def cummulative_profile(self, bins, range=[0,1]):



        profile_, mids_, bins_, n_tracers_, _ = _velocity_profile(
            counts=self._counts,
            bins_=bins,
            r_v=self._radius,
            range=range
            ) # TODO : SOLVE THE APPROPIATE WAY TO PROVIDE ERROR HERE
        
        profile_ = np.cumsum(profile_, axis=1)

        n_tracers_ = np.cumsum(n_tracers_, axis=1)
        n_tracers_[n_tracers_==0] = 1

        return format_outputs.Namespace(
            mids = mids_/self._radius[:, None],
            profile = profile_/n_tracers_,
            bins = bins_
        )

    
    def stacked_profile(self, bins, range, n_batches=None):

        dist = np.concatenate(self._counts.dist)
        rho_vel = np.concatenate(self._counts.rho_vel)

        stacked_output = void_stacking.stack_voids_by_dist(
            concatenated_dist=dist,
            concatenated_property=rho_vel,
            bins_=bins,
            range=range
            )
        
        bins_ = stacked_output.bins
        mean_ = np.array(list(map(np.mean, stacked_output.properties)))


        if n_batches is not None:
            cov = void_stacking.jackknife(
                dist=self._counts.dist,
                property=self._counts.velocity,
                bins_=bins_,
                n_batches=n_batches,
                estimator=np.mean
            )
            return format_outputs.Namespace(
                mids = (bins_[1:]+bins_[:-1]) / 2,
                profile = mean_,
                cov = cov
            )
        else:

            return format_outputs.Namespace(
                mids = (bins_[1:]+bins_[:-1]) / 2,
                profile = mean_,
            )
        
    def velocity_dispersion(self, bins, range):

        dist = np.concatenate(self._counts.dist)
        prop = np.concatenate(self._counts.velocity)

        # range_ = _stacked_range(x=max_range, min_=np.min(dist), max_=np.max(dist))

        stacked_output = void_stacking.stack_voids_by_dist(
            concatenated_dist=dist,
            concatenated_property=prop,
            bins_=bins,
            range=range
            )
        
        bins_ = stacked_output.bins

        std_ = np.array(list(map(np.std, stacked_output.properties)))


        return format_outputs.Namespace(
            mids = (bins_[1:]+bins_[:-1]) / 2,
            sigma = std_,
        )



def _stacked_range(x:float, min_:float, max_:float):
    if (x>=0) and (x<=1):
        return [min_, min_ + (max_- min_)*x]
    if x>1:
        return [min_, max_ + (max_-min_)*x]




def _dispersion(vel_matrix, n_tracers_matrix):
    mean = np.sum(vel_matrix, axis=0) / np.sum(n_tracers_matrix, axis=0)
    

    std = np.sqrt(np.sum((vel_matrix - mean)**2, axis=0) / (np.sum(n_tracers_matrix, axis=0) -1))

    return std

def _radial_velocity(counts, v_mean):
    n_voids = len(counts.dist)
    xyz = [counts.xyz[id] /counts.dist[id][:, None] for id in np.arange(n_voids)]
    vel = [counts.velocity[id] -  v_mean[id] for id in np.arange(n_voids)]
    rho_vel = [np.einsum("ij,ij->i", v_, r_) for v_,r_ in zip(vel, xyz)]
    return rho_vel

def _velocity_profile(counts, bins_, r_v, range):

    dist = counts.dist
    rho_vel = counts.rho_vel

    bins = np.array(
        [
        np.histogram(d_, bins=bins_,
        range=[range[0]*r_ , range[1]*r_])[1] for d_, r_ in zip(dist, r_v)]
        )



    digi_idx = [np.digitize(d_, b_) - 1 for d_,b_ in zip(dist, bins)]

    available_indexes = np.arange(bins.shape[1] - 1)
    profile_sum = []
    n_tracers = []
    std = []
    for v_, id_ in zip(rho_vel, digi_idx):
        n_tracers.append(np.bincount(id_[id_ <= available_indexes[-1]]))
        profile_sum.append([np.sum(v_[id_==id]) for id in available_indexes])
        std.append([np.std(v_[id_==id]) for id in available_indexes])


    mids = np.array((bins[:,1:] + bins[:, :-1])/2)

    profile_sum = np.array(profile_sum)
    n_tracers = np.array(n_tracers)

    return np.nan_to_num(profile_sum, nan=0), mids, bins, n_tracers, std