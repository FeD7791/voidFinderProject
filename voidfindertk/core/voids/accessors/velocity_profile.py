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

"""Velocity Profile implementations."""

# =============================================================================
# IMPORTS
# =============================================================================


import attrs

from numba import njit

import numpy as np


from ..counters import counter_tools
from .velocity_profile_abc import VelocityProfile
from ....utils import format_outputs, validators


# =============================================================================
# FUNCTIONS
# =============================================================================

def interface(counts, box, range, radius):
    """
    Create velocity profile instances.

    Creates the appropriate VelocityProfile implementation based on the
    specified profile type and calculates mean velocities for normalization.

    Parameters
    ----------
    counts : object
        Counts object containing distance and index information for tracers.
    box : voidfindertk.box.Box
        Box object with the tracer properties.
    range : list or tuple, optional
        Radial range [min, max] for mean velocity calculation. If None,
        zero mean velocity is assumed.


    Returns
    -------
    VelocityProfile
        Concrete VoidVelocityProfile instance.

    """
    # In this section the bulk velocity of the void is calculated and stored
    # in v_mean. For no Bulk v_mean is an array of zeros.
    if range is None:
        v_mean = np.zeros(len(radius))
    else:
        validators.is_iterable(obj=range, length=2)
        v_mean = counter_tools.mean_velocity(
            box=box, counts=counts, range=range, radius=radius
        )
    # Append to counts the velocity of each particle within the void.
    velocity=compute_velocity(
        v_xyz=box.v_xyz_, counts_index=counts.index, v_mean=v_mean
        )

    # Append to counts the distances of tracers from the void centers,
    # normalized to void radius as rv_dist.
    # Also append the radial velocity projection of the tracers within voids
    # as rho_vel
    counts_ = counts.copy(
        rv_dist=counter_tools.void_radius_dist(counts=counts_, radius=radius),
        rho_vel=counter_tools.radial_velocity(counts=counts_, velocity=velocity),
        velocity=velocity,
        deep=True,
    )

    return VoidVelocityProfile(
        counts=counts_
    )


def interface(counts, box, range):
    """
    Create velocity profile instances.

    Creates the appropriate VelocityProfile implementation based on the
    specified profile type and calculates mean velocities for normalization.

    Parameters
    ----------
    counts : object
        Counts object containing distance and index information for tracers.
    box : voidfindertk.box.Box
        Box object with the tracer properties.
    range : list or tuple, optional
        Radial range [min, max] for mean velocity calculation. If None,
        zero mean velocity is assumed.


    Returns
    -------
    VelocityProfile
        Concrete VoidVelocityProfile instance.

    """
    # In this section the bulk velocity of the void is calculated and stored
    # in v_mean. For no Bulk v_mean is an array of zeros.

    if range is None:
        v_mean = np.zeros(len(counts.radius))
    else:
        validators.is_iterable(obj=range, length=2)
        v_mean = counter_tools.mean_velocity(
            box=box, counts=counts, range=range
        )

    # Append to counts the velocity of each particle within the void.
    counts_ = counts.copy(
        velocity=compute_velocity(
        v_xyz=box.v_xyz_, counts_index=counts.index, v_mean=v_mean
        )
    )
    # Append to counts the distances of tracers from the void centers,
    # normalized to void radius as rv_dist.
    # Also append the radial velocity projection of the tracers within voids
    # as rho_vel

    counts_ = counts_.copy(
        rv_dist=counter_tools.void_radius_dist(counts=counts_),
        rho_vel=counter_tools.radial_velocity(counts=counts_),
        deep=False,
    )

    return VoidVelocityProfile(
        counts=counts_, radius=counts_.radius, v_mean=v_mean
    )


@attrs.define
class VoidVelocityProfile(VelocityProfile):
    # TODO: Build docstring for this object, also complete jackknife.
    def __repr__(self):
        """
        Return formatted string representation.

        Returns
        -------
        str
            Formatted representation of the velocity profile instance.
        """
        return super().__repr__()

    def differential_profile(self, bins, rv):

        profile_, n_tracers_, std_ = _compute_profiles(
            bins=bins, counts=self._counts, rv=rv
        )

        # Avoid dividing by 0
        n_tracers_[n_tracers_ == 0] = 1

        return format_outputs.Namespace(
            radius=(bins[1:] + bins[:-1]) / 2,
            profile=profile_ / n_tracers_,
            std=std_,
        )

    def stacked_profile(self, bins, rv, n_batches=100):

        profile_, n_tracers_, _ = _compute_profiles(
            bins=bins, counts=self._counts, rv=rv
        )

        profile_ = np.sum(profile_, axis=0)
        n_tracers_ = np.sum(n_tracers_, axis=0)
        n_tracers_[n_tracers_ == 0] = 1

        # cov_ = statistics.simple_1d_jackknife(
        #     matrix=profile_ / n_tracers_, n_batches=n_batches, estimator=np.mean
        # )

        return format_outputs.Namespace(
            radius=(bins[1:] + bins[:-1]) / 2,
            profile=profile_ / n_tracers_,
            cov=0,
        )

    def velocity_dispersion(self, bins, radial=False, rv=False):

        if rv:
            dist = np.concatenate(self._counts.rv_dist)
        else:
            dist = np.concatenate(self._counts.dist)

        if radial:
            prop = np.concatenate(self._counts.rho_vel)
        else:
            prop = np.concatenate(self._counts.velocity)

        stacked_output = _stack_voids_by_dist(
            concatenated_dist=dist,
            concatenated_property=prop,
            bins_=bins,
        )

        bins_ = stacked_output.bins

        std_values = []
        for i in [0, 1, 2]:
            props = [p_.T[i] for p_ in stacked_output.properties]
            std_values.append(np.array(list(map(np.nanstd, props))))

        std_values.append(
            np.array(list(map(np.nanstd, stacked_output.properties)))
        )

        return format_outputs.Namespace(
            radius=(bins_[1:] + bins_[:-1]) / 2,
            disp_x=std_values[0],
            disp_y=std_values[1],
            disp_z=std_values[2],
            disp_mean=std_values[3],
        )

    def cummulative_profile(self):
        print("Not implemented")


# =============================================================================
# UTILS
# =============================================================================

@njit
def compute_velocity(v_xyz, counts_index, v_mean):
    result = []
    for i, idx in enumerate(counts_index):
        diff = v_xyz[idx] - v_mean[i]
        result.append(diff)
    return result


def _velocity_profile(dist, rho_vel, bins):

    bins_ = len(bins)
    # Get indexes of tracers per void, for different bins.
    digi_idx = [np.digitize(d_, bins) - 1 for d_ in dist]

    available_indexes = np.arange(bins_ - 1)
    profile_sum = []
    n_tracers = []
    std = []

    for v_, id_ in zip(rho_vel, digi_idx):
        n_tracers.append(
            np.bincount(
                id_, minlength=bins_ if isinstance(bins_, int) else len(bins_)
            )[:-1]
        )
        profile_sum.append([np.sum(v_[id_ == id]) for id in available_indexes])
        std.append([np.std(v_[id_ == id]) for id in available_indexes])

    profile_sum = np.array(profile_sum)
    n_tracers = np.array(n_tracers)
    return np.nan_to_num(profile_sum, nan=0), n_tracers, std


def _compute_profiles(bins, counts, rv):
    if rv:
        profile_, n_tracers_, std_ = _velocity_profile(
            dist=counts.rv_dist, rho_vel=counts.rho_vel, bins=bins
        )

    else:
        profile_, n_tracers_, std_ = _velocity_profile(
            dist=counts.dist, rho_vel=counts.rho_vel, bins=bins
        )
    return profile_, n_tracers_, std_


def _stack_voids_by_dist(*, concatenated_dist, concatenated_property, bins_):

    rbin = np.arange(len(bins_))

    digitize_index = np.digitize(concatenated_dist, bins=bins_) - 1

    props_per_bin = []
    for i in rbin[:-1]:
        props_per_bin.append(concatenated_property[digitize_index == i])
    return format_outputs.Namespace(bins=bins_, properties=props_per_bin)
