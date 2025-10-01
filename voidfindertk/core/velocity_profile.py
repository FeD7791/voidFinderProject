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

import itertools

import attrs

import numpy as np


from .velocity_profile_abc import VelocityProfile
from . import void_stacking
from ..utils import format_outputs, statistics, validators


# =============================================================================
# FUNCTIONS
# =============================================================================


def interface(counts, v_xyz, radius, range, profile_type):
    if range is None:
        v_mean = np.zeros(len(radius))
    else:
        validators.is_iterable(obj=range, length=2)
        v_mean = _mean_velocity(
            v_xyz=v_xyz,
            dist=counts.dist,
            range=range,
            radius=radius,
            index=counts.index,
        )

    counts = counts._counts.copy()

    counts.velocity = [v_xyz[id] for id in counts.index]

    rho_vel = _radial_velocity(counts=counts, v_mean=v_mean)

    counts.rho_vel = rho_vel

    if profile_type == "fixed_scale":
        return VelocityProfileFixedScale(
            counts=counts, radius=radius, v_mean=v_mean
        )
    if profile_type == "scaled_radius":
        return VelocityProfileScaledRadius(
            counts=counts, radius=radius, v_mean=v_mean
        )


def _mean_velocity(v_xyz, dist, range, radius, index):
    range_ = np.array([[range[0] * rv, range[1] * rv] for rv in radius])
    v_mean = [
        np.mean(
            v_xyz[idx][np.where((d_ > ran[0]) & (d_ <= ran[1]))[0]], axis=0
        )
        for d_, ran, idx in zip(dist, range_, index)
    ]
    return np.array(v_mean)


@attrs.define
class VelocityProfileScaledRadius(VelocityProfile):
    def __repr__(self):
        return super().__repr__()

    def differential_profile(self, bins, range=[0, 1]):
        # TODO : FIX RuntimeWarning: invalid value encountered in scalar divide
        profile_, mids_, bins_, n_tracers_, std_ = _velocity_profile(
            counts=self._counts, bins_=bins, r_v=self._radius, range=range
        )

        n_tracers_[n_tracers_ == 0] = 1  # Avoid dividing by 0

        return format_outputs.Namespace(
            radius=mids_ / self._radius[:, None][0],
            profile=profile_ / n_tracers_,
            bins=bins_,
            std=std_,
        )

    def cummulative_profile(self, bins, range=[0, 1]):

        profile_, mids_, bins_, n_tracers_, _ = _velocity_profile(
            counts=self._counts, bins_=bins, r_v=self._radius, range=range
        )  # TODO : SOLVE THE APPROPIATE WAY TO PROVIDE ERROR HERE

        profile_ = np.cumsum(profile_, axis=1)

        n_tracers_ = np.cumsum(n_tracers_, axis=1)
        n_tracers_[n_tracers_ == 0] = 1

        return format_outputs.Namespace(
            radius=mids_ / self._radius[:, None],
            profile=profile_ / n_tracers_,
            bins=bins_,
        )

    def stacked_profile(self, bins, n_batches, range=[0, 1]):

        profile_, mids_, _, n_tracers_, _ = _velocity_profile(
            counts=self._counts, bins_=bins, r_v=self._radius, range=range
        )
        n_ = n_tracers_
        n_[n_ == 0] = 1
        cov = statistics.simple_1d_jackknife(
            matrix=profile_ / n_, n_batches=n_batches, estimator=np.mean
        )

        profile_ = np.sum(profile_, axis=0)
        n_tracers_ = np.sum(n_tracers_, axis=0)
        n_tracers_[n_tracers_ == 0] = 1

        return format_outputs.Namespace(
            radius=(mids_ / self._radius[:, None])[0],
            profile=profile_ / n_tracers_,
            cov=cov,
        )

    def velocity_dispersion(self, bins, range=[0, 1]):
        # TERMINADO
        bins_, range_, mids = void_stacking.scaled_radius_bins(
            bins=bins, range=range, radius=self._radius
        )

        rho_vel, n_tracers = void_stacking.property_profile_based_on_dist(
            dist=self._counts.dist,
            prop=self._counts.rho_vel,
            bins=bins_,
            profile_type="scaled_radius",
        )

        concat_rho_vel = void_stacking.concatenate_props(
            properties_dict=rho_vel, n_bins=len(bins_[0])
        )

        disp = np.array([np.std(rho_v) for rho_v in concat_rho_vel])
        disp = disp

        return format_outputs.Namespace(
            radius=(mids / self._radius[:, None])[0],
            disp=disp,
        )


@attrs.define
class VelocityProfileFixedScale(VelocityProfile):
    def __repr__(self):
        return super().__repr__()

    def differential_profile(self, bins, range=None):
        if range is None:
            range = _range(dist=self._counts.dist)

        velocities, bins_ = _velocity_profile_fixed_scale(
            counts=self._counts, bins=bins, range=range
        )

        mean_velocities_matrix = []
        std_matrix = []
        for key, value in velocities.items():
            # value is a list of lists of velocity values
            mean_velocities_matrix.append(list(map(np.mean, value)))
            std_matrix.append(list(map(np.std, value)))

        mean_velocities_matrix = np.nan_to_num(
            np.array(mean_velocities_matrix), nan=0
        )
        std_matrix = np.nan_to_num(np.array(std_matrix), nan=0)

        return format_outputs.Namespace(
            radius=_mids(bins=bins_),
            profile=mean_velocities_matrix,
            std=std_matrix,
            bins=bins_,
        )

    def cummulative_profile(self, bins, range=None):
        if range is None:
            range = _range(dist=self._counts.dist)

        velocities, bins_ = _velocity_profile_fixed_scale(
            counts=self._counts, bins=bins, range=range
        )
        sum_velocities_matrix = []
        n_tracers_matrix = []
        for key, value in velocities.items():
            sum_velocities_matrix.append(list(map(np.sum, value)))
            n_tracers_matrix.append(list(map(len, value)))

        sum_velocities_matrix = np.nan_to_num(
            np.array(sum_velocities_matrix), nan=0
        )
        n_tracers_matrix = np.array(n_tracers_matrix)

        matrix_profile = sum_velocities_matrix / np.nan_to_num(
            np.sum(n_tracers_matrix, axis=1)[:, None], nan=1
        )
        profile = np.cumsum(matrix_profile, axis=1)

        # TODO: ERROR FOR THIS

        return format_outputs.Namespace(
            radius=_mids(bins=bins_), profile=profile, bins=bins_
        )

    def stacked_profile(self, bins, range=None, n_batches=None):
        if range is None:
            range = _range(dist=self._counts.dist)

        velocities, bins_ = _velocity_profile_fixed_scale(
            counts=self._counts, bins=bins, range=range
        )

        sum_velocities_matrix = []
        n_tracers_matrix = []
        for key, value in velocities.items():
            # value is a list of lists of velocity values
            sum_velocities_matrix.append(list(map(np.sum, value)))
            n_tracers_matrix.append(list(map(len, value)))

        sum_velocities_matrix = np.nan_to_num(
            np.array(sum_velocities_matrix), nan=0
        )
        n_tracers_matrix = np.nan_to_num(np.array(n_tracers_matrix), nan=0)

        profile = np.sum(sum_velocities_matrix, axis=0)
        n_tracers = np.sum(n_tracers_matrix, axis=0)

        return format_outputs.Namespace(
            profile=profile / np.where(n_tracers == 0, 1, n_tracers),
            radius=(bins_[1:] + bins_[:-1]) / 2,
            bins=bins_,
            cov=self._stacked_profile_cov(
                bins=bins, range=range, n_batches=n_batches
            ),
        )

    def _stacked_profile_cov(self, bins, range, n_batches):
        if range is None:
            range = _range(dist=self._counts.dist)

        velocities, bins_ = _velocity_profile_fixed_scale(
            counts=self._counts, bins=bins, range=range
        )
        # Split radial velocities in batches of lists
        splits = statistics.split_list(
            lst=list(velocities.values()), n=n_batches
        )

        jackknife_sum_velocities = []

        for i in np.arange(n_batches):
            sum_ = []
            n_ = []
            # Merge sublists into a single list, so i have back a single list
            # with n_total_voids - n_voids_in_bacth[i]
            vel_ = list(
                itertools.chain.from_iterable(splits[:i] + splits[i + 1 :])
            )

            # Here we repeat the calculation for the stacked profile, we build
            # a matrix of summed values and another of n_tracers counts.
            # sum axis=0 each of them to have all velocities and tracers per
            # bin.
            for v_ in vel_:
                sum_.append(list(map(np.sum, v_)))
                n_.append(list(map(len, v_)))
            # For each batch, return an array of shape (n_bins,) where each bin
            # contains the mean velocity of all voids inside that bin

            # sum_ and n_ are matrices of n_voids - n_voids[i] x n_bins
            sum_ = np.sum(sum_, axis=0)
            n_ = np.sum(n_, axis=0)
            jackknife_sum_velocities.append(
                np.nan_to_num(sum_, nan=0) / np.where(n_ == 0, 1, n_)
            )

        # We compute the mean value obtained from removing a single batch.
        mean_velocities = np.mean(jackknife_sum_velocities, axis=0)

        # Then we compute the deviation from the mean:
        vel_jack = np.array(jackknife_sum_velocities) - mean_velocities

        cov = [np.outer(vel_, vel_) for vel_ in vel_jack]
        cov = ((n_batches - 1) / n_batches) * np.sum(cov, axis=0)

        return cov

    # def stacked_profile(self, bins, range=None, n_batches=None):

    #     if range is None:
    #         range = _range(dist=self._counts.dist)

    #     dist = np.concatenate(self._counts.dist)
    #     rho_vel = np.concatenate(self._counts.rho_vel)

    #     stacked_output = void_stacking.stack_voids_by_dist(
    #         concatenated_dist=dist,
    #         concatenated_property=rho_vel,
    #         bins=bins,
    #         range=range
    #         )

    #     bins_ = stacked_output.bins
    #     mean_ = np.array(list(map(np.mean, stacked_output.properties)))

    #     if n_batches is not None:
    #         cov = void_stacking.jackknife(
    #             dist=self._counts.dist,
    #             property=self._counts.velocity,
    #             bins_=bins_,
    #             n_batches=n_batches,
    #             range=range,
    #             estimator=np.mean
    #         )
    #         return format_outputs.Namespace(
    #             mids = (bins_[1:]+bins_[:-1]) / 2,
    #             profile = mean_,
    #             cov = cov
    #         )
    #     else:

    #         return format_outputs.Namespace(
    #             mids = (bins_[1:]+bins_[:-1]) / 2,
    #             profile = mean_,
    #         )

    def velocity_dispersion(self, bins, range=None):

        if range is None:
            range = _range(dist=self._counts.dist)

        dist = np.concatenate(self._counts.dist)
        prop = np.concatenate(self._counts.velocity)

        stacked_output = void_stacking.stack_voids_by_dist(
            concatenated_dist=dist,
            concatenated_property=prop,
            bins=bins,
            range=range,
        )

        bins_ = stacked_output.bins

        std_ = np.array(list(map(np.std, stacked_output.properties)))

        return format_outputs.Namespace(
            radius=(bins_[1:] + bins_[:-1]) / 2,
            disp=std_,
        )


def _range(dist):
    dist = np.concatenate(dist)
    return [np.min(dist), np.max(dist)]


def _mids(bins):
    return (bins[1:] + bins[:-1]) / 2


def _radial_velocity(counts, v_mean):
    """Removes the bulkflow from the tracer velocities for each void.

    Parameters
    ----------
        counts : object
            counts object with the dist, velocity attributes.
        v_mean : numpy.ndarray, shape=(n_voids,)

    """
    n_voids = len(counts.dist)

    rho_vel = []
    for id in np.arange(n_voids):
        xyz = counts.xyz[id] / counts.dist[id][:, None]
        vel = counts.velocity[id] - v_mean[id]
        rho_vel.append(np.einsum("ij,ij->i", vel, xyz))

    return rho_vel


def _velocity_profile(counts, bins_, r_v, range):

    # From counts get dist and rho vel.
    dist = counts.dist
    rho_vel = counts.rho_vel

    bins = np.array(
        [
            np.histogram(d_, bins=bins_, range=[range[0] * r_, range[1] * r_])[
                1
            ]
            for d_, r_ in zip(dist, r_v)
        ]
    )

    # Get indexes of tracers per void, for different bins.
    digi_idx = [np.digitize(d_, b_) - 1 for d_, b_ in zip(dist, bins)]

    available_indexes = np.arange(bins.shape[1] - 1)
    profile_sum = []
    n_tracers = []
    std = []
    for v_, id_ in zip(rho_vel, digi_idx):
        n_tracers.append(np.bincount(id_[id_ <= available_indexes[-1]]))
        profile_sum.append([np.sum(v_[id_ == id]) for id in available_indexes])
        std.append([np.std(v_[id_ == id]) for id in available_indexes])

    mids = np.array((bins[:, 1:] + bins[:, :-1]) / 2)

    profile_sum = np.array(profile_sum)
    n_tracers = np.array(n_tracers)
    return np.nan_to_num(profile_sum, nan=0), mids, bins, n_tracers, std


def _velocity_profile_fixed_scale(counts, bins, range):
    """Calculates the velocity profile for the fixed scale case.

    Parameters
    ----------
        counts : SimpleNameSpace obj
            Object with counts information, namely: idx, dist, rho_vel
        bins : int or numpy.ndarray, shape=(n_bins,)
            Bins used to calculate the profiles.
        range : list, tuple of 2 elements.
            Radial range used to compute the profile.

    Returns
    -------
        velocities : dict
            A dict where each key is a str(n) where n is an integer. Each n
            symbolyzes a particular void, and the values asociated with it are
            a list of array values of radial velocities of tracers in each bin,
            so the list has len(..) equal to the number of bins.
    """

    # Get the dist and rho_vel attributes, which are lists of lists of this
    # attributes
    # for each each tracer within a void and for each void.
    dist = counts.dist
    rho_vel = counts.rho_vel

    # Get bins, considering dist as distances of tracers of all merged voids.
    # This just means that the resulting bins are in a fixed scale
    bins_ = np.histogram(np.concatenate(dist), bins=bins, range=range)[1]

    # For each void, group the distances of tracers based on bins and get the
    # asociated distance.
    digi_idx = [np.digitize(d_, bins=bins_) - 1 for d_ in dist]

    available_index = np.arange(len(bins_))[:-1]

    velocities = {}
    counter = 0
    # The aim of this loop is to get all the radial velocities (in rho_vel)
    # whose
    # distance dist, is asociated with some defined bin. Meaning: we get the
    # radial velocities per void, that are asociated to some defined bin.
    for idx, rho_v in zip(digi_idx, rho_vel):
        velocities[str(counter)] = _get_velocities_single_void(
            idx=idx, rho_vel=rho_v, available_index=available_index
        )
        counter = counter + 1

    # As a result we will get a dict, where each key is an str int making ref
    # to a void. Each element of a key is a list of velocity values for each
    # bin and for each void.
    return velocities, bins_


def _get_velocities_single_void(idx, available_index, rho_vel):
    """Returns the velocities of all tracers within single void.

    Parameters
    ----------
        idx : np.array
            array of digitize indexes of all tracers within a void.
        available_index : np.array
            array of all the available indexes within a void.
        rho_vel : np.array
            array of radial velocity values for tracers within voids.
    Returns
    -------
        velocities : list.
            List of arrays of radial velocity values for each bin. So the lenght
            of the list it is equal to the number of radial bins.
    """

    velocities = [rho_vel[idx == i] for i in available_index]
    return velocities
