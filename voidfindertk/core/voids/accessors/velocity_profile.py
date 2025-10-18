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

import itertools

import attrs

import numpy as np


from . import void_stacking
from .velocity_profile_abc import VelocityProfile
from ....utils import format_outputs, statistics, validators


# =============================================================================
# FUNCTIONS
# =============================================================================


def interface(counts, v_xyz, radius, range, profile_type):
    """
    Create velocity profile instances.

    Creates the appropriate VelocityProfile implementation based on the
    specified profile type and calculates mean velocities for normalization.

    Parameters
    ----------
    counts : object
        Counts object containing distance and index information for tracers.
    v_xyz : array-like
        3D velocity vectors for all tracers.
    radius : array-like
        Void radii for scaled radius profiles or fixed scale values.
    range : list or tuple, optional
        Radial range [min, max] for mean velocity calculation. If None,
        zero mean velocity is assumed.
    profile_type : str
        Type of velocity profile to create. Must be either:
        - "fixed_scale": For fixed physical scale analysis
        - "scaled_radius": For scale-dependent analysis normalized by void
        radius

    Returns
    -------
    VelocityProfile
        Concrete VelocityProfile instance of the specified type.

    Raises
    ------
    ValueError
        If profile_type is not recognized.

    Examples
    --------
    >>> # Create fixed scale velocity profile
    >>> profile = interface(
    ...     counts=counts_data,
    ...     v_xyz=velocity_data,
    ...     radius=void_radii,
    ...     range=[1.0, 2.0],
    ...     profile_type="fixed_scale"
    ... )
    >>>
    >>> # Create scaled radius profile
    >>> profile = interface(
    ...     counts=counts_data,
    ...     v_xyz=velocity_data,
    ...     radius=void_radii,
    ...     range=[0.5, 1.5],
    ...     profile_type="scaled_radius"
    ... )
    """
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

    counts_ = counts._counts.copy()

    velocity = [v_xyz[id] - v_ for id, v_ in zip(counts_.index, v_mean)]
    counts_.velocity = velocity

    rho_vel = _radial_velocity(counts=counts_)
    counts_.rho_vel = rho_vel

    if profile_type == "fixed_scale":
        return VelocityProfileFixedScale(
            counts=counts_, radius=radius, v_mean=v_mean
        )
    if profile_type == "scaled_radius":
        return VelocityProfileScaledRadius(
            counts=counts_, radius=radius, v_mean=v_mean
        )


def _mean_velocity(v_xyz, dist, range, radius, index):
    """
    Calculate mean velocity within specified radial ranges.

    Parameters
    ----------
    v_xyz : array-like
        3D velocity vectors.
    dist : list of arrays
        Distances for each void.
    range : list or tuple
        Radial range as multiples of void radius.
    radius : array-like
        Void radii.
    index : list of arrays
        Indices for each void's tracers.

    Returns
    -------
    numpy.ndarray
        Mean velocity vectors for each void within the specified range.
    """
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
    """
    Velocity profile implementation for scale-dependent analysis.

    This class implements velocity profile calculations where distances are
    normalized by the void radius R_v. This allows for universal profile
    comparisons across voids of different sizes.

    Parameters
    ----------
    counts : object
        Counts object with distance and velocity information.
    radius : array-like
        Void radii used for normalization.
    v_mean : array-like
        Mean velocity vectors for normalization.

    Methods
    -------
    differential_profile(bins, range=[0, 1])
        Calculate differential velocity profile normalized by void radius.
    cummulative_profile(bins, range=[0, 1])
        Calculate cumulative velocity profile normalized by void radius.
    stacked_profile(bins, n_batches, range=[0, 1])
        Calculate stacked velocity profile with jackknife covariance.
    velocity_dispersion(bins, range=[0, 1])
        Calculate velocity dispersion profile normalized by void radius.

    Examples
    --------
    >>> profile = VelocityProfileScaledRadius(
    ...     counts=counts_data,
    ...     radius=void_radii,
    ...     v_mean=mean_velocities
    ... )
    >>>
    >>> # Calculate differential profile
    >>> diff_result = profile.differential_profile(bins=20, range=[0, 2])
    >>>
    >>> # Calculate stacked profile with error estimation
    >>> stacked_result = profile.stacked_profile(
    ...     bins=15, n_batches=10, range=[0, 1.5]
    ... )
    """

    def __repr__(self):
        """
        Return formatted string representation.

        Returns
        -------
        str
            Formatted representation of the velocity profile instance.
        """
        return super().__repr__()

    def differential_profile(self, bins, range=[0, 1]):
        """
        Calculate differential velocity profile normalized by void radius.

        Computes the local velocity v(r/R_v) as a function of scaled radius.

        Parameters
        ----------
        bins : int
            Number of radial bins.
        range : list, optional
            Radial range as multiples of void radius, by default [0, 1].

        Returns
        -------
        format_outputs.Namespace
            Object containing:
            - radius: Scaled radial values (r/R_v)
            - profile: Velocity profile values
            - bins: Bin edges
            - std: Standard deviation per bin

        Notes
        -----
        Handles division by zero by setting zero counts to 1.
        Normalizes distances by void radius for universal comparison.
        """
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
        """
        Calculate cumulative velocity profile normalized by void radius.

        Computes the integrated velocity profile within increasing scaled
        radii.

        Parameters
        ----------
        bins : int
            Number of radial bins.
        range : list, optional
            Radial range as multiples of void radius, by default [0, 1].

        Returns
        -------
        format_outputs.Namespace
            Object containing:
            - radius: Scaled radial values (r/R_v)
            - profile: Cumulative velocity profile values
            - bins: Bin edges

        Notes
        -----
        The cumulative profile represents the integrated velocity field
        within each radial bin. Error calculation is marked for future
        implementation.
        """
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
        """
        Calculate stacked velocity profile with jackknife covariance.

        Computes the average velocity profile across all voids with error
        estimation using jackknife resampling.

        Parameters
        ----------
        bins : int
            Number of radial bins.
        n_batches : int
            Number of jackknife batches for covariance estimation.
        range : list, optional
            Radial range as multiples of void radius, by default [0, 1].

        Returns
        -------
        format_outputs.Namespace
            Object containing:
            - radius: Scaled radial values (r/R_v)
            - profile: Stacked velocity profile values
            - cov: Covariance matrix from jackknife resampling

        Notes
        -----
        Uses simple 1D jackknife resampling for covariance estimation.
        Provides robust error estimates for the stacked profile.
        """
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

    def velocity_dispersion(self, bins, range=[0, 1], radial=False):
        """
        Calculate velocity dispersion profile normalized by void radius.

        Computes the standard deviation of radial velocities in scaled radial
        bins.

        Parameters
        ----------
        bins : int
            Number of radial bins.
        range : list, optional
            Radial range as multiples of void radius, by default [0, 1].

        Returns
        -------
        format_outputs.Namespace
            Object containing:
            - radius: Scaled radial values (r/R_v)
            - disp: Velocity dispersion values

        Notes
        -----
        Uses void_stacking utilities for efficient bin-based dispersion
        calculation. The dispersion is computed as the standard deviation
        of radial velocities in each bin.
        """
        bins_, range_, mids = void_stacking.scaled_radius_bins(
            bins=bins, range=range, radius=self._radius
        )

        if radial:
            vel = self._counts.rho_vel
        else:
            vel = self._counts.velocity

        velocity, n_tracers = void_stacking.property_profile_based_on_dist(
            dist=self._counts.dist,
            prop=vel,
            bins=bins_,
            profile_type="scaled_radius",
        )

        concat_velocity = void_stacking.concatenate_props(
            properties_dict=velocity, n_bins=len(bins_[0])
        )
        import ipdb

        ipdb.set_trace()
        disp = np.array([np.std(v_) for v_ in concat_velocity])

        return format_outputs.Namespace(
            radius=(mids / self._radius[:, None])[0],
            disp=disp,
        )


@attrs.define
class VelocityProfileFixedScale(VelocityProfile):
    """
    Velocity profile implementation for fixed physical scale analysis.

    This class implements velocity profile calculations using fixed physical
    distances (e.g., Mpc/h) rather than void-radius-scaled distances.

    Parameters
    ----------
    counts : object
        Counts object with distance and velocity information.
    radius : array-like
        Fixed scale values (not used for normalization in this implementation).
    v_mean : array-like
        Mean velocity vectors for normalization.

    Methods
    -------
    differential_profile(bins, range=None)
        Calculate differential velocity profile in fixed physical units.
    cummulative_profile(bins, range=None)
        Calculate cumulative velocity profile in fixed physical units.
    stacked_profile(bins, range=None, n_batches=None)
        Calculate stacked velocity profile with covariance estimation.
    velocity_dispersion(bins, range=None)
        Calculate velocity dispersion profile in fixed physical units.

    Examples
    --------
    >>> profile = VelocityProfileFixedScale(
    ...     counts=counts_data,
    ...     radius=fixed_scales,
    ...     v_mean=mean_velocities
    ... )
    >>>
    >>> # Calculate differential profile with automatic range detection
    >>> diff_result = profile.differential_profile(bins=20)
    >>>
    >>> # Calculate velocity dispersion
    >>> disp_result = profile.velocity_dispersion(bins=15, range=[0, 10])
    """

    def __repr__(self):
        """
        Return formatted string representation.

        Returns
        -------
        str
            Formatted representation of the velocity profile instance.
        """
        return super().__repr__()

    def differential_profile(self, bins, range=None):
        """
        Calculate differential velocity profile in fixed physical units.

        Computes the local velocity v(r) as a function of physical distance.

        Parameters
        ----------
        bins : int or array-like
            Number of bins or bin edges.
        range : list or tuple, optional
            Physical radial range [min, max]. If None, uses full data range.

        Returns
        -------
        format_outputs.Namespace
            Object containing:
            - radius: Radial bin centers
            - profile: Velocity profile matrix (voids × bins)
            - std: Standard deviation matrix
            - bins: Bin edges

        Notes
        -----
        Automatically determines range from data if not specified.
        Handles NaN values by converting them to zeros.
        """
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
        """
        Calculate cumulative velocity profile in fixed physical units.

        Computes the integrated velocity profile within increasing physical
        radii.

        Parameters
        ----------
        bins : int or array-like
            Number of bins or bin edges.
        range : list or tuple, optional
            Physical radial range [min, max]. If None, uses full data range.

        Returns
        -------
        format_outputs.Namespace
            Object containing:
            - radius: Radial bin centers
            - profile: Cumulative velocity profile
            - bins: Bin edges

        Notes
        -----
        Error calculation for cumulative profiles is marked for future
        implementation.
        """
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
        """
        Calculate stacked velocity profile with covariance estimation.

        Computes the average velocity profile across all voids with optional
        jackknife covariance estimation.

        Parameters
        ----------
        bins : int or array-like
            Number of bins or bin edges.
        range : list or tuple, optional
            Physical radial range [min, max]. If None, uses full data range.
        n_batches : int, optional
            Number of jackknife batches for covariance estimation.

        Returns
        -------
        format_outputs.Namespace
            Object containing:
            - profile: Stacked velocity profile
            - radius: Radial bin centers
            - bins: Bin edges
            - cov: Covariance matrix (if n_batches provided)

        Notes
        -----
        If n_batches is provided, computes covariance using jackknife
        resampling. Otherwise, returns profile without covariance.
        """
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
        """
        Calculate covariance matrix for stacked profile using jackknife.

        Parameters
        ----------
        bins : int or array-like
            Number of bins or bin edges.
        range : list or tuple
            Physical radial range [min, max].
        n_batches : int
            Number of jackknife batches.

        Returns
        -------
        numpy.ndarray
            Covariance matrix for the stacked profile.

        Notes
        -----
        Uses jackknife resampling by splitting voids into batches and
        recalculating the profile with each batch omitted.
        """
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

    def velocity_dispersion(self, bins, range=None, radial=False):
        """
        Calculate velocity dispersion profile in fixed physical units.

        Computes the standard deviation of radial velocities in physical
        radial bins.

        Parameters
        ----------
        bins : int or array-like
            Number of bins or bin edges.
        range : list or tuple, optional
            Physical radial range [min, max]. If None, uses full data range.

        Returns
        -------
        format_outputs.Namespace
            Object containing:
            - radius: Radial bin centers
            - disp: Velocity dispersion values

        Notes
        -----
        Uses void_stacking utilities for efficient bin-based dispersion
        calculation on concatenated data.
        """
        if range is None:
            range = _range(dist=self._counts.dist)

        dist = np.concatenate(self._counts.dist)

        if radial:
            prop = np.concatenate(self._counts.rho_vel)
        else:
            prop = np.concatenate(self._counts.velocity)

        stacked_output = void_stacking.stack_voids_by_dist(
            concatenated_dist=dist,
            concatenated_property=prop,
            bins=bins,
            range=range,
        )

        bins_ = stacked_output.bins

        std_values = []
        for i in [0, 1, 2]:
            props = [p_.T[i] for p_ in stacked_output.properties]
            std_values.append(np.array(list(map(np.std, props))))

        std_values.append(
            std_values.append(
                np.array(list(map(np.std, stacked_output.properties)))
            )
        )

        return format_outputs.Namespace(
            radius=(bins_[1:] + bins_[:-1]) / 2,
            disp_x=std_values[0],
            disp_y=std_values[1],
            disp_z=std_values[2],
            disp_mean=std_values[3],
        )


def _range(dist):
    dist = np.concatenate(dist)
    return [np.min(dist), np.max(dist)]


def _mids(bins):
    return (bins[1:] + bins[:-1]) / 2


def _radial_velocity(counts):
    """Remove the bulkflow from the tracer velocities for each void.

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
        vel = counts.velocity[id]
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
    """Calculate the velocity profile for the fixed scale case.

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
    """Return the velocities of all tracers within single void.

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
            List of arrays of radial velocity values for each bin. So the
            lenght of the list it is equal to the number of radial bins.
    """
    velocities = [rho_vel[idx == i] for i in available_index]
    return velocities
