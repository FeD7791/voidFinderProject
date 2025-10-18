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

import itertools

import attr

import numpy as np

from . import density_profile_abc
from ....utils import format_outputs, statistics

# =============================================================================
# FUNCTIONS
# =============================================================================


def interface(counts, box, radius, profile_type):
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
    dist = counts.dist
    rho_mean = box.rho_med_

    if profile_type == "fixed_scale":
        return DensityProfileFixedScale(
            dist=dist, rho_mean=rho_mean, radius=radius
        )
    if profile_type == "scaled_radius":
        return DensityProfileScaledRadius(
            dist=dist, rho_mean=rho_mean, radius=radius
        )


@attr.define(repr=False)
class DensityProfileFixedScale(density_profile_abc.VoidsDensityProfile):
    """
    Density profile with fixed radial bins.

    Implements differential, cumulative, and stacked profiles using fixed
    physical distance bins.
    """

    def diff_profile(self, bins, range=None):  # noqa: A002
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
        if range is None:
            range = _range_fixed_scale(dist=self._dist)

        n_tracers_matrix = []
        for d_ in self._dist:
            n_tracers, bins_ = np.histogram(d_, bins=bins, range=range)
            n_tracers_matrix.append(n_tracers)

        rho = np.array(n_tracers_matrix) / _volume_1d(bins=bins_)

        return format_outputs.Namespace(
            radius=_mids(bins=bins_), profile=rho / self._rho_mean - 1
        )

    def cum_profile(self, bins, range):  # noqa: A002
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
        if range is None:
            range = _range_fixed_scale(dist=self._dist)

        n_tracers_matrix = []
        for d_ in self._dist:
            n_tracers, bins_ = np.histogram(d_, bins=bins, range=range)
            n_tracers_matrix.append(n_tracers)

        n_tracers_matrix = np.array(n_tracers_matrix)
        profile = np.cumsum(n_tracers_matrix, axis=1) / np.cumsum(
            _volume_1d(bins=bins_)
        )

        return format_outputs.Namespace(
            radius=_mids(bins=bins_), profile=profile / self._rho_mean - 1
        )

    def stacked_profile(self, bins, range, n_batches):
        """
        Compute the stacked density profile across multiple voids.

        Parameters
        ----------
        bins : int
            Number of radial bins.
        range : list or None
            Minimum and maximum distances for histogramming. If None, the
            range is computed from the tracer distances.
        n_batches : int
            Number of jackknife batches for covariance estimation.

        Returns
        -------
        format_outputs.Namespace
            Object containing:
                - `radius`: bin midpoints,
                - `profile`: stacked density profile,
                - `std`: standard deviation per bin,
                - `cov`: covariance matrix from jackknife resampling.
        """
        if range is None:
            range = _range_fixed_scale(dist=self._dist)

        n_tracers_matrix = []
        for d_ in self._dist:
            n_tracers, bins_ = np.histogram(d_, bins=bins, range=range)
            n_tracers_matrix.append(n_tracers)

        cov = self._stacked_profile_cov(
            n_tracers_matrix=n_tracers_matrix,
            volume_bin=_volume_1d(bins=bins_),
            n_batches=n_batches,
        )

        n_tracers_matrix = np.array(n_tracers_matrix)
        n_tracers_per_bin = np.mean(n_tracers_matrix, axis=0)
        rho = n_tracers_per_bin / _volume_1d(bins=bins_)

        return format_outputs.Namespace(
            radius=_mids(bins=bins_),
            profile=rho / self._rho_mean - 1,
            std=np.std(n_tracers_matrix / _volume_1d(bins=bins_) - 1, axis=0),
            cov=cov,
        )

    def _stacked_profile_cov(
        self, *, n_tracers_matrix: list, volume_bin, n_batches
    ):
        splits = statistics.split_list(lst=n_tracers_matrix, n=n_batches)
        rho = []
        for i in np.arange(n_batches):
            sum_ = np.mean(
                list(
                    itertools.chain.from_iterable(splits[:i] + splits[i + 1 :])
                ),
                axis=0,
            )
            rho.append((sum_ / volume_bin) - 1)  # da lo mismo rho -1 que rho

        rho = np.array(rho)
        rho_mean = np.mean(rho, axis=0)

        rho_minus_rho_mean = rho - rho_mean

        cov = [
            np.outer(rho_m_mean, rho_m_mean)
            for rho_m_mean in rho_minus_rho_mean
        ]
        cov = ((n_batches - 1) / n_batches) * np.sum(cov, axis=0)

        return cov


@attr.define(repr=False)
class DensityProfileScaledRadius(density_profile_abc.VoidsDensityProfile):
    # TODO: Add plot accesor and repr
    """
    Density profile scaled to the void radius.

    Implements differential, cumulative, and stacked profiles using bins
    normalized by the individual void radius.
    """

    def diff_profile(self, bins, range=None):
        """
        Compute the differential density profile scaled by void radius.

        Parameters
        ----------
        bins : int
            Number of radial bins.
        range : list or None
            Minimum and maximum distances normalized by radius.

        Returns
        -------
        format_outputs.Namespace
            Object containing `radius` (normalized midpoints) and `profile`.
        """
        # Set the range
        range_ = _range(range=range, radius=self._radius)  # noqa: A002

        n_tracers_matrix, bins_ = _histogram_1d(
            dist=self._dist, bins=bins, range=range_
        )

        volumes_per_bin = _volumes_from_bins(bins=bins_)

        rho = n_tracers_matrix / volumes_per_bin

        return format_outputs.Namespace(
            radius=(_mids(bins=bins_) / self.radius[:, None])[0],
            profile=rho / self._rho_mean - 1,
        )

    def cum_profile(self, bins, range=None):
        """
        Compute the cumulative density profile scaled by void radius.

        Parameters
        ----------
        bins : int
            Number of radial bins.
        range : list or None
            Minimum and maximum distances normalized by radius.

        Returns
        -------
        format_outputs.Namespace
            Object containing `radius` (normalized midpoints) and `profile`.
        """
        # Set the range
        range_ = _range(range=range, radius=self._radius)

        n_tracers_matrix, bins_ = _histogram_1d(
            dist=self._dist, bins=bins, range=range_
        )

        n_tracers_matrix = np.cumsum(n_tracers_matrix, axis=1)

        volumes_per_bin = _volumes_from_bins(bins=bins_)

        rho = n_tracers_matrix / volumes_per_bin

        return format_outputs.Namespace(
            radius=_mids(bins=bins_) / self.radius[:, None],
            profile=rho / self._rho_mean - 1,
        )

    def stacked_profile(self, bins, n_batches, range=None):
        """
        Compute the stacked density profile scaled by void radius.

        Parameters
        ----------
        bins : int
            Number of radial bins.
        n_batches : int
            Number of jackknife batches for covariance estimation.
        range : list or None
            Minimum and maximum distances normalized by radius.

        Returns
        -------
        format_outputs.Namespace
            Object containing `radius`, stacked `profile`, `std`, and `cov`.
        """
        # Set the range
        range_ = _range(range=range, radius=self._radius)

        n_tracers_matrix, bins_ = _histogram_1d(
            dist=self._dist, bins=bins, range=range_
        )

        volumes_per_bin = _volumes_from_bins(bins=bins_)

        rho = n_tracers_matrix / volumes_per_bin
        return format_outputs.Namespace(
            radius=(_mids(bins=bins_) / self.radius[:, None])[0],
            profile=np.average(rho / self._rho_mean - 1, axis=0),
            std=np.std(rho, axis=0),
            cov=statistics.simple_1d_jackknife(
                matrix=rho, n_batches=n_batches, estimator=np.mean
            ),
        )


def _diff_profile(*, dist: list, bins: int, range):  # noqa: A002
    """
    Compute differential density profile from distances and bins.

    Parameters
    ----------
    dist : list
        List of arrays of distances per void.
    bins : int
        Number of bins.
    range : array-like
        Histogram range.

    Returns
    -------
    tuple
        - densities : numpy.ndarray, shape (n_voids, n_bins)
        - bins : numpy.ndarray, shape (n_bins+1,)
    """
    n_tracers_matrix, bins_ = _histogram_1d(dist=dist, bins=bins, range=range)
    volumes = _volumes_from_bins(bins=bins_)

    return n_tracers_matrix / volumes, bins_


def _cum_profile(*, dist: list, bins: int, range):  # noqa: A002
    """
    Compute cumulative density profile from distances and bins.

    Parameters
    ----------
    dist : list
        List of arrays of distances per void.
    bins : int
        Number of bins.
    range : array-like
        Histogram range.

    Returns
    -------
    tuple
        - cumulative densities : numpy.ndarray, shape (n_voids, n_bins)
        - bins : numpy.ndarray, shape (n_bins+1,)
    """
    n_tracers_matrix, bins_ = _histogram_1d(dist=dist, bins=bins, range=range)
    volumes = _volumes_from_bins(bins=bins_)
    cum_n_tracers_matrix = np.cumsum(n_tracers_matrix, axis=1)

    return cum_n_tracers_matrix / volumes, bins_


def _stacked_profile(*, dist: list, bins: int, range):  # noqa: A002

    n_tracers_matrix, bins_ = _histogram_1d(dist=dist, bins=bins, range=range)
    volumes = _volumes_from_bins(bins=bins_)

    densities = n_tracers_matrix / volumes

    # cov = statistics.jackknife_1d(
    #     matrix=n_tracers_matrix,
    #     n_batches=n_batches,
    #     estimator=statistics.estimator_wrapper(estimator=np.mean, axis=0)
    #     )
    return densities, bins_


def _range_fixed_scale(*, dist):
    dist_ = np.concatenate(dist)
    return [np.min(dist_), np.max(dist_)]


def _histogram_1d(*, dist, bins, range):  # noqa: A002
    """Perform np.histogram per void."""
    n_tracers = []
    bins_ = []

    for d_, r_ in zip(dist, range):
        counts, bin_ = np.histogram(d_, bins=bins, range=r_)
        n_tracers.append(counts)
        bins_.append(bin_)
    # Transform to matrix of shape: n_tracers.shape = (n_voids, n_bins)
    n_tracers = np.array(n_tracers)
    bins_ = np.array(bins_)

    return n_tracers, bins_


def _volume_1d(*, bins):
    dr = bins[1:] ** 3 - bins[:-1] ** 3
    volumes = (4 / 3) * np.pi * dr
    return volumes


def _volumes_from_bins(*, bins: np.ndarray):
    """Map bins to spherical volume.

    Parameters
    ----------
        bins : numpy.ndarray
            2D array of bins for each void.
    Returns
    -------
        volumes : numpy.ndarray
            2D array of spherical volumes per bin for each void.
    """
    dr = bins[:, 1:] ** 3 - bins[:, :-1] ** 3

    volumes = (4 / 3) * np.pi * dr
    return volumes


def _mids(*, bins: np.ndarray):
    if len(bins.shape) == 2:
        return (bins[:, 1:] + bins[:, :-1]) / 2
    if len(bins.shape) == 1:
        return (bins[1:] + bins[:-1]) / 2


def _rho(*, rho: np.ndarray, rho_mean: float):
    return rho / rho_mean - 1


def _range(*, range, radius):  # noqa: A002
    if range is not None:
        min_ = range[0] * radius
        max_ = range[1] * radius
        range = np.column_stack((min_, max_))
    else:
        range = len(radius) * [None]
    return range
