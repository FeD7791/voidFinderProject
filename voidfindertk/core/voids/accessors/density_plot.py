#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.


# =============================================================================
# DOCS
# =============================================================================


"""Plotting utilities for void density profiles."""


# =============================================================================
# IMPORTS
# =============================================================================
import re

import attr

import matplotlib.pyplot as plt

import numpy as np

import seaborn as sns

from ....utils import accabc, plot_utils


@attr.define(auto_attribs=True, slots=False)
class VoidsDensityProfilePlotter(accabc.AccessorABC):
    """
    Plotting utilities for void density profiles.

    This class provides methods to visualize density contrast as a function
    of radius for cosmological void profiles. It supports different types
    of density profiles including differential, cumulative, and stacked
    profiles.

    Parameters
    ----------
    _vdensprof : object
        Void density profile object containing the profile data and
        calculations.
    _default_kind : str, optional
        Default profile kind, by default "void_density_profile"

    Attributes
    ----------
    _vdensprof : object
        Void density profile data object
    _default_kind : str
        Default profile type identifier

    Methods
    -------
    diff_profile(idx, bins, range, ax=None, **plot_kws)
        Plot differential density profile.
    cum_profile(idx, bins, range, ax=None, **plot_kws)
        Plot cumulative density profile.
    stacked_profile(bins, range, n_batches, ax=None, **plot_kws)
        Plot stacked density profile with error bars.

    Examples
    --------
    >>> # Assuming vdensprof is a void density profile object
    >>> plotter = VoidsDensityProfilePlotter(vdensprof)
    >>>
    >>> # Plot differential profile for specific indices
    >>> ax = plotter.diff_profile(idx=[0, 1, 2], bins=20, range=(0, 10))
    >>>
    >>> # Plot stacked profile with batches
    >>> ax = plotter.stacked_profile(bins=15, range=(0, 8), n_batches=5)
    """

    _vdensprof: object
    _default_kind = "void_density_profile"

    @property
    def _xaxis(self):
        """
        Determine the x-axis label based on the profile type.

        Returns
        -------
        str
            X-axis label string. Returns "$R[Mpc h^{-1}]$" for FixedScale
            profiles or "$R_{v}$" for ScaledRadius profiles.
        """
        fixedscale_pattern = re.compile(r"FixedScale", re.IGNORECASE)
        scaledradius_pattern = re.compile(r"ScaledRadius", re.IGNORECASE)

        if fixedscale_pattern.search(self._vdensprof.__class__.__name__):
            return r"$R[Mpc h^{-1}]$"
        if scaledradius_pattern.search(self._vdensprof.__class__.__name__):
            return r"$R_{v}$"

    def diff_profile(self, idx, bins, range, ax=None, **plot_kws):
        """
        Plot differential density profile.

        Visualizes the differential density contrast (ρ/ρ̄ - 1) as a function
        of radius for specified void indices.

        Parameters
        ----------
        idx : int or array-like
            Void index or indices to plot. Can be a single integer or list of
            integers.
        bins : int
            Number of radial bins for the profile.
        range : tuple
            Radial range (min, max) for the profile calculation.
        ax : matplotlib.axes.Axes, optional
            Axes object to plot on. If None, uses current axes.
        **plot_kws : dict
            Additional keyword arguments passed to seaborn.lineplot.

        Returns
        -------
        matplotlib.axes.Axes
            The axes object with the plot.

        Examples
        --------
        >>> plotter.diff_profile(idx=0, bins=20, range=(0, 10))
        >>> plotter.diff_profile(idx=[0, 1, 2], bins=15, range=(0, 8),
        ...                      color='red', linestyle='--')
        """
        ax = plt.gca() if ax is None else ax

        out = self._vdensprof.diff_profile(bins=bins, range=range)
        radius_ = (
            out.radius * np.ones(len(out.profile))
            if len(out.radius) == 1
            else out.radius
        )

        idx_ = plot_utils.idx(idx=idx)
        for id in idx_:
            sns.lineplot(x=radius_[id], y=out.profile[id], ax=ax, **plot_kws)

        ax.set_title("Density profile")
        ax.set_xlabel(self._xaxis)
        ax.set_ylabel(r"$\frac{\rho}{\overline{\rho}} - 1$")
        ax.grid(True)

        return ax

    def cum_profile(self, idx, bins, range, ax=None, **plot_kws):
        """
        Plot cumulative density profile.

        Visualizes the cumulative density contrast (ρ/ρ̄ - 1) as a function
        of radius for specified void indices.

        Parameters
        ----------
        idx : int or array-like
            Void index or indices to plot. Can be a single integer or list of
            integers.
        bins : int
            Number of radial bins for the profile.
        range : tuple
            Radial range (min, max) for the profile calculation.
        ax : matplotlib.axes.Axes, optional
            Axes object to plot on. If None, uses current axes.
        **plot_kws : dict
            Additional keyword arguments passed to seaborn.lineplot.

        Returns
        -------
        matplotlib.axes.Axes
            The axes object with the plot.

        Examples
        --------
        >>> plotter.cum_profile(idx=0, bins=20, range=(0, 10))
        >>> plotter.cum_profile(idx=[0, 1, 2], bins=15, range=(0, 8),
        ...                     linewidth=2, alpha=0.8)
        """
        ax = plt.gca() if ax is None else ax

        out = self._vdensprof.cum_profile(bins=bins, range=range)
        radius_ = (
            out.radius * np.ones(len(out.profile))
            if len(out.radius) == 1
            else out.radius
        )

        idx_ = plot_utils.idx(idx=idx)

        for id in idx_:
            sns.lineplot(x=radius_[id], y=out.profile[id], ax=ax, **plot_kws)

        ax.set_title("Density profile")
        ax.set_xlabel(self._xaxis)
        ax.set_ylabel(r"$\frac{\rho}{\overline{\rho}} - 1$")
        ax.grid(True)

        return ax

    def stacked_profile(self, bins, range, n_batches, ax=None, **plot_kws):
        """
        Plot stacked density profile with error bars.

        Computes and visualizes the stacked density profile across multiple
        batches with covariance-based error estimates.

        Parameters
        ----------
        bins : int
            Number of radial bins for the profile.
        range : tuple
            Radial range (min, max) for the profile calculation.
        n_batches : int
            Number of batches for stacking and covariance calculation.
        ax : matplotlib.axes.Axes, optional
            Axes object to plot on. If None, uses current axes.
        **plot_kws : dict
            Additional keyword arguments passed to matplotlib.errorbar.
            Default marker is set to 'o' if not specified.

        Returns
        -------
        matplotlib.axes.Axes
            The axes object with the plot.

        Examples
        --------
        >>> plotter.stacked_profile(bins=20, range=(0, 10), n_batches=5)
        >>> plotter.stacked_profile(bins=15, range=(0, 8), n_batches=10,
        ...                         marker='s', capsize=3, color='blue')
        """
        ax = plt.gca() if ax is None else ax

        # Defaul Values
        plot_kws.setdefault("marker", "o")

        # Get values
        out = self._vdensprof.stacked_profile(
            bins=bins, range=range, n_batches=n_batches
        )

        # sns.lineplot(x=out.radius, y=out.profile, ax=ax, **plot_kws)
        ax.errorbar(
            x=out.radius,
            y=out.profile,
            yerr=np.sqrt(np.diag(out.cov)),
            **plot_kws,
        )
        ax.legend()

        ax.set_title("Density profile")

        # Set x-axis labels
        ax.set_xlabel(self._xaxis)
        ax.set_ylabel(r"$\frac{\rho}{\overline{\rho}} - 1$")

        ax.grid(True)

        return ax
