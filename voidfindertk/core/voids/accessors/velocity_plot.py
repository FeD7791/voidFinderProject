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


"""Plotting utilities for void velocity profiles."""


# =============================================================================
# IMPORTS
# =============================================================================
import re

import attr

import matplotlib.pyplot as plt

import seaborn as sns

from ....utils import plot_utils


@attr.define(auto_attribs=True, slots=False)
class VelocityProfilePlotter:
    """
    Plotting utilities for void velocity profiles.

    This class provides methods to visualize velocity profiles and velocity
    dispersion around cosmological voids. It supports different types of
    velocity profiles including differential and stacked profiles.

    Parameters
    ----------
    _v_vdensprof : object
        Void velocity profile object containing the velocity data and
        calculations.
    _default_kind : str, optional
        Default profile kind, by default "void_velocity_profile"

    Attributes
    ----------
    _v_vdensprof : object
        Void velocity profile data object
    _default_kind : str
        Default profile type identifier

    Methods
    -------
    differential_profile(bins, idx, range=None, ax=None, **plot_kws)
        Plot differential velocity profile for specified void indices.
    stacked_profile(bins, range=None, n_batches=None, ax=None, **plot_kws)
        Plot stacked velocity profile averaged across multiple batches.
    velocity_dispersion(bins, ax=None, range=[0, 1], **plot_kws)
        Plot velocity dispersion profile normalized by global dispersion.

    Examples
    --------
    >>> # Assuming v_vdensprof is a void velocity profile object
    >>> plotter = VelocityProfilePlotter(v_vdensprof)
    >>>
    >>> # Plot differential velocity profile for specific indices
    >>> ax = plotter.differential_profile(bins=20, idx=[0, 1, 2])
    >>>
    >>> # Plot stacked velocity profile
    >>> plotter.stacked_profile(bins=15, range=(0, 8), n_batches=5)
    >>>
    >>> # Plot velocity dispersion profile
    >>> ax = plotter.velocity_dispersion(bins=20, range=[0, 2])
    """

    _v_vdensprof: object
    _default_kind = "void_velocity_profile"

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

        if fixedscale_pattern.search(self._v_vdensprof.__class__.__name__):
            return r"$R[Mpc h^{-1}]$"
        if scaledradius_pattern.search(self._v_vdensprof.__class__.__name__):
            return r"$R_{v}$"

    def differential_profile(self, bins, idx, range=None, ax=None, **plot_kws):
        """
        Plot differential velocity profile for specified void indices.

        Visualizes the radial velocity v(r) as a function of radius for
        individual void indices or multiple indices.

        Parameters
        ----------
        bins : int
            Number of radial bins for the velocity profile.
        idx : int or array-like
            Void index or indices to plot. Can be a single integer or list of
            integers.
        range : tuple, optional
            Radial range (min, max) for the profile calculation. If None, uses
            the default range from the profile object.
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
        >>> # Plot single void velocity profile
        >>> plotter.differential_profile(bins=20, idx=0)
        >>>
        >>> # Plot multiple voids with custom styling
        >>> plotter.differential_profile(bins=15, idx=[0, 1, 2],
        ...                             range=(0, 10), linewidth=2,
        ...                             linestyle='--')
        """
        ax = plt.gca() if ax is None else ax
        out = self._v_vdensprof.differential_profile(bins=bins, range=range)
        idx_ = plot_utils.idx(idx=idx)

        for id in idx_:
            sns.lineplot(
                x=out.radius[id], y=out.profile[id], ax=ax, **plot_kws
            )

        ax.set_title("Velocity profile")
        ax.set_xlabel(self._xaxis)
        ax.set_ylabel(r"$v(r)$")
        ax.grid(True)

        return ax

    def stacked_profile(
        self, bins, range=None, n_batches=None, ax=None, **plot_kws
    ):
        """
        Plot stacked velocity profile averaged across multiple batches.

        Computes and visualizes the stacked velocity profile, providing
        an averaged view of velocity patterns around voids.

        Parameters
        ----------
        bins : int
            Number of radial bins for the velocity profile.
        range : tuple, optional
            Radial range (min, max) for the profile calculation. If None, uses
            the default range from the profile object.
        n_batches : int, optional
            Number of batches for stacking. If None, uses default from profile
            object.
        ax : matplotlib.axes.Axes, optional
            Axes object to plot on. If None, uses current axes.
        **plot_kws : dict
            Additional keyword arguments passed to seaborn.lineplot.
            Default marker is set to 'o'.

        Returns
        -------
        matplotlib.axes.Axes
            The axes object with the plot.

        Examples
        --------
        >>> # Basic stacked profile
        >>> plotter.stacked_profile(bins=20, range=(0, 10), n_batches=5)
        >>>
        >>> # Customized stacked profile
        >>> plotter.stacked_profile(bins=15, n_batches=10,
        ...                        color='red', marker='s', linewidth=2)
        """
        out = self._v_vdensprof.stacked_profile(
            bins=bins, range=range, n_batches=n_batches
        )
        ax = plt.gca() if ax is None else ax
        sns.lineplot(
            x=out.radius, y=out.profile, ax=ax, marker="o", **plot_kws
        )
        ax.set_title("Velocity profile")
        ax.set_xlabel(self._xaxis)
        ax.set_ylabel(r"$v(r)$")
        ax.grid(True)

    def velocity_dispersion(
        self,
        bins,
        radial=False,
        axis_param="mean",
        ax=None,
        range=[0, 1],
        **plot_kws,
    ):
        """
        Plot velocity dispersion profile normalized by global dispersion.

        Visualizes the radial velocity dispersion σ‖(r) normalized by the
        global velocity dispersion σ‖ as a function of radius.

        Parameters
        ----------
        bins : int
            Number of radial bins for the dispersion profile.
        ax : matplotlib.axes.Axes, optional
            Axes object to plot on. If None, uses current axes.
        range : list or tuple, optional
            Radial range [min, max] for the dispersion calculation,
            by default [0, 1].
        **plot_kws : dict
            Additional keyword arguments passed to seaborn.lineplot.
            Default marker is set to 'o'.

        Returns
        -------
        matplotlib.axes.Axes
            The axes object with the plot.

        Examples
        --------
        >>> # Basic velocity dispersion profile
        >>> plotter.velocity_dispersion(bins=20)
        >>>
        >>> # Customized dispersion profile with extended range
        >>> plotter.velocity_dispersion(bins=25, range=[0, 2],
        ...                            color='green', marker='^')
        """
        ax = plt.gca() if ax is None else ax

        out = self._v_vdensprof.velocity_dispersion(
            bins, range=range, radial=radial
        )
        out_dict = out.to_dict

        sns.lineplot(
            x=out.radius,
            y=out_dict["disp_" + axis_param],
            ax=ax,
            marker="o",
            **plot_kws,
        )

        ax.set_xlabel(self._xaxis)
        ax.set_ylabel(r"$\sigma_{\Vert} (r) / \sigma_{\Vert}$")
        ax.grid(True)
        return ax
