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

from .accessors_grid_utils import plot_single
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


    def differential(self, bins, rv=False, ax=None, index=None, **plot_kws):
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

        plot_kws_ = plot_utils.kwargs_manager(plot_kws, [
            "xlabel",
            "ylabel",
            "title",
            "grid",
        ])

        plot_kws_.setdefault(
            "xlabel", r"$R_{v}$" if rv==True else r"$R[Mpc h^{-1}]$")
        plot_kws_.setdefault("ylabel", r"$\delta(r)$")
        plot_kws_.setdefault("title", "Void Density Profile")
        plot_kws_.setdefault("grid", True)

        out = self._vdensprof.differential(bins=bins, rv=rv)

        if index is not None:
            idx_ = plot_utils.idx(idx=index)
            for id in idx_:
                sns.lineplot(
                    x=out.radius,
                    y=out.single[id], ax=ax, **plot_kws)
        else:
            sns.lineplot(
                    x=out.radius,
                    y=out.stacked, ax=ax, **plot_kws)


        ax.set_xlabel(plot_kws_["xlabel"])
        ax.set_ylabel(plot_kws_["ylabel"])
        ax.set_title(plot_kws_["title"])
        ax.grid(plot_kws_["grid"])

        return ax

    def integrated(self, bins, rv=False, ax=None, index=None, **plot_kws):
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

        plot_kws.setdefault("color", "blue")

        plot_kws_ = plot_utils.kwargs_manager(plot_kws, [
            "xlabel",
            "ylabel",
            "title",
            "grid",
        ])

        plot_kws_.setdefault(
            "xlabel", r"$R_{v}$" if rv==True else r"$R[Mpc h^{-1}]$")
        plot_kws_.setdefault("ylabel", r"$\Delta(r)$")
        plot_kws_.setdefault("title", "Void Density Profile")
        plot_kws_.setdefault("grid", True)

        out = self._vdensprof.integrated(bins=bins, rv=rv, index=index)

        ax.plot(out.radius, out.stacked, color=plot_kws["color"])


            
        ax.set_xlabel(plot_kws_["xlabel"])
        ax.set_ylabel(plot_kws_["ylabel"])
        ax.set_title(plot_kws_["title"])
        ax.grid(plot_kws_["grid"])
        plt.tight_layout()
        return ax
    


@attr.define(auto_attribs=True, slots=False)
class GridDensityProfilePlotter:
    _dpg: object
    _default_kind = "density_profile_grid"

    def integrated_density(
        self,
        mean_density_range,
        void_radius_range,
        n_min_elements,
        sigma=0.6,
        cmap_display="radius",
        ax=None
        ):



        out = self._dpg.integrated_density(
            mean_density_range=mean_density_range,
            void_radius_range=void_radius_range,
            n_min_elements=n_min_elements,
            sigma=sigma,
        )
        profiles = out.profiles
        radial_bins = out.radial_bins

        if cmap_display=="radius":
            global_cmap_bins = self._dpg._grid._void_radius_bins
            cmap_bins = out.grid_radius_mids
        elif cmap_display=="density":
            global_cmap_bins = self._dpg._grid._mean_density_bins
            cmap_bins = out.grid_mean_dens_mids
        else: 
            raise ValueError(
                "cmap_display values are: { 'radius', 'density' }"
            )

        ax =  plot_single(
            profiles=profiles,
            radial_bins=radial_bins,
            global_cmap_bins=global_cmap_bins,
            cmap_bins=cmap_bins,
            ax=ax
        )
        ax.set_xlabel(rf"$d [{self._dpg._distance_unit}]$")
        ax.set_ylabel(rf"$\Delta$")
        ax.cbar.set_label(
            r"$R_v$" if cmap_display=="radius" else r"$\overline{\Delta}$")
        
        return ax

