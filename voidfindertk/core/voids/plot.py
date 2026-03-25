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


"""Module for plotting Voids data."""


# =============================================================================
# IMPORTS
# =============================================================================
import re

import matplotlib.pyplot as plt

import numpy as np

import pandas as pd

import seaborn as sns

from .counters.counter_tools import min_image_convention
from ...utils import (
    accabc,
    format_outputs,
    plot_utils,
    validators,
)


class VoidPlotter(accabc.AccessorABC):
    """Plotter: Plotter object that plots the voids."""

    _default_kind = "void_size_function"

    def __init__(self, voids):
        """
        Initialize the VoidPlotter object for plotting voids.

        This constructor initializes a VoidPlotter instance that can create
        visualizations related to voids, specifically the void size function.

        Parameters
        ----------
        voids : object
            An object containing void data to be plotted. It is expected
            to have a `box` attribute with a `plot` method for accessing
            plotting functionalities.

        Notes
        -----
        The `voids` parameter should have attributes that allow for
        plotting operations. This is crucial for the proper functioning
        of the plotting methods in this class.
        """
        self._voids = voids

    def __getattr__(self, kind):
        """Get attribute access to kind."""
        voids = self._voids
        return getattr(voids.box.plot, kind)

    def __setstate__(self, state):
        """Set state."""
        self.__dict__.update(state)

    def void(self, index, sphere=False, ax=None, **plot_kws):
        """
        Plot a single void and its associated tracers.

        Parameters
        ----------
        index : int
            Index of the void in the catalog.
        sphere : bool, optional
            Whether to draw the void sphere.
        ax : array-like of matplotlib.axes.Axes, optional
            Axes to plot on. If None, new 3D axes are created.
        **plot_kws :
            Additional plotting keyword arguments for scatter plots.

        Returns
        -------
        matplotlib.axes.Axes
            Axes containing the plotted void.
        """
        # Get parameters
        tracers = self._voids.tracers
        box = self._voids.box
        centers = self._voids.centers

        # Get coordinates
        xyz = np.column_stack((box.arr_.x, box.arr_.y, box.arr_.z))
        xyz_ = xyz[tracers[index]]

        if ax is None:
            fig, ax = plt.subplots(
                1, 2, subplot_kw={"projection": "3d"}, figsize=(12, 6)
            )
        ax[0].scatter(xyz_.T[0], xyz_.T[1], xyz_.T[2], **plot_kws)
        ax[0].scatter(
            centers[index][0],
            centers[index][1],
            centers[index][2],
        )

        # The other plot will show the clustered void
        clustered_tracers = min_image_convention(
            arr=xyz[tracers[index]], box_length=box.size, ref=centers[index]
        )
        ax[1].scatter(
            clustered_tracers.T[0],
            clustered_tracers.T[1],
            clustered_tracers.T[2],
            **plot_kws,
        )
        ax[1].scatter(
            centers[index][0],
            centers[index][1],
            centers[index][2],
        )
        ax[1].set_title("Clustered")

        # if sphere is true, plot an sphere
        if sphere:
            radius = self._voids.extra_.radius
            plot_utils.plot_sphere(
                x=centers[index][0],
                y=centers[index][1],
                z=centers[index][2],
                r=radius[index],
                alpha=0.1,
                ax=ax[1],
            )

        # Set the axis equal
        # plot_utils.set_axes_equal(ax=ax[0])
        # plot_utils.set_axes_equal(ax=ax[1])
        ax[0].set_box_aspect([1, 1, 1])
        ax[1].set_box_aspect([1, 1, 1])
        return ax

    def distribution(self, property, bins, ax=None, **plot_kwargs):
        """
        Plot a histogram of a void property.

        Parameters
        ----------
        property : str
            Property name from the void extra attributes.
        bins : int or array-like
            Bin edges or number of bins.
        ax : matplotlib.axes.Axes, optional
            Axis to plot on. Uses current axis if None.
        **plot_kwargs :
            Additional plotting arguments.

        Returns
        -------
        matplotlib.axes.Axes
            Axis containing the histogram.
        """
        property = self._voids.extra_[property]
        validators.is_numpy_array_of_shape(
            property, shape=(len(self._voids.centers),)
        )

        ax = plt.gca() if ax is None else ax
        sns.histplot(x=property, bins=bins, ax=ax, **plot_kwargs)
        return ax

    def void_size_function(
        self, bins, ax=None, shot_noise_radius=False, **kwargs
    ):
        """
        Plot the Void Size Function (VSF).

        Parameters
        ----------
        bins : array-like
            Bin edges for the void radius, in the same units as the simulation
            box.
        ax : matplotlib.axes.Axes, optional
            The axis on which to plot. If `None`, uses the current active axis
            (`plt.gca()`).
        **plot_kws : dict, optional
            Additional keyword arguments passed to `seaborn.lineplot`, e.g.,
            color, linestyle, etc.

        Returns
        -------
        ax : matplotlib.axes.Axes
            The axis with the plotted Void Size Function.

        """
        # if no axis get the default
        ax = plt.gca() if ax is None else ax

        unit = self._voids.box.x.unit

        plot_kws = format_outputs.kwargs_filter(
            kwargs=kwargs, filter_values=["label"]
        )
        plot_kws.setdefault("label", "Void Size Function")
        vsf_kws = format_outputs.kwargs_filter(
            kwargs=kwargs,
            filter_values=[
                "n_top",
                "n_tail",
                "diff_max_iter",
                "remove_first_n",
            ],
        )

        # get the vsf
        out = self._voids.void_size_function(
            bins=bins, shot_noise_radius=shot_noise_radius, **vsf_kws
        )
        sns.lineplot(x=out.radius, y=out.vsf, ax=ax, marker="o", **plot_kws)

        if shot_noise_radius & isinstance(shot_noise_radius, bool):
            ax.plot(out.radius, out.power_law, label="power law function")
            ax.plot(out.radius, out.schechter, label="Schechter function")
            ax.axvline(
                x=out.shot_noise_rad,
                linestyle="--",
                c="red",
                label=f"shot noise rad:{out.shot_noise_rad:.2f}",
            )

        ax.set_xlabel(rf"$\log_{{10}}(R[{unit}\,h^{{-1}}])$")
        ax.set_ylabel(r"$\frac{1}{V} \frac{dN_v}{dlnR_v}$")

        ax.set_title("Void Size Function\n")

        ax.grid(True)
        ax.legend()

        return ax

    vsf = void_size_function

    def density_class(
        self,
        bins,
        search_range=[2, 3],
        range=[0, 5],
        density_profile=None,
        classify_by="tertiles",
        ax=None,
        cls=None,
        **kwargs,
    ):
        """
        Classify voids by density and plot their density profiles.

        This method classifies voids into different density classes based on
        their environmental density and visualizes the density profiles for
        each class. Supports classification by tertiles, quartiles, or custom
        percentiles.

        Parameters
        ----------
        bins : int
            Number of radial bins for the density profile calculation.
        search_range : list or tuple, optional
            Radial range [min, max] used for density classification, by default
            [2, 3].
            Voids are classified based on their density within this radial
            range.
        range : list or tuple, optional
            Radial range [min, max] for plotting the density profiles, by
            default [0, 5].
        density_profile : object, optional
            Pre-computed density profile object. If None, calculates new
            profile.
        classify_by : str, optional
            Classification method, by default "tertiles". Options include:
            - "tertiles": Split into three equal groups (low, medium, high
            density)
            - "quartiles": Split into four equal groups
            - "median": Split into two groups (below/above median)
            - Custom percentiles can be specified as a list
        ax : matplotlib.axes.Axes, optional
            Axes object to plot on. If None and cls is None, creates subplots.
            If None and cls is specified, uses current axes.
        cls : str, optional
            Specific density class to plot. If None, plots all classes in
            subplots.
            If specified, plots only the requested class. Common values
            include:
            - "low_density", "medium_density", "high_density" for tertiles
            - "q1", "q2", "q3", "q4" for quartiles
            - "below_median", "above_median" for median split
        **kwargs : dict
            Additional keyword arguments passed to the underlying density
            classification.

        Returns
        -------
        tuple or matplotlib.axes.Axes
            If cls is None: Returns (fig, axes) tuple containing figure and
            axes array. If cls is specified: Returns single axes object.

        Examples
        --------
        >>> # Plot all density classes in separate subplots
        >>> fig, axes = void_plotter.density_class(bins=20,
        search_range=[2, 3])
        >>>
        >>> # Plot only low density voids
        >>> ax = void_plotter.density_class(
        ...     bins=15,
        ...     search_range=[1.5, 2.5],
        ...     cls="low_density",
        ...     classify_by="tertiles"
        ... )
        >>>
        >>> # Use quartiles for classification
        >>> fig, axes = void_plotter.density_class(
        ...     bins=25,
        ...     classify_by="quartiles",
        ...     range=[0, 6]
        ... )
        >>>
        >>> # Custom classification with pre-computed profile
        >>> ax = void_plotter.density_class(
        ...     bins=20,
        ...     density_profile=precomputed_profile,
        ...     cls="high_density"
        ... )

        Notes
        -----
        - The method first classifies voids based on their density in the
        `search_range`
        - Then calculates density profiles for the full `range` for each class
        - A horizontal red line at y=0 is added to each plot as reference.
        - The x-axis label is automatically determined based on the profile
        type (FixedScale: "$R[Mpc h^{-1}]$", ScaledRadius: "$R_{v}$")
        """
        out = self._voids.density_class(
            bins=bins,
            search_range=search_range,
            density_profile=density_profile,
            classify_by=classify_by,
            **kwargs,
        )
        rsw = out.density_class
        profile = out.density_profile.diff_profile(bins=bins, range=range)

        fixedscale_pattern = re.compile(r"FixedScale", re.IGNORECASE)
        scaledradius_pattern = re.compile(r"ScaledRadius", re.IGNORECASE)

        if fixedscale_pattern.search(out.density_profile.__class__.__name__):
            _xlabel = r"$R[Mpc h^{-1}]$"
        if scaledradius_pattern.search(out.density_profile.__class__.__name__):
            _xlabel = r"$R_{v}$"

        d_rsw = rsw.__dict__
        d_rsw.pop("percentile_values", None)

        if cls is None:
            fig, axes = plt.subplots(
                len(d_rsw.values()), 1, figsize=(5, 5 * len(d_rsw.values()))
            )
            for ax, key, value in zip(axes, d_rsw.keys(), d_rsw.values()):
                sns.lineplot(
                    x=profile.radius,
                    y=np.mean(profile.profile[value], axis=0),
                    label=key,
                    ax=ax,
                    marker="o",
                )
                ax.axhline(y=0, c="red")
                ax.grid(True)
                ax.set_xlabel(_xlabel)
                ax.set_ylabel(r"$\frac{\rho}{\overline{\rho}} - 1$")

        if isinstance(cls, str):
            ax = plt.gca() if ax is None else ax
            sns.lineplot(
                x=profile.radius,
                y=np.mean(profile.profile[d_rsw[cls]], axis=0),
                label=cls,
                ax=ax,
            )
            ax.axhline(y=0, c="red")
            ax.grid(True)
            ax.set_xlabel(_xlabel)
            ax.set_ylabel(r"$\frac{\rho}{\overline{\rho}} - 1$")
    
    def joint_plot(
            self,
            param_a, param_b,
            param_a_bins, param_b_bins,
            perc_vals_a=None, perc_vals_b=None):


        a = param_a
        b = param_b
        df = pd.DataFrame({"x": a, "y": b})

        g = sns.jointplot(
            data=df,
            x="x",
            y="b",
            kind="hist",
            bins=(param_a_bins, param_b_bins),
            cbar=False,
            cmap="hot",
            marginal_ticks=True,
        )

        if perc_vals_a is not None:
            for val in perc_vals_a:
                g.ax_joint.axvline(x=val, color="blue", linestyle="--", linewidth=2)
        elif perc_vals_b is not None:
            for val in perc_vals_b:
                g.ax_joint.axhline(y=val, color="blue", linestyle="--", linewidth=2)

        g.set_axis_labels(param_a, param_b)
        return g
