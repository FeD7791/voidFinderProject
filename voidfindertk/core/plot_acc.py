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
"""Module for plotting data related to boxes and voids."""

# =============================================================================
# IMPORTS
# =============================================================================
import attr

import matplotlib.pyplot as plt

import numpy as np

import seaborn as sns

from ..utils import accabc, periodicity, plot_utils


class BoxPlotter(accabc.AccessorABC):
    """Plotter: Plotter object that plots the boxes."""

    _default_kind = "hist2d"

    def __init__(self, box):
        """
        Initialize the BoxPlotter object for plotting boxes.

        This constructor initializes a BoxPlotter instance that can create
        2D histogram plots based on the data contained within the specified
        box.

        Parameters
        ----------
        box : object
            An object that contains the data to be plotted. The object is
            expected to have attributes corresponding to the data series
            for the x and y axes used in the plots.

        Notes
        -----
        The `box` parameter should have attributes accessible via the dot
        notation that represent the data to be visualized. This is crucial
        for the proper functioning of the `hist2d` method.
        """
        self._box = box

    def hist2d(self, x, y, *, ax=None, **kwargs):
        """
        Create a 2D histogram plot.

        This method generates a 2D histogram plot of the specified x and
        y data from the box. It uses seaborn's histplot function for
        visualization.

        Parameters
        ----------
        x : str
            The name of the attribute in the box for the x-axis data.
        y : str
            The name of the attribute in the box for the y-axis data.
        ax : matplotlib.axes.Axes, optional
            The axes on which to plot. If None, the current axes are used.
        **kwargs :
            Additional keyword arguments passed to the seaborn histplot.

        Returns
        -------
        ax : matplotlib.axes.Axes
            The axes with the histogram plot.

        Notes
        -----
        The x and y attributes in the box should have a `unit` attribute
        for labeling the axes correctly.

        """
        ax = plt.gca() if ax is None else ax

        xvalues = getattr(self._box, x)
        yvalues = getattr(self._box, y)

        sns.histplot(x=xvalues, y=yvalues, ax=ax, **kwargs)

        ax.set_xlabel(f"{x} ({xvalues.unit})")
        ax.set_ylabel(f"{y} ({yvalues.unit})")

        return ax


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
        clustered_tracers = periodicity.min_image_convention(
            arr=xyz[tracers[index]], box_length=box.size(), ref=centers[index]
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

    def void_size_function(self, bins, ax=None, **plot_kws):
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

        # get the vsf
        x, y = self._voids.void_size_function(bins=bins)

        plot_kws.setdefault("marker", "o")
        plot_kws.setdefault("label", "Void Size Function")
        sns.lineplot(x=x, y=y, ax=ax, **plot_kws)

        ax.set_xlabel(rf"$log_{10}(R{unit})$")
        ax.set_ylabel(r"$\frac{1}{V} \frac{dN_v}{dlnR_v}$")

        ax.set_title("Void Size Function\n")

        ax.grid(True)

        return ax

    vsf = void_size_function


@attr.define(auto_attribs=True, slots=False)
class VGCFEstimatorPlotter(accabc.AccessorABC):
    _vgcf: object
    _default_kind = "vgcf"

    def xi_mu_s(self, s_bins=20, mu_bins=10, mu_range=[0,1], s_range=[0,1], ax=None):
        output =  self._vgcf.xi_mu_s(mu_bins=mu_bins, s_bins=s_bins, mu_range=mu_range, s_range=s_range)
        # Set varables

        xi = output.xi


        # Build Mesh
        x, y = np.meshgrid(output.mu_bins[0], output.s_bins[0] / self._vgcf._radius[0])

        # Plot begginig
        ax = plt.gca() if ax is None else ax
        mesh = ax.pcolormesh(x, y, xi.T, cmap="RdBu_r", shading="auto")

        plt.colorbar(mesh, label=r"$\xi(s, \mu)$")
        ax.set_xlabel(r"$\mu$")
        ax.set_ylabel(r"$s$")
        ax.set_title(r"2D Correlation Function $\xi(s, \mu)$ ")
        ax.grid(True)
        return ax

    def xi_s_multipoles(self, n, s_bins=20, mu_bins=10, mu_range=[0,1], s_range=[0,1], ax=None, **plot_kws):

        mpols = self._vgcf.xi_s_multipoles(n, s_bins=s_bins, mu_bins=mu_bins, mu_range=mu_range, s_range=s_range)



        # Defaul Values
        plot_kws.setdefault("marker", "o")
        # Plot beginig
        ax = plt.gca() if ax is None else ax
        sns.lineplot(x=mpols.s_mids, y=mpols.xi_s, ax=ax, **plot_kws)
        ax.set_xlabel(r"$s$")
        ax.set_ylabel(r"$\xi(s)$")
        ax.set_title(rf"1D Correlation Function $\xi(s)$ for $n={n}$")
        ax.grid(True)
        return ax

    def xi_sigma_pi(self, sigma_bins=20, pi_bins=20, sigma_range=[0,1], pi_range=[0,1] ,ax=None):

        stats =  self._vgcf.xi_sigma_pi(sigma_bins=sigma_bins, pi_bins=pi_bins, sigma_range=sigma_range, pi_range=pi_range)
        # Set dummy variable that represent xi(sigma,pi) matrix.
        sigma_bin = stats.sigma_bins[0] / self._vgcf._radius[0]
        pi_bin = stats.pi_bins[0] / self._vgcf._radius[0]


        # Concatenate mirrored sides of the plot
        # To read this properly go from the inside to out
        # Horizontal stack (Stacking column-wise)
        xi_full = np.hstack(
            (  # Mirror now along the y axis
                np.flip(
                    # Stack the two 1/4s row-wise (Vertical stack)
                    np.vstack(
                        (
                            # mirroring 1/4 from IV quadrant to I quadrant
                            # This is mirroring along the x axis
                            np.flip(stats.xi, axis=0),
                            # Original 1/4 in the IV quadrant
                            stats.xi,
                        )
                    ),
                    axis=1,
                ),
                np.vstack((np.flip(stats.xi, axis=0), stats.xi)),
            )
        )

        # Build mids of histogram mids
        sigma_mids = 0.5 * (sigma_bin[:-1] + sigma_bin[1:])
        pi_mids = 0.5 * (pi_bin[:-1] + pi_bin[1:])

        # sigma_mids[::-1] : Sort by index: 0,1,2,..,n etc to n,...,2,1,0
        sigma_full = np.concatenate([-sigma_mids[::-1], sigma_mids])
        pi_full = np.concatenate([-pi_mids[::-1], pi_mids])

        sigma_edges = centers_to_edges(sigma_full)
        pi_edges    = centers_to_edges(pi_full)

        # # Mesh for plotting
        # x, y = np.meshgrid(sigma_full, pi_full)
        # Plot Begginig
        ax = plt.gca() if ax is None else ax
        mesh = ax.pcolormesh(sigma_edges, pi_edges, xi_full.T, cmap="RdBu_r", shading="auto")
        plt.colorbar(mesh, label=r"$\xi(\pi, \sigma)$")
        ax.set_xlabel(r"$\sigma$")
        ax.set_ylabel(r"$\pi$")
        ax.set_title(
            r"2D Correlation Function $\xi(\pi, \sigma)$ (Full Quadrants)"
        )
        ax.grid(True)
        return ax

def centers_to_edges(centers):
    edges = np.zeros(len(centers) + 1)
    edges[1:-1] = 0.5 * (centers[1:] + centers[:-1])
    edges[0]  = centers[0] - (centers[1] - centers[0]) / 2
    edges[-1] = centers[-1] + (centers[-1] - centers[-2]) / 2
    return edges

@attr.define(auto_attribs=True, slots=False)
class VoidsDensityProfilePlotter(accabc.AccessorABC):
    _vdensprof: object
    _default_kind = "void_density_profile"

    def profiles_single(self, n, ax=None, **plot_kws):
        if ax is None:
            fig, ax = plt.subplots(1, 2, figsize=(12, 5))

        # Defaul Values
        plot_kws.setdefault("marker", "o")

        # Get values
        diff = self._vdensprof.single_.diff
        cum = self._vdensprof.single_.cum

        # Build radius
        bins = self._vdensprof.bins
        radius = (bins[1:] + bins[:-1]) / 2

        sns.lineplot(x=radius, y=diff[n], ax=ax[0], **plot_kws)  # diff
        sns.lineplot(x=radius, y=cum[n], ax=ax[1], **plot_kws)  # cumulative

        ax[0].set_title(f"Differential profile for void: {n}")
        ax[1].set_title(f"Cumulative profile for void: {n}")

        # Set x-axis labels
        ax[0].set_xlabel(self._vdensprof.unit)
        ax[1].set_xlabel(self._vdensprof.unit)

        # Set y-axis labels
        ax[0].set_ylabel(r"$\frac{\rho}{\overline{\rho}}$")
        ax[1].set_ylabel(r"$\frac{\rho}{\overline{\rho}}$")

        ax[0].grid(True)
        ax[1].grid(True)
        return ax

    def profiles_stacked(self, ax=None, **plot_kws):
        if ax is None:
            fig, ax = plt.subplots(1, 2, figsize=(12, 5))

        # Defaul Values
        plot_kws.setdefault("marker", "o")
        error_bar_kws = {
            key: value
            for key, value in plot_kws.items()
            if key not in ["label"]
        }

        # Get values
        diff = self._vdensprof.stacked_.diff
        cum = self._vdensprof.stacked_.cum

        # Build radius
        bins = self._vdensprof.bins
        radius = (bins[1:] + bins[:-1]) / 2

        sns.lineplot(x=radius, y=diff, ax=ax[0], **plot_kws)  # diff
        ax[0].errorbar(
            x=radius,
            y=diff,
            yerr=self._vdensprof.stacked_.std_diff,
            **error_bar_kws,
        )
        sns.lineplot(x=radius, y=cum, ax=ax[1], **plot_kws)  # cumulative
        ax[1].errorbar(
            x=radius,
            y=cum,
            yerr=self._vdensprof.stacked_.std_cum,
            **error_bar_kws,
        )

        ax[0].set_title("Differential profile")
        ax[1].set_title("Cumulative profile")

        # Set x-axis labels
        ax[0].set_xlabel(self._vdensprof.unit)
        ax[1].set_xlabel(self._vdensprof.unit)

        # Set y-axis labels
        ax[0].set_ylabel(r"$\frac{\rho}{\overline{\rho}}$")
        ax[1].set_ylabel(r"$\frac{\rho}{\overline{\rho}}$")

        ax[0].grid(True)
        ax[1].grid(True)
        return ax

    def cov(self, ax=None, **plot_kws):
        if ax is None:
            fig, ax = plt.subplots(1, 2)

        # Get values
        profile = self._vdensprof.single_

        ax[0].set_title("Differential profile covariance Matrix")
        ax[1].set_title("Cumulative profile covariance Matrix")

        sns.heatmap(profile.cov_diff, ax=ax[0], **plot_kws)
        sns.heatmap(profile.cov_cum, ax=ax[1], **plot_kws)
        return ax


@attr.define(auto_attribs=True, slots=False)
class VelocityProfilePlotter:
    _v_vdensprof: object
    _default_kind = "void_velocity_profile"

    def differential_profile(
        self, bins, n_profiles=5, n_batches=5, ax=None, **plot_kws
    ):

        if ax is None:
            fig, ax = plt.subplots(1, 2, figsize=(12, 5))

        profile1, error1, mids = self._v_vdensprof.differential_profile(
            bins=bins
        )
        profile2, error2, mids = self._v_vdensprof.stacked_profile(
            bins=bins, n_batches=n_batches
            )

        # Stacked Profile
        sns.lineplot(x=mids, y=profile2, ax=ax[0], **plot_kws)
        ax[0].errorbar(
            x=mids,
            y=profile2,
            # yerr=np.diag(error2), **plot_kws)
            yerr=np.sqrt(np.diag(error2)),
            **plot_kws,
        )

        # Differential Profile , plot n_profiles
        for i in np.arange(0, n_profiles, 1):
            sns.lineplot(x=mids, y=profile1[i], ax=ax[1], **plot_kws)

        ax[0].set_xlabel(r"$r_{v}$")
        ax[0].set_ylabel(r"$v(r)$")
        ax[1].set_xlabel(r"$r_{v}$")
        ax[1].set_ylabel(r"$v(r)$")

        ax[0].grid(True)
        ax[1].grid(True)

        ax[0].set_title("Differential Profile")
        ax[1].set_title(f"Number of profiles n={n_profiles}")

        plt.legend()
        return ax

    def cummulative_profile(
        self, bins, n_profiles=5, n_batches=2, ax=None, **plot_kws
    ):

        if ax is None:
            fig, ax = plt.subplots(1, 2, figsize=(12, 5))

        profile1, error1, mids = self._v_vdensprof.cummulative_profile(
            bins=bins
        )
        
        profile2, error2, mids = self._v_vdensprof.stacked_profile(
            bins=bins, n_batches=n_batches, kind="cum"
            )

        # Stacked Profile
        sns.lineplot(x=mids, y=profile2, ax=ax[0], **plot_kws)
        ax[0].errorbar(
            x=mids,
            y=profile2,
            # yerr=np.diag(error2), **plot_kws)
            yerr=np.sqrt(np.diag(error2)),
            **plot_kws,
        )

        # Differential Profile , plot n_profiles
        for i in np.arange(0, n_profiles, 1):
            sns.lineplot(x=mids, y=profile1[i], ax=ax[1], **plot_kws)

        ax[0].set_xlabel(r"$r_{v}$")
        ax[0].set_ylabel(r"$v(r)$")
        ax[1].set_xlabel(r"$r_{v}$")
        ax[1].set_ylabel(r"$v(r)$")

        ax[0].grid(True)
        ax[1].grid(True)

        ax[0].set_title("Cummulative Profile")
        ax[1].set_title(f"Number of profiles n={n_profiles}")

        plt.legend()
        return ax
    
    def velocity_dispersion(self, bins, ax=None, **plot_kws):
        ax = plt.gca() if ax is None else ax
        sigma, mids = self._v_vdensprof.velocity_dispersion(bins)
        sns.lineplot(x=mids, y=sigma, ax=ax, **plot_kws)

        ax.set_xlabel(r"$r_{v}$")
        ax.set_ylabel(r"$\sigma (r) / \sigma$")
        return ax