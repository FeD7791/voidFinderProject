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
import re


import attr

import matplotlib.pyplot as plt

import numpy as np

import scipy

import seaborn as sns

from ..utils import (
    accabc,
    coordinates,
    format_outputs,
    periodicity,
    plot_utils,
    validators,
)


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

    def hist(self, x, *, ax=None, **kwargs):
        ax = plt.gca() if ax is None else ax
        xvalues = getattr(self._box, x)
        sns.histplot(x=xvalues, ax=ax, **kwargs)
        ax.set_xlabel(f"{x} ({xvalues.unit})")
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

    def distribution(self, property, bins, ax=None, **plot_kwargs):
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

        sns.lineplot(x=out.radius, y=out.vsf, ax=ax, marker="o")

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


@attr.define(auto_attribs=True, slots=False)
class VGCFEstimatorPlotter(accabc.AccessorABC):
    _vgcf: object
    _default_kind = "vgcf"

    def xi_mu_s(
        self, s_bins=20, mu_bins=10, s_range=[0, 1], ax=None, **plot_kws
    ):
        """Plots xi(mu, s)."""

        plot_kws.setdefault("colorbar", True)
        plot_kws.setdefault("sigma", 1.5)
        contour_kws, fcontour_kws, cbar_levels = (
            plot_utils.vgcf_xi_map_plot_input_handler(plot_kws=plot_kws)
        )

        fixedscale_pattern = re.compile(r"FixedScale", re.IGNORECASE)
        scaledradius_pattern = re.compile(r"ScaledRadius", re.IGNORECASE)

        output = self._vgcf.xi_mu_s(
            mu_bins=mu_bins, s_bins=s_bins, s_range=s_range
        )

        if fixedscale_pattern.search(self._vgcf.__class__.__name__):
            mu_mids = coordinates.mids_1d(bins=output.mu_bins)
            s_mids = coordinates.mids_1d(bins=output.s_bins)
        if scaledradius_pattern.search(self._vgcf.__class__.__name__):
            mu_mids = coordinates.mids_1d(
                bins=output.mu_bins / self._vgcf._radius
            )
            s_mids = coordinates.mids_1d(
                bins=output.s_bins / self._vgcf._radius
            )

        # Set varables
        xi = output.xi

        ax = plt.gca() if ax is None else ax

        x, y = np.meshgrid(mu_mids, s_mids)

        # Gaussian smothing
        xi_smoth = scipy.ndimage.gaussian_filter(xi, sigma=plot_kws["sigma"])
        z = xi_smoth.T

        cf = ax.contourf(x, y, z, levels=cbar_levels.levels, **fcontour_kws)
        cs = ax.contour(x, y, z, **contour_kws)

        if plot_kws["colorbar"]:
            ax.clabel(cs, inline=True, fontsize=8, colors="black")
            cbar = ax.figure.colorbar(cf, ax=ax)
            cbar.set_label(r"$\xi(\mu, s)$")

        ax.set_xlabel(r"$\mu$")
        ax.set_ylabel(r"$s$")
        ax.set_title(r"2D Correlation Function $\xi(s, \mu)$ ")
        ax.grid(True)
        return ax

    def xi_s_multipoles(
        self,
        n,
        s_bins=20,
        mu_bins=10,
        s_range=[0, 1],
        n_batches=10,
        ax=None,
        errorbar=False,
        **plot_kws,
    ):

        mpols = self._vgcf.xi_s_multipoles(
            n=n,
            s_bins=s_bins,
            mu_bins=mu_bins,
            s_range=s_range,
            n_batches=n_batches,
        )

        # Defaul Values

        plot_kws.setdefault("marker", "o")

        # Plot beginig
        ax = plt.gca() if ax is None else ax
        sns.lineplot(x=mpols.s, y=mpols.xi_s, ax=ax, **plot_kws)
        if errorbar:
            ax.errorbar(
                x=mpols.s,
                y=mpols.xi_s,
                yerr=np.sqrt(np.diag(mpols.cov)),
                color="k",
                linestyle="none",
            )
        ax.set_xlabel(r"$s$")
        ax.set_ylabel(r"$\xi(s)$")
        ax.set_title(rf"1D Correlation Function $\xi(s)$ for $n={n}$")
        ax.grid(True)
        return ax

    def xi_sigma_pi(
        self,
        sigma_bins=20,
        pi_bins=20,
        sigma_range=[0, 80],
        pi_range=[0, 80],
        ax=None,
        **plot_kws,
    ):

        plot_kws.setdefault("colorbar", True)
        plot_kws.setdefault("sigma", 1.5)
        contour_kws, fcontour_kws, cbar_levels = (
            plot_utils.vgcf_xi_map_plot_input_handler(plot_kws=plot_kws)
        )

        output = self._vgcf.xi_sigma_pi(
            sigma_bins=sigma_bins,
            pi_bins=pi_bins,
            sigma_range=sigma_range,
            pi_range=pi_range,
        )

        fixedscale_pattern = re.compile(r"FixedScale", re.IGNORECASE)
        scaledradius_pattern = re.compile(r"ScaledRadius", re.IGNORECASE)

        if fixedscale_pattern.search(self._vgcf.__class__.__name__):
            sigma_mids = coordinates.mids_1d(bins=output.sigma_bins)
            pi_mids = coordinates.mids_1d(bins=output.pi_bins)
        if scaledradius_pattern.search(self._vgcf.__class__.__name__):
            sigma_mids = coordinates.mids_1d(
                bins=output.sigma_bins / self._vgcf._radius
            )
            pi_mids = coordinates.mids_1d(
                bins=output.pi_bins / self._vgcf._radius
            )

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
                            np.flip(output.xi, axis=0),
                            # Original 1/4 in the IV quadrant
                            output.xi,
                        )
                    ),
                    axis=1,
                ),
                np.vstack((np.flip(output.xi, axis=0), output.xi)),
            )
        )

        x, y = np.meshgrid(
            np.concatenate((-sigma_mids[::-1], sigma_mids)),
            np.concatenate((-pi_mids[::-1], pi_mids)),
        )

        # Gaussian smothing
        xi_smoth = scipy.ndimage.gaussian_filter(
            xi_full, sigma=plot_kws["sigma"]
        )
        z = xi_smoth.T

        ax = plt.gca() if ax is None else ax

        cf = ax.contourf(x, y, z, levels=cbar_levels.levels, **fcontour_kws)

        cs = ax.contour(x, y, z, **contour_kws)

        if plot_kws["colorbar"]:
            ax.clabel(cs, inline=True, fontsize=8, colors="black")
            cbar = ax.figure.colorbar(cf, ax=ax)
            cbar.set_label(r"$\xi(\sigma, \pi)$")

        ax.set_xlabel(r"$\sigma$")
        ax.set_ylabel(r"$\pi$")
        ax.set_title(
            r"2D Correlation Function $\xi(\pi, \sigma)$ (Full Quadrants)"
        )
        return ax


def centers_to_edges(centers):
    edges = np.zeros(len(centers) + 1)
    edges[1:-1] = 0.5 * (centers[1:] + centers[:-1])
    edges[0] = centers[0] - (centers[1] - centers[0]) / 2
    edges[-1] = centers[-1] + (centers[-1] - centers[-2]) / 2
    return edges


@attr.define(auto_attribs=True, slots=False)
class VoidsDensityProfilePlotter(accabc.AccessorABC):
    _vdensprof: object
    _default_kind = "void_density_profile"

    @property
    def _xaxis(self):
        fixedscale_pattern = re.compile(r"FixedScale", re.IGNORECASE)
        scaledradius_pattern = re.compile(r"ScaledRadius", re.IGNORECASE)

        if fixedscale_pattern.search(self._vdensprof.__class__.__name__):
            return r"$R[Mpc h^{-1}]$"
        if scaledradius_pattern.search(self._vdensprof.__class__.__name__):
            return r"$R_{v}$"

    def diff_profile(self, idx, bins, range, ax=None, **plot_kws):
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


@attr.define(auto_attribs=True, slots=False)
class VelocityProfilePlotter:
    _v_vdensprof: object
    _default_kind = "void_velocity_profile"

    @property
    def _xaxis(self):
        fixedscale_pattern = re.compile(r"FixedScale", re.IGNORECASE)
        scaledradius_pattern = re.compile(r"ScaledRadius", re.IGNORECASE)

        if fixedscale_pattern.search(self._v_vdensprof.__class__.__name__):
            return r"$R[Mpc h^{-1}]$"
        if scaledradius_pattern.search(self._v_vdensprof.__class__.__name__):
            return r"$R_{v}$"

    def differential_profile(self, bins, idx, range=None, ax=None, **plot_kws):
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

    def velocity_dispersion(self, bins, ax=None, range=[0, 1], **plot_kws):
        ax = plt.gca() if ax is None else ax
        out = self._v_vdensprof.velocity_dispersion(bins, range=range)
        sns.lineplot(
            x=out.radius[:-1], y=out.disp[:-1], ax=ax, marker="o", **plot_kws
        )

        ax.set_xlabel(self._xaxis)
        ax.set_ylabel(r"$\sigma_{\Vert} (r) / \sigma_{\Vert}$")
        ax.grid(True)
        return ax
