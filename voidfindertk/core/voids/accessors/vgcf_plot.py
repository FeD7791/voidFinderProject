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


"""Plotting utilities for void-galaxy correlation functions."""


# =============================================================================
# IMPORTS
# =============================================================================
import re

import attr

import matplotlib.pyplot as plt

import numpy as np

import scipy

import seaborn as sns

from ....utils import accabc, coordinates, plot_utils


@attr.define(auto_attribs=True, slots=False)
class VGCFEstimatorPlotter(accabc.AccessorABC):
    """
    Plotting utilities for void-galaxy correlation functions.

    Provides methods to plot xi(mu, s), xi(sigma, pi), and xi(s)
    multipoles.
    """

    _vgcf: object
    _default_kind = "vgcf"

    def xi_mu_s(
        self, s_bins=20, mu_bins=10, s_range=[0, 1], ax=None, **plot_kws
    ):
        """
        Plot the 2D void-galaxy cross-correlation function xi(mu, s).

        Parameters
        ----------
        s_bins : int, optional
            Number of bins for s-axis (default 20).
        mu_bins : int, optional
            Number of bins for mu-axis (default 10).
        s_range : list, optional
            Range of s values (default [0, 1]).
        ax : matplotlib.axes.Axes, optional
            Axis to plot on. Uses current axis if None.
        **plot_kws :
            Additional plotting keyword arguments (e.g., colorbar, sigma).

        Returns
        -------
        matplotlib.axes.Axes
            Axis containing the xi(mu, s) plot.
        """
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
        """
        Plot the multipoles of the void-galaxy correlation function.

        Parameters
        ----------
        ell : list, optional
            List of multipoles to plot (default [0, 2]).
        s_bins : int, optional
            Number of s bins (default 20).
        ax : matplotlib.axes.Axes, optional
            Axis to plot on. Uses current axis if None.
        **plot_kws :
            Additional plotting keyword arguments.

        Returns
        -------
        matplotlib.axes.Axes
            Axis containing the multipoles xi_ell(s).
        """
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
        """
        Plot the 2D void-galaxy correlation xi(sigma, pi).

        Parameters
        ----------
        sigma_bins : int, optional
            Number of bins along sigma-axis (default 20).
        pi_bins : int, optional
            Number of bins along pi-axis (default 20).
        ax : matplotlib.axes.Axes, optional
            Axis to plot on. Uses current axis if None.
        **plot_kws :
            Additional keyword arguments for plotting.

        Returns
        -------
        matplotlib.axes.Axes
            Axis containing the xi(sigma, pi) plot.
        """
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
