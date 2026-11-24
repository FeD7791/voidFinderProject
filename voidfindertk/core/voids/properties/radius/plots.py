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

"""Plots of the radius and of its distribution (VSF)."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import matplotlib.pyplot as plt

import seaborn as sns


from ..plot import errorband
from .....utils import format_outputs

# =============================================================================
# METHODS
# =============================================================================


def plot_vsf(profile, ax=None, **plot_kws):
    """Plot a ``VoidSizeFunction`` with its error band."""
    ax = errorband(
        profile=profile.vsf,
        bins=profile.bins,
        error=(profile.err_pos, profile.err_neg),
        ax=ax,
        **plot_kws,
    )
    ax.set_xlabel(r"$R_v\,[Mpc/h]$")
    ax.set_ylabel(
        r"$\log_{10}\left(\frac{1}{V}\frac{dN_v}{d\log_{10}R_v}\right)$"
    )
    return ax



@attrs.define
class RadiusPlotter:
    _radius: object = attrs.field()

    def __repr__(self):
        return format_outputs.repr(self)




    def analysis_distribution(
            self, bins, volume, ax=None, shot_noise_radius=False, **kwargs
        ):
        """
        Plot the Void Size Function (VSF).

        Parameters
        ----------
        bins : array-like
            Bin edges for the void radius, in the same units as the simulation
            box.
        volume : float
            Volume of the sample, e.g. ``voids.volume``.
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

        plot_kws = format_outputs.kwargs_filter(
            kwargs=kwargs, filter_values=["label","c"]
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
        out = self._radius.analysis_distribution(
                bins=bins, volume=volume,
                shot_noise_radius=shot_noise_radius, **vsf_kws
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

        ax.set_xlabel(rf"$R[Mpc/h]$")
        ax.set_ylabel(r"$\frac{1}{V} \frac{dN_v}{dlnR_v}$")

        ax.set_title("Void Size Function\n")

        ax.grid(True)
        ax.legend()
        return ax
