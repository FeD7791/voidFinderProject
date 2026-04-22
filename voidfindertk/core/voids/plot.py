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

import attrs

import numpy as np

import pandas as pd

import seaborn as sns

from .counters.counter_tools import min_image_convention
from .accessors.void_representation.voronoi_representation import VoidVoronoiRepresentation
from ...utils import (
    accabc,
    format_outputs,
    plot_utils,
    validators,
)


@attrs.define(auto_attribs=True, slots=False)
class VoidPlotter(accabc.AccessorABC):
    """Plotter: Plotter object that plots the voids."""

    _voids:object = attrs.field()


    @property
    def _default_kind(self):
        return "void_size_function"
    




    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)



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

