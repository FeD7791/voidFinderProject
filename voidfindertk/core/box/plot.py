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


"""Module for plotting Box data."""


# =============================================================================
# IMPORTS
# =============================================================================
import matplotlib.pyplot as plt

import seaborn as sns

from ...utils import accabc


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
        """
        Plot a 1D histogram of a box data field.

        Parameters
        ----------
        x : str
            Name of the attribute in the box for the histogram.
        ax : matplotlib.axes.Axes, optional
            Axis to plot on. Uses current axis if None.
        **kwargs :
            Additional arguments passed to seaborn.histplot.

        Returns
        -------
        matplotlib.axes.Axes
            Axis containing the plot.
        """
        ax = plt.gca() if ax is None else ax
        xvalues = getattr(self._box, x)
        sns.histplot(x=xvalues, ax=ax, **kwargs)
        ax.set_xlabel(f"{x} ({xvalues.unit})")
        return ax
    
    def slice(self, axis="x", axis_range=(0,10), square_range=[20,40], map="color",ax=None, **plot_kws):

        plot_kws.setdefault("alpha",0.7)
        plot_kws.setdefault("s",5)
        plot_kws.setdefault("cmap", "inferno_r")
        plot_kws.setdefault("c","blue")


        ax = plt.gca() if ax is None else ax
        box = self._box.get_slice(axis=axis, axis_range=axis_range, square_range=square_range)

        xyz = box.xyz_



        # Get the other values
        axis_values = dict(zip(["x", "y", "z"],[0, 1, 2]))
        idx_ = [val for key,val in axis_values.items() if key!=axis] # Remaining variables reference number
        idx = [val for val in [0,1,2] if val not in idx_] # Axis variable reference number


        alpha = 1 - (xyz[:, idx[0]] - xyz[:, idx[0]].min()) / (xyz[:, idx[0]].max() - xyz[:, idx[0]].min())

        if map=="shade":
            plot_kws.pop("alpha")
            ax.scatter(xyz[:, idx_[0]], xyz[:, idx_[1]], alpha=alpha, **plot_kws)
            ax.set_aspect('equal')
        
        if map=="color":
            plot_kws.pop("c")
            sc = ax.scatter(
                xyz[:, idx_[0]], xyz[:, idx_[1]],
                c=xyz[:, idx[0]],
                **plot_kws
            )
            plt.colorbar(sc, label=f"{axis} depth ")
        
        x2_x3 = [key for key in ["x","y", "z"] if key!=axis]

        ax.set_xlabel(f"{x2_x3[0]}")
        ax.set_ylabel(f"{x2_x3[1]}")
        return ax

