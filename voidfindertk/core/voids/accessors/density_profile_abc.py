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

"""Density Profile Abstract Base Class."""

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC, abstractmethod

import attr


from . import density_plot
from ....utils import format_outputs

# =============================================================================
# FUNCTIONS
# =============================================================================


@attr.define(repr=False)
class VoidsDensityProfile(ABC):
    """
    Abstract base class for void density profiles.

    This class defines the required interface for objects representing 
    the density profile of cosmic voids. Implementations should provide 
    both differential and cumulative density profiles, as well as 
    support stacked (averaged) profiles. A plotting accessor is also 
    attached to enable visualization.

    Attributes
    ----------
    _rho_mean : numpy.ndarray
        Mean density of tracers in each radial bin.
    _dist : numpy.ndarray
        Radial bin midpoints or distances from void centers.
    _radius : float
        Effective radius of the void(s).
    plot : plot_acc.DensityPlotter
        Plotting accessor for visualizing profiles.
    """

    _rho_mean = attr.field()
    _dist = attr.field()
    _radius = attr.field()

    # Plot accessor
    plot: "density_plot.VoidsDensityProfilePlotter" = attr.field(
        init=False,
        default=attr.Factory(
            lambda self: density_plot.VoidsDensityProfilePlotter(self),
            takes_self=True,
        ),
    )

    @property
    def rho_mean(self):
        """Array of mean densities."""
        return self._rho_mean

    @property
    def dist(self):
        """Array of distances from void centers (bin midpoints)."""
        return self._dist

    @property
    def radius(self):
        """Effective radius of the void."""
        return self._radius

    @abstractmethod
    def diff_profile(self):
        """
        Differential density profile.

        Returns
        -------
        numpy.ndarray
            Density contrast as a function of radius.
        """
        pass

    @abstractmethod
    def cum_profile(self):
        """
        Cumulative density profile.

        Returns
        -------
        numpy.ndarray
            Cumulative average density contrast as a function of radius.
        """
        pass

    @abstractmethod
    def stacked_profile(self):
        """
        Stacked density profile across multiple voids.

        Returns
        -------
        numpy.ndarray
            Averaged profile across a sample of voids.
        """
        pass

    def __repr__(self):
        """
        Return string representation of the density profile.

        Returns
        -------
        str
            Formatted string with class name and key attributes.
        """
        repr = format_outputs.repr(self_class=self)
        return repr
