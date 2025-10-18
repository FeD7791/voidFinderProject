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

"""Abstract Base Class for void-galaxy cross-correlation estimators."""

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC, abstractmethod


import attrs


from . import vgcf_plot

# =============================================================================
# ABC
# =============================================================================


@attrs.define
class Estimator(ABC):
    """
    Abstract Base Class for void-galaxy cross-correlation estimators.

    Provides properties for the pair counts and requires implementation
    of correlation function methods by subclasses.

    Attributes
    ----------
    _dr_mu_s : array-like
        Random-data pair counts in (mu, s) bins.
    _dr_sigma_pi : array-like
        Random-data pair counts in (sigma, pi) bins.
    _dd_mu_s : array-like
        Data-data pair counts in (mu, s) bins.
    _dd_sigma_pi : array-like
        Data-data pair counts in (sigma, pi) bins.
    _rd_mu_s : array-like
        Data-random pair counts in (mu, s) bins.
    _rd_sigma_pi : array-like
        Data-random pair counts in (sigma, pi) bins.
    _rr_mu_s : array-like
        Random-random pair counts in (mu, s) bins.
    _rr_sigma_pi : array-like
        Random-random pair counts in (sigma, pi) bins.
    plot : plot_acc.VGCFPlotter
        Plotting accessor for visualizing pair counts and correlation
        functions.
    """

    # Calculated values
    _dr_mu_s = attrs.field()
    _dr_sigma_pi = attrs.field()
    _dd_mu_s = attrs.field()
    _dd_sigma_pi = attrs.field()
    _rd_mu_s = attrs.field()
    _rd_sigma_pi = attrs.field()
    _rr_mu_s = attrs.field()
    _rr_sigma_pi = attrs.field()

    @property
    def dr_mu_s(self):
        """Return the random-data pair counts in (mu, s) coordinates."""
        return self._dr_mu_s

    @property
    def dr_sigma_pi(self):
        """Return the random-data pair counts in (sigma, pi) coordinates."""
        return self._dr_sigma_pi

    @property
    def dd_mu_s(self):
        """Return the data-data pair counts in (mu, s) coordinates."""
        return self._dd_mu_s

    @property
    def dd_sigma_pi(self):
        """Return the data-data pair counts in (sigma, pi) coordinates."""
        return self._dd_sigma_pi

    @property
    def rd_mu_s(self):
        """Return the data-random pair counts in (mu, s) coordinates."""
        return self._rd_mu_s

    @property
    def rd_sigma_pi(self):
        """Return the data-random pair counts in (sigma, pi) coordinates."""
        return self._rd_sigma_pi

    @property
    def rr_mu_s(self):
        """Return the random-random pair counts in (mu, s) coordinates."""
        return self._rr_mu_s

    @property
    def rr_sigma_pi(self):
        """Return the random-random pair counts in (sigma, pi) coordinates."""
        return self._rr_sigma_pi

    # Plot accessor
    plot: "vgcf_plot.VGCFEstimatorPlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: vgcf_plot.VGCFEstimatorPlotter(self), takes_self=True
        ),
    )

    @abstractmethod
    def xi_mu_s(self):
        """
        Compute the void-galaxy cross-correlation function xi(mu, s).

        Returns
        -------
        array-like
            Correlation function in (mu, s) bins.
        """
        pass

    @abstractmethod
    def xi_sigma_pi(self):
        """
        Compute the void-galaxy cross-correlation function xi(sigma, pi).

        Returns
        -------
        array-like
            Correlation function in (sigma, pi) bins.
        """
        pass

    @abstractmethod
    def xi_s_multipoles(self):
        """
        Compute the multipoles (monopole, quadrupole, etc.) of xi(s).

        Returns
        -------
        dict
            Dictionary with keys as multipole orders and values as arrays
            containing the corresponding xi(s) multipole.
        """
        pass
