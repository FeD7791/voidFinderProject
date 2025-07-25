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

"""Estimators module."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

from .estimator_abc import Estimator


import attrs

import numpy as np

from scipy.integrate import simpson
from scipy.ndimage import gaussian_filter1d
from scipy.special import legendre




# =============================================================================
# ESTIMATORS
# =============================================================================

def select_estimator(value):
    if value=="classic":
        return ClassicPeebles
    if value=="classic_nr":
        return ClassicPeeblesNoRandoms


@attrs.define
class ClassicPeebles(Estimator):
    def __attrs_post_init__(self):
        self._rd_mu_s = None
        self._rd_sigma_pi = None
        self._rr_mu_s = None
        self._rr_sigma_pi = None



    def xi_mu_s(self, mu_bins, s_bins, n_batches):

        # For DD perform histogram
        dd, mubin, sbin = _perform_histogram2d(
            alpha=self._dd_mu_s.mu,
            beta=self._dd_mu_s.s,
            alpha_bins=mu_bins,
            beta_bins=s_bins,
        )
        dr, _, _ = _perform_histogram2d(
            alpha=self._dr_mu_s.mu,
            beta=self._dr_mu_s.s,
            alpha_bins=mu_bins,
            beta_bins=s_bins,
        )


        xi_ = np.sum(dd, axis=0) / dr
        xi_ = xi_ - 1


        # counts_mean_jackknife, cov = _block_jackknife(
        #     var_=hist2d, n_blocks=n_batches
        # )

        # return xi_, cov, mubin, sbin
        return xi_, mubin, sbin

    def xi_mu_s_multiples(self, n, s_bins, mu_bins, n_batches=10):
        xi, mubin, sbin = self.xi_mu_s(
            mu_bins=mu_bins, s_bins=s_bins, n_batches=n_batches
        )
        return _xi_s_multipoles(xi=xi, s_bins=sbin, mu_bin=mubin, n=n)

    def xi_sigma_pi(self, sigma_bins, pi_bins, n_batches):


        # For DD perform histogram
        dd, sigmabin, pibin = _perform_histogram2d(
            alpha=self._dd_sigma_pi.sigma,
            beta=self._dd_sigma_pi.pi,
            alpha_bins=sigma_bins,
            beta_bins=pi_bins,
        )


        dr, _, _ = _perform_histogram2d(
            alpha=self._dr_sigma_pi.sigma,
            beta=self._dr_sigma_pi.pi,
            alpha_bins=sigma_bins,
            beta_bins=pi_bins,
        )


        # counts_mean_jackknife, cov = _block_jackknife(
        #     var_=hist2d, n_blocks=n_batches
        # )

        # Build xi estimator:
        xi_ = np.sum(dd, axis=0) / dr
        xi_ = xi_ - 1
        # return xi_, cov, sigmabin, pibin
        return xi_, sigmabin, pibin
    


@attrs.define
class ClassicPeeblesNoRandoms(ClassicPeebles):

    _dr_factor = attrs.field()

    def __attrs_post_init__(self):
        super().__attrs_post_init__()
        self.dr_mu_s = None
        self.dr_sigma_pi = None

    @property
    def dr_factor(self):
        return self._dr_factor

    def xi_mu_s(self, mu_bins, s_bins, n_batches):


        # For DD perform histogram
        dd, mubin, sbin = _perform_histogram2d(
            alpha=self._dd_mu_s.mu,
            beta=self._dd_mu_s.s,
            alpha_bins=mu_bins,
            beta_bins=s_bins,
        )

        dr = _get_dr(
            map_="mu _s",
            factor=self.dr_factor,
            alpha_bins=mu_bins,
            beta_bins=s_bins
            )
        
        xi_ = np.sum(dd, axis=0) / dr
        xi_ = xi_ - 1

        return xi_, mubin, sbin
    
    def xi_sigma_pi(self, sigma_bins, pi_bins, n_batches):


        # For DD perform histogram
        dd, sigmabin, pibin = _perform_histogram2d(
            alpha=self._dd_sigma_pi.sigma,
            beta=self._dd_sigma_pi.pi,
            alpha_bins=sigma_bins,
            beta_bins=pi_bins,
        )

        dr = _get_dr(
            map_="sigma_pi",
            factor=self.dr_factor,
            alpha_bins=sigma_bins,
            beta_bins=pi_bins
            )
        
        xi_ = np.sum(dd, axis=0) / dr
        xi_ = xi_ - 1

        return xi_, sigmabin, pibin


# =============================================================================
# UTILS
# =============================================================================

def _calculate_spherical_shell_volume_using_bins(bins):
    """Calculate the volume of a diferential spherical shell using radial bins.

    dV = 4 pi r^2 dr
    """



def _get_dr(map_, factor, alpha_bins, beta_bins):
    """Calculates DR, based on bins.

    Parameters
    ----------
        map_: str , [mu_s, sigma_pi]
            Mapping selection
        n_box : int
            Number of tracers in the box (len(box))
        box_volume : float
            Volume of the box (box.size()**3)
        n_voids : int
            Number of voids
        alpha_bins : numpy.ndarray
        beta_bins : numpy.ndarray
    Returns
    -------
        dr : numpy.ndarray
    """

    if map_ == "mu_s":
        mu = alpha_bins[1:] - alpha_bins[:-1]
        rad3 = (beta_bins**3)[1:] - (beta_bins**3)[:-1]
        dr = 2 * 2 * np.pi * (1 / 3) * np.outer(mu, rad3)

    if map_ == "sigma_pi":
        sigma = (alpha_bins**2)[1:] - (alpha_bins**2)[:-1]
        pi = beta_bins[1:] - beta_bins[:-1]
        dr = 2 * 2 * np.pi * np.outer(sigma, pi)

    return factor * dr

def _simpson_integration(x, y):

    # Integration
    area_simpson = simpson(
        y=y, x=x
    )  # Better for smooth data with even spacing

    # Error
    # x = bin centers or edges, y = histogram values
    h = np.mean(np.diff(x))
    # Smooth y to reduce noise before differentiating
    y_smooth = gaussian_filter1d(y, sigma=1.0)
    f4 = np.gradient(
        np.gradient(np.gradient(np.gradient(y_smooth, x), x), x), x
    )
    f4_max = np.max(np.abs(f4))

    # Simpson's rule error estimate
    error_simpson = (x[-1] - x[0]) * h**4 * f4_max / 180
    return area_simpson, error_simpson


def _xi_s_multipoles(xi, mu_bin, s_bin, n):

    # Elaborate mu bins
    mu_mids = 0.5 * (mu_bin[1:] + mu_bin[:-1])

    # Set legendre polinomial of n degree
    pol = legendre(n)

    # Elaborate weihgts for the sum
    # weights = (2 * n + 1) * pol(mu_mids) * dmus
    weights = (2 * n + 1) * pol(mu_mids)

    # Perform integration
    # mpols = np.sum((xi.T*weights).T, axis=0)
    mpols = (xi.T * weights).T

    # Now perform integration on each row:
    integration_full_out = np.array(
        [_simpson_integration(x=mu_mids, y=y) for y in mpols.T]
    )

    integration_value = integration_full_out.T[0]
    integration_error = integration_full_out.T[1]

    # Calculate mids of s coordinates
    s_mids = 0.5 * (s_bin[1:] + s_bin[:-1])

    return integration_value, s_mids, integration_error

def _perform_histogram2d(alpha, beta, alpha_bins, beta_bins):
    # each xy_alpha_beta_counts has a list of (N,2) arrays (alpha, beta):
    # (mu,s) or (sigma, pi)
    # Here N = number of voids
    """Calculates histogram2d for a given void
    Parameters
    ----------
        xy_alpha_beta_counts : list
            List of (alpha, beta) coordinates for each void. The list has
            length of N, where N is the number of voids
    Returns
    -------
        hist2d, abin, bbin : tuple
        hist2d : List of 2d histograms for each of the N voids.
        abin : np.ndarray of alpha coordinates bins
        bbin : np.ndarray of beta coordinates bins
    """

    hist2d = []
    for a, b in zip(alpha, beta):
        h, abin, bbin = np.histogram2d(
            x=a,
            y=b,
            bins=[alpha_bins, beta_bins],
            range=[(np.min(a), np.max(a)), (np.min(b), np.max(b))],
        )
        hist2d.append(h)
    return hist2d, abin, bbin