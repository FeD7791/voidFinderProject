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
from itertools import chain


import attrs

import numpy as np

from scipy.special import legendre

from tqdm import tqdm


from .estimator_abc import Estimator
from ....utils import format_outputs, statistics


# =============================================================================
# ESTIMATORS
# =============================================================================


def select_estimator(value):
    """
    Select and return a concrete void-galaxy cross-correlation estimator.

    Parameters
    ----------
    estimator_type : str
        Type of estimator to select ('classic_peebles',
        'peebles_hauser_fixed_scale', etc.).
    **kwargs :
        Additional keyword arguments passed to the estimator constructor.

    Returns
    -------
    Estimator
        Concrete instance of a subclass of Estimator.
    """
    if value == "classic":
        return ClassicPeebles


@attrs.define
class ClassicPeebles(Estimator):
    """
    Classic Peebles estimator for void-galaxy cross-correlation.

    Attributes
    ----------
    Inherits all pair count and plotting properties from Estimator ABC.
    """

    def xi_mu_s(self, mu_bins, s_bins, n_batches):
        """
        Compute the xi(mu, s) correlation function using the classic Peebles \
        method.

        Returns
        -------
        array-like
            Correlation function in (mu, s) bins.
        """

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

        return xi_, mubin, sbin

    def xi_s_multipoles(self, n, s_bins, mu_bins, n_batches=10):
        """
        Compute the multipoles of xi(s) using the classic Peebles method.

        Returns
        -------
        dict
            Multipole order keys with corresponding xi(s) arrays.
        """
        xi, mubin, sbin = self.xi_mu_s(
            mu_bins=mu_bins, s_bins=s_bins, n_batches=n_batches
        )
        return _xi_s_multipoles(xi=xi, s_bins=sbin, mu_bin=mubin, n=n)

    def xi_sigma_pi(self, sigma_bins, pi_bins, n_batches):
        """
        Compute the xi(sigma, pi) correlation function using the classic \
        Peebles method.

        Returns
        -------
        array-like
            Correlation function in (sigma, pi) bins.
        """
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

        # Build xi estimator:
        xi_ = np.sum(dd, axis=0) / dr
        xi_ = xi_ - 1

        return xi_, sigmabin, pibin


@attrs.define
class PeeblesHauserFixedScale(ClassicPeebles):
    """
    Peebles-Hauser estimator using fixed radial bins.

    Provides methods to compute correlation functions for voids with \
    a fixed radial scaling.
    """

    _n_tracers_div_rho_med = attrs.field()

    @property
    def n_tracers_div_rho_med(self):
        """
        Compute the number of tracers normalized by the mean density.

        Returns
        -------
        array-like
            Normalized number of tracers per bin.
        """
        return self._n_tracers_div_rho_med

    def xi_mu_s(self, mu_bins, s_bins, s_range=[0, 1]):
        """
        Compute the xi(mu, s) correlation function.

        Returns
        -------
        array-like
            Correlation function in (mu, s) bins.
        """

        mu = np.concatenate(self._dd_mu_s.mu)
        s = np.concatenate(self._dd_mu_s.s)

        dd, mu_bins_, s_bins_ = np.histogram2d(
            x=mu, y=s, bins=[mu_bins, s_bins], range=[[-1, 1], s_range]
        )

        dr = _get_dr(
            map_="mu_s",
            factor=self._n_tracers_div_rho_med,
            alpha_bins=mu_bins_,
            beta_bins=s_bins_,
        )
        xi_ = dd / dr
        xi_ = xi_ - 1


        return format_outputs.Namespace(
            xi=xi_, mu_bins=mu_bins_, s_bins=s_bins_
        )

    def xi_sigma_pi(
        self, sigma_bins, pi_bins, sigma_range=[0, 1], pi_range=[0, 1]
    ):
        """
        Compute the xi(sigma, pi) correlation function.

        Returns
        -------
        array-like
            Correlation function in (sigma, pi) bins.
        """
        sigma = np.concatenate(self._dd_sigma_pi.sigma)
        pi = np.concatenate(self._dd_sigma_pi.pi)

        dd, sigma_bins_, pi_bins_ = np.histogram2d(
            x=sigma,
            y=pi,
            bins=[sigma_bins, pi_bins],
            range=[sigma_range, pi_range],
        )

        dr = _get_dr(
            map_="sigma_pi",
            factor=self._n_tracers_div_rho_med,
            alpha_bins=sigma_bins_,
            beta_bins=pi_bins_,
        )

        xi_ = dd / dr
        xi_ = xi_ - 1

        return format_outputs.Namespace(
            xi=xi_, sigma_bins=sigma_bins_, pi_bins=pi_bins_
        )

    def _cov(self, n, s_bins, mu_bins, n_batches, s_range=[0, 1]):

        # mu_list and s_list are lists of mu,s values for each void.
        # Split this lists based on n_batches
        mu_split = statistics.split_list(lst=self._dd_mu_s.mu, n=n_batches)
        s_split = statistics.split_list(lst=self._dd_mu_s.s, n=n_batches)

        xi_s_values = []
        for i in tqdm(np.arange(n_batches)):

            mu_ = np.concatenate(
                list(chain.from_iterable(mu_split[:i] + mu_split[i + 1 :]))
            )
            s_ = np.concatenate(
                list(chain.from_iterable(s_split[:i] + s_split[i + 1 :]))
            )
            dd, mu_bins_, s_bins_ = np.histogram2d(
                x=mu_, y=s_, bins=[mu_bins, s_bins], range=[[0, 1], s_range]
            )

            dr = _get_dr(
                map_="mu_s",
                factor=self._n_tracers_div_rho_med,
                alpha_bins=mu_bins_,
                beta_bins=s_bins_,
            )

            xi_ = dd / dr
            xi_ = xi_ - 1
            xi_s, _, _ = _xi_s_multipoles(
                xi=xi_, s_bin=s_bins_, mu_bin=mu_bins_, n=n, dim=1
            )
            xi_s_values.append(xi_s)

        xi_s_values = np.array(xi_s_values)
        xi_s_mean = np.mean(xi_s_values, axis=0)

        # shape = n_batches x n_bins
        xi_s_minus_mean = xi_s_values - xi_s_mean

        multipoles_matrix = []
        for xs_mean in xi_s_minus_mean:
            multipoles_matrix.append(np.outer(xs_mean, xs_mean))

        cov = ((n_batches - 1) / n_batches) * np.sum(multipoles_matrix, axis=0)

        return cov

    def xi_s_multipoles(
        self, n, s_bins, mu_bins, s_range=[0, 1], n_batches=10
    ):
        """
        Compute the multipoles of xi(s).

        Returns
        -------
        dict
            Multipole order keys with corresponding xi(s) arrays.
        """

        out = self.xi_mu_s(mu_bins=mu_bins, s_bins=s_bins, s_range=s_range)

        integration_value, s_mids, integration_error = _xi_s_multipoles(
            xi=out.xi, s_bin=out.s_bins, mu_bin=out.mu_bins, n=n, dim=1
        )
        # cov = self._cov(
        #     n=n,
        #     s_bins=s_bins,
        #     mu_bins=mu_bins,
        #     n_batches=n_batches,
        #     s_range=s_range,
        # )
        return format_outputs.Namespace(
            s=s_mids, xi_s=integration_value,
            # cov=cov
        )


@attrs.define
class PeeblesHauserScaledRadius(ClassicPeebles):
    """
    Peebles-Hauser estimator using scaled radial bins.

    Provides methods to compute correlation functions for voids scaled
    by their individual radii.
    """

    _dr_factor = attrs.field()
    _radius = attrs.field()

    @property
    def dr_factor(self):
        """
        Compute the DR normalization factor for scaled radii.

        Returns
        -------
        array-like
            Normalization factor for each void bin.
        """
        return self._dr_factor

    def xi_mu_s(self, mu_bins, s_bins, mu_range=[-1, 1], s_range=[0, 1]):
        """
        Compute the xi(mu, s) correlation function with scaled-radius bins.

        Returns
        -------
        array-like
            Correlation function in (mu, s) bins.
        """
        # For DD perform histogram

        dd, mubin, sbin = _perform_histogram2d(
            alpha=self._dd_mu_s.mu,
            beta=self._dd_mu_s.s,
            alpha_bins=mu_bins,
            beta_bins=s_bins,
            a_range=mu_range,
            b_range=s_range,
            rad=self._radius,
        )

        dr = []
        for mu_, s_ in zip(mubin, sbin):
            dr.append(
                _get_dr(
                    map_="mu_s",
                    factor=self.dr_factor,
                    alpha_bins=mu_,
                    beta_bins=s_,
                )
            )

        xi_ = [dd_ / dr_ for dd_, dr_ in zip(dd, dr)]

        xi_ = np.sum(xi_, axis=0)
        xi_ = xi_ - 1

        return format_outputs.Namespace(xi=xi_, mu_bins=mubin, s_bins=sbin)

    def xi_sigma_pi(
        self, sigma_bins, pi_bins, sigma_range=[0, 1], pi_range=[0, 1]
    ):
        """
        Compute the xi(sigma, pi) correlation function with scaled-radius bins.

        Returns
        -------
        array-like
            Correlation function in (sigma, pi) bins.
        """
        # For DD perform histogram
        dd, sigmabin, pibin = _perform_histogram2d_sigmapi(
            alpha=self._dd_sigma_pi.sigma,
            beta=self._dd_sigma_pi.pi,
            alpha_bins=sigma_bins,
            beta_bins=pi_bins,
            a_range=sigma_range,
            b_range=pi_range,
            rad=self._radius,
        )

        dr = []
        for sig_, pi_ in zip(sigmabin, pibin):
            dr.append(
                _get_dr(
                    map_="sigma_pi",
                    factor=self.dr_factor,
                    alpha_bins=sig_,
                    beta_bins=pi_,
                )
            )

        xi_ = [dd_ / dr_ for dd_, dr_ in zip(dd, dr)]

        xi_ = np.sum(xi_, axis=0)
        xi_ = xi_ - 1

        return format_outputs.Namespace(
            xi=xi_, sigma_bins=sigmabin, pi_bins=pibin
        )

    def xi_s_multipoles(
        self, n, s_bins, mu_bins, mu_range=[-1, 1], s_range=[0, 1]
    ):
        """
        Compute the multipoles of xi(s) for scaled-radius bins.

        Returns
        -------
        dict
            Multipole order keys with corresponding xi(s) arrays.
        """

        out = self.xi_mu_s(
            mu_bins=mu_bins, s_bins=s_bins, mu_range=mu_range, s_range=s_range
        )

        integration_value, s_mids, integration_error = _xi_s_multipoles(
            xi=out.xi, s_bin=out.s_bins, mu_bin=out.mu_bins, n=n, dim=2
        )
        return format_outputs.Namespace(xi_s=integration_value, s_mids=s_mids)


# =============================================================================
# UTILS
# =============================================================================


def _get_dr(map_, factor, alpha_bins, beta_bins):
    """Calculate DR, based on bins.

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
        # dr = 2 * 2 * np.pi * (1 / 3) * np.outer(mu, rad3)
        dr = 2 * np.pi * (1 / 3) * np.outer(mu, rad3)

    if map_ == "sigma_pi":
        sigma = (alpha_bins**2)[1:] - (alpha_bins**2)[:-1]
        pi = beta_bins[1:] - beta_bins[:-1]
        dr = 2 * np.pi * np.outer(sigma, pi)

    return factor * dr


def _xi_s_multipoles(xi, mu_bin, s_bin, n, dim):

    # Elaborate mu bins
    if dim == 2:
        mu_mids = 0.5 * (mu_bin[:, 1:] + mu_bin[:, :-1])
        mu_mids = mu_mids[0]

        dmu = (mu_bin[:, 1:] - mu_bin[:, :-1])[0]

        s_mids = 0.5 * (s_bin[:, 1:] + s_bin[:, :-1])
        s_mids = s_mids[0]
    if dim == 1:
        mu_mids = 0.5 * (mu_bin[1:] + mu_bin[:-1])
        dmu = mu_bin[1:] - mu_bin[:-1]
        s_mids = 0.5 * (s_bin[1:] + s_bin[:-1])

    # Set legendre polinomial of n degree
    pol = legendre(n)

    xi_l_s = xi * (dmu * pol(mu_mids))[:, None]

    xi_l_s = ((2 * n + 1) / 2) * np.sum(xi_l_s, axis=0)

    integration_error = None

    return xi_l_s, s_mids, integration_error


def _perform_histogram2d(
    alpha, beta, alpha_bins, beta_bins, a_range, b_range, rad
):
    # each xy_alpha_beta_counts has a list of (N,2) arrays (alpha, beta):
    # (mu,s) or (sigma, pi)
    # Here N = number of voids
    """Calculate histogram2d for a given void.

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
    a_range = np.array(a_range)
    b_range = np.array(b_range)
    a_range = np.array([a_range * 1 for r in rad])
    b_range = np.array([b_range * r for r in rad])

    hist2d = []
    abins = []
    bbins = []
    for a, b, ar, br in zip(alpha, beta, a_range, b_range):
        h, abin, bbin = np.histogram2d(
            x=a,
            y=b,
            bins=[alpha_bins, beta_bins],
            # range=[(np.min(a), np.max(a)), (np.min(b), np.max(b))],
            range=[(ar[0], ar[1]), (br[0], br[1])],
        )
        hist2d.append(h)
        abins.append(abin)
        bbins.append(bbin)

    return hist2d, np.array(abins), np.array(bbins)


def _perform_histogram2d_sigmapi(
    alpha, beta, alpha_bins, beta_bins, a_range, b_range, rad
):
    # each xy_alpha_beta_counts has a list of (N,2) arrays (alpha, beta):
    # (mu,s) or (sigma, pi)
    # Here N = number of voids
    """Calculate histogram2d for a given void.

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
    a_range = np.array(a_range)
    b_range = np.array(b_range)
    a_range = np.array([a_range * r for r in rad])
    b_range = np.array([b_range * r for r in rad])

    hist2d = []
    abins = []
    bbins = []

    for a, b, ar, br in zip(alpha, beta, a_range, b_range):
        h, abin, bbin = np.histogram2d(
            x=a,
            y=b,
            bins=[alpha_bins, beta_bins],
            range=[(ar[0], ar[1]), (br[0], br[1])],
        )
        hist2d.append(h)
        abins.append(abin)
        bbins.append(bbin)
    return hist2d, np.array(abins), np.array(bbins)
