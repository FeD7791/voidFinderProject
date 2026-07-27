#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# IMPORTS
# =============================================================================
from collections.abc import Iterable

import attrs

import numpy as np

import scipy


from . import vgcf_plot
from ....utils import format_outputs, validators
from .environment_analyzer import GridProfile, apply_smoothing



# =============================================================================
# VOID-GALAXY CROSS CORRELATION FUNCTION
# =============================================================================

def interface(counts, box, void_radius):
    return VoidGalaxyCrossCorrFunc(
        mu_s=counts.mu_s(void_radius=void_radius),
        sigma_pi=counts.sigma_pi(void_radius=void_radius),


        box_mean_density=box.rho_med_,
        void_radius=void_radius,
        distance_unit=str(box.x.unit)
        )




@attrs.define(repr=False)
class VoidGalaxyCrossCorrFunc:
    _mu_s:list = attrs.field() # This is coordinates.MuS
    _sigma_pi:list = attrs.field() # This is coordinates.SigmaPi
    _box_mean_density:float = attrs.field()
    _void_radius:np.ndarray = attrs.field()
    _distance_unit:str = attrs.field()

    # Plot accessor
    plot: "vgcf_plot.VGCFEstimatorPlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: vgcf_plot.VGCFEstimatorPlotter(self), takes_self=True
        ),
    )

    def __repr__(self):
        """
        Return formatted string representation.

        Returns
        -------
        str
            Formatted representation of the velocity profile instance.
        """
        repr = format_outputs.repr(self_class=self)
        return repr
    

    def _index_handler(self, index):
        if index is None:
            index = np.arange(0, len(self._void_radius), 1)
        else:
            validators.isinstance_of(value=index, obj=Iterable, name="index")
            validators.array_dtype_validator(
                array=index, dtype=np.integer, name="index")
        return index


    def xi_mu_s(
        self,
        mu_bins,
        s_bins,
        rv=False,
        gaussian_sigma=0.01,
        index=None
        ):

        # 1. Validate bins are Iterables
        validators.isinstance_of(value=mu_bins, obj=Iterable, name="mu_bins")
        validators.isinstance_of(value=s_bins, obj=Iterable, name="s_bins")


        mu = self._mu_s.mu()
        s = self._mu_s.s(rv=rv)
        void_radius = self._void_radius


        dd, mu_bins_, s_bins_ = stacked_histogram_2d(
            alpha=mu,
            beta=s,
            alpha_bins=mu_bins,
            beta_bins=s_bins,
            a_range=None,
            b_range=None,
        )
        
        # We will use this for latter to return the bins
        mu_bins = mu_bins_[0]
        s_bins = s_bins_[0]

        if rv:
            s_bins_ = s_bins_ * void_radius[:,None]


        # Get Data Random
        dr = [_dr(
            map_="mu_s",
            alpha_bins=mubin,
            beta_bins=sbin,
            box_mean_density=self._box_mean_density
            ) for mubin, sbin in zip(mu_bins_, s_bins_)]
        
        xi_single = (np.stack(dd) / np.stack(dr))
        # Filter by index

        xi_single = xi_single[self._index_handler(index)]
        xi_stacked = np.mean(xi_single, axis=0)

        return format_outputs.Namespace(
                xi_single=xi_single -1,
                xi_stacked=scipy.ndimage.gaussian_filter(
                    xi_stacked -1,
                    sigma=gaussian_sigma
                    ),
                mu_bins=mu_bins, s_bins=s_bins
            )
    
    def xi_sigma_pi(
        self,
        sigma_bins,
        pi_bins,
        rv=False,
        index=None,
        gaussian_sigma=0.0
        ):

        # 1. Validate bins are Iterables
        validators.isinstance_of(value=sigma_bins, obj=Iterable, name="sigma_bins")
        validators.isinstance_of(value=pi_bins, obj=Iterable, name="pi_bins")

        sigma = self._sigma_pi.sigma(rv=rv)
        pi = self._sigma_pi.pi(rv=rv)
        void_radius = self._void_radius



        dd, sigma_bins_, pi_bins_ = stacked_histogram_2d(
            alpha=sigma,
            beta=pi,
            alpha_bins=sigma_bins,
            beta_bins=pi_bins,
            a_range=None,
            b_range=None,
        )

        # We will use this for latter to return the bins
        sigma_bins = sigma_bins_[0]
        pi_bins = pi_bins_[0]

        if rv:
            sigma_bins_ = sigma_bins_ * void_radius[:,None]
            pi_bins_ = pi_bins_ * void_radius[:,None]

        # Get Data Random
        dr = [_dr(
            map_="sigma_pi",
            alpha_bins=sigmabin,
            beta_bins=pibin,
            box_mean_density=self._box_mean_density
            ) for sigmabin, pibin in zip(sigma_bins_, pi_bins_)]
        
        xi_single = (np.stack(dd) / np.stack(dr))
        xi_single = xi_single[self._index_handler(index)]
        xi_stacked = np.mean(xi_single, axis=0)

        return format_outputs.Namespace(
                xi_single=xi_single -1,
                xi_stacked=scipy.ndimage.gaussian_filter(
                    xi_stacked -1,
                    sigma=gaussian_sigma
                    ),
                sigma_bins=sigma_bins,
                pi_bins=pi_bins
            )
    
    def xi_s_multipoles(
        self, n, s_bins, mu_bins, rv=False,
        gaussian_sigma=0.01, g_sigma_1d=0.1, index=None
    ):
        """
        Compute the multipoles of xi(s) for scaled-radius bins.

        Returns
        -------
        dict
            Multipole order keys with corresponding xi(s) arrays.
        """

        # 1. Validate bins are Iterables
        validators.isinstance_of(value=mu_bins, obj=Iterable, name="mu_bins")
        validators.isinstance_of(value=s_bins, obj=Iterable, name="s_bins")

        out = self.xi_mu_s(
            mu_bins=mu_bins,
            s_bins=s_bins,
            rv=rv,
            gaussian_sigma=gaussian_sigma,
            index=index
        )

        integration_value, s_mids = _xi_s_multipoles(
            xi=out.xi_stacked, s_bin=out.s_bins, mu_bin=out.mu_bins, n=n
        )

        integration_value = scipy.ndimage.gaussian_filter1d(
            integration_value, sigma=g_sigma_1d
        )
        return format_outputs.Namespace(xi_s=integration_value, s=s_mids)
    
    def grid_interface(self, grid, rv, s_bins, mu_bins, multipole_index, **kwargs):
        return GridXiMultipoles(
            # Mandatory
            grid=grid,
            bins=s_bins,
            profile=self,
            # Particular
            s_bins=s_bins,
            mu_bins=mu_bins,
            distance_unit=self._distance_unit,
            n=multipole_index,
            gaussian_sigma=0.01,
            g_sigma_1d=0.01,
            rv=rv,
        )


@attrs.define
class GridXiMultipoles(GridProfile):
    _s_bins:np.ndarray = attrs.field()
    _mu_bins:np.ndarray = attrs.field()
    _distance_unit:str = attrs.field()
    _n:int = attrs.field()
    _gaussian_sigma:float = attrs.field()
    _g_sigma_1d:float = attrs.field()
    _rv:bool = attrs.field()

    def profile(
        self,
        mean_density_range,
        void_radius_range,
        n_min_elements,
        sigma=0.6,
        ):

        params = self._grid.get_index(
                radius_range=void_radius_range,
                delta_range=mean_density_range,
                n_min_elements=n_min_elements
                )

        multipoles_matrix = []
        for idx in params.index:
            profile = self._profile.xi_s_multipoles(
                n=self._n,
                s_bins=self._s_bins,
                mu_bins=self._mu_bins, rv=self._rv,
                gaussian_sigma=self._gaussian_sigma,
                g_sigma_1d=self._g_sigma_1d,
                index=idx
            )
            multipoles_matrix.append(profile.xi_s)


        return format_outputs.Namespace(
        profiles=apply_smoothing(matrices=multipoles_matrix, sigma=sigma),
        radial_bins=self._bins, # TODO This parameter is unused
        grid_radius_mids=params.radius_mids,
        grid_mean_dens_mids=params.mean_density_mids
        )






# =============================================================================
# UTILS
# =============================================================================



def _dr(map_, alpha_bins, beta_bins, box_mean_density):
    """Calculate DR, based on bins.

    Parameters
    ----------
        map_: str , [mu_s, sigma_pi]
            Mapping selection
        n_box : int
            Number of tracers in the box (len(box))
        box_volume : float
            Volume of the box (box.size**3)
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

    return box_mean_density * dr

def _xi_s_multipoles(xi, mu_bin, s_bin, n):

    mu_mids = 0.5 * (mu_bin[1:] + mu_bin[:-1])
    dmu = mu_bin[1:] - mu_bin[:-1]
    s_mids = 0.5 * (s_bin[1:] + s_bin[:-1])


    # Set legendre polinomial of n degree
    pol = scipy.special.legendre(n)

    xi_l_s = xi * (dmu * pol(mu_mids))[:, None]

    xi_l_s = ((2 * n + 1) / 2) * np.sum(xi_l_s, axis=0)


    return xi_l_s, s_mids

def stacked_histogram_2d(alpha, beta, alpha_bins, beta_bins, a_range, b_range):
    
    if a_range is None and b_range is None:
        range_ = None
    else:
        range_ = [(a_range[0], a_range[1]), (b_range[0], b_range[1])]

    hist2d = []
    abins = []
    bbins = []

    for a, b in zip(alpha, beta):
        h, abin, bbin = np.histogram2d(
            x=a,
            y=b,
            bins=[alpha_bins, beta_bins],
            range=range_,
        )
        hist2d.append(h)
        abins.append(abin)
        bbins.append(bbin)

    return hist2d, np.array(abins), np.array(bbins)


def histogram2d(alpha, beta, alpha_bins, beta_bins, a_range, b_range, rad):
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
            # range=[(np.min(a), np.max(a)), (np.min(b), np.max(b))],
            range=[(ar[0], ar[1]), (br[0], br[1])],
        )
        hist2d.append(h)
        abins.append(abin)
        bbins.append(bbin)

    return hist2d, np.array(abins), np.array(bbins)


def volume_per_bins(map_, factor, alpha_bins, beta_bins):
    """Calculates DR, based on bins.

    Parameters
    ----------
        map_: str , [mu_s, sigma_pi]
            Mapping selection
        n_box : int
            Number of tracers in the box (len(box))
        box_volume : float
            Volume of the box (box.size**3)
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
        dr = 2 * np.pi * np.outer(sigma, pi)

    return factor * dr


def dot_product_2d(arr1, arr2):
    """Performs dot product to a list of 2D numpy.ndarray rowwise.
    Parameters
    ----------
        arr1 : list
            List of arrays of shape (n,3).

        arr2 : list
            List of arrays of shape (n,3).
    Returns
    -------
        dot_product : list
            List of arrays of shape (n,).
    """

    dot_product = [single_2d_dot_product(a1, a2) for a1, a2 in zip(arr1, arr2)]

    return dot_product


def single_2d_dot_product(arr1, arr2):
    """Perform dot product to two 2D numpy.ndarray rowwise."""
    return np.einsum("ij,ij->i", arr1, arr2)



