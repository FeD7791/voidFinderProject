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

"""Bins module."""


# =============================================================================
# IMPORTS
# =============================================================================

from collections.abc import Iterable


import attrs

import numpy as np


from ..utils import format_outputs, validators




# =============================================================================
# METHODS
# =============================================================================


@attrs.define
class BinArray:
    values: Iterable | None = attrs.field(default=None)

    @property
    def mids(self):
        return 0.5 * (self.values[1:] + self.values[:-1])
    
    @property
    def mids2d(self):
        validators.is_iterable(obj=self.values, length=2)
        return np.outer(self.values[0].mids, self.values[1].mids)

    @property
    def diff(self):
        return np.diff(self.values)
    
    @property
    def linear_volume(self):
        if self.values is not None:
            bins = self.values
            dr = bins[1:] ** 3 - bins[:-1] ** 3
            volumes = (4 / 3) * np.pi * dr
            return volumes
        else:
            return None
    
    @property
    def cylindrical_volume(self):
        validators.is_iterable(obj=self.values, length=2)
        if self.values is not None:
            sigma_bins = self.values[0].values
            pi_bins = self.values[1].values

            sigma = (sigma_bins**2)[1:] - (sigma_bins**2)[:-1]
            pi = pi_bins[1:] - pi_bins[:-1]
            vol =  2 * np.pi * np.outer(sigma, pi)
            return vol
        else:
            return None
        
    @property
    def spherical_volume(self):
        validators.is_iterable(obj=self.values, length=2)
        if self.values is not None:
            mu_bins = self.values[0].values
            s_bins = self.values[1].values
            mu = mu_bins[1:] - mu_bins[:-1]
            rad3 = (s_bins**3)[1:] - (s_bins**3)[:-1]
            vol = 2 * np.pi * (1 / 3) * np.outer(mu, rad3)
            return vol
        else:
            return None

    
    def rv_linear_volume(self, radius):
        radius = np.asarray(radius)
        return np.sum(radius[:, None]**3 * self.linear_volume[None, :], axis=0)

    
    def rv_spherical_volume(self, radius):
        """shape: (n_voids, n_mu_bins, n_s_bins)"""
        radius = np.asarray(radius)
        return np.sum(
            radius[:, None, None]**3 * self.spherical_volume[None, :, :],
            axis=0
            )
    
    def rv_cylindrical_volume(self, radius):
        """shape: (n_voids, n_sigma_bins, n_pi_bins)"""
        radius = np.asarray(radius)
        return np.sum(
            radius[:, None, None]**3 * self.cylindrical_volume[None, :, :],
            axis=0
        )

    def __array__(self, dtype=None):
        return np.asarray(self.values, dtype=dtype)

    def __getitem__(self, item):
        return self.values[item]

    def __len__(self):
        return len(self.values) if self.values is not None else 0

    def __repr__(self):
        return repr(self.values)

    
    
def bin_array_converter(value):
    """Preserve value as None an only transform if value is not None."""
    return None if value is None else BinArray(value)



class BinsProperties(format_outputs.Namespace):

    def __setattr__(self, name, value):
        validators.isinstance_of(value=value, obj=BinArray | np.ndarray | list | tuple)

        super().__setattr__(
            name, value if isinstance(value, BinArray) else BinArray(value)
        )

    def __len__(self):
        values = list(vars(self).values())
        return len(values[0]) if values else 0

    def __repr__(self):
        return format_outputs.repr(self_class=self)


@attrs.define
class BinsScheeme:
    """
    Container for bin definitions used in void statistics and related
    correlation function computations.

    This class stores different binning schemes (radial, angular, and grid-\
    based)
    and provides convenience properties to compute bin volumes and midpoints.

    Parameters
    ----------
    radial_bins : numpy.ndarray
        1D array of radial bin edges (shape: N+1). Used for spherically\
        averaged statistics.
    
    mu_s_bins : tuple of numpy.ndarray
        Tuple ``(mu_bins, s_bins)`` where:
        - mu_bins : cosine of the angle bin edges (shape: M+1)
        - s_bins : radial separation bin edges (shape: K+1)
    
    sigma_pi_bins : tuple of numpy.ndarray
        Tuple ``(sigma_bins, pi_bins)`` where:
        - sigma_bins : transverse separation bin edges (shape: P+1)
        - pi_bins : line-of-sight separation bin edges (shape: Q+1)
    
    vsf_bins : numpy.ndarray
        1D array of bin edges for the Void Size Function (VSF).
    
    vef_bins : numpy.ndarray
        1D array of bin edges for the Void Ellipticity Function (VEF).
    
    grid_radius_bins : numpy.ndarray
        1D array of radial bin edges used in grid-based analyses.
    
    grid_mean_dens_bins : numpy.ndarray
        1D array of mean density bin edges used in grid-based analyses.

    Attributes
    ----------
    volume_bins_mu_s : numpy.ndarray
        2D array of bin volumes in (μ, s) space with shape (M, K), computed as:
        
        .. math::
            V_{ij} = \\frac{2\\pi}{3} (\\mu_{i+1} - \\mu_i) (s_{j+1}^3 - s_j^3)
    
    volume_bins_sigma_pi : numpy.ndarray
        2D array of bin volumes in (σ, π) space with shape (P, Q), computed as:
        
        .. math::
            V_{ij} = 2\\pi (\\sigma_{i+1}^2 - \\sigma_i^2)(\\pi_{j+1} - \\pi_j)
    
    volume_radial_bins : numpy.ndarray
        1D array of spherical shell volumes for each radial bin, computed as:
        
        .. math::
            V_i = \\frac{4\\pi}{3} (r_{i+1}^3 - r_i^3)
    
    mids_radial_bins : numpy.ndarray
        1D array of midpoints of the radial bins:
        
        .. math::
            r_i^{\\mathrm{mid}} = \\frac{r_{i+1} + r_i}{2}
    
    mids_grid_radius_bins : numpy.ndarray
        1D array of midpoints of the grid-based radial bins.

    Notes
    -----
    - All bin arrays are assumed to be monotonically increasing.
    - The volume computations assume cylindrical symmetry for (μ, s) and\
    (σ, π)
      coordinate systems.
    - The outer products used in volume calculations produce matrices where
      rows correspond to angular/transverse bins and columns to radial/line-\
      of-sight bins.
    """
    _radial_bins:np.ndarray = attrs.field(
        default=None, converter=bin_array_converter)
    _mu_s_bins:tuple | list | None = attrs.field(default=None)
    _sigma_pi_bins:tuple | list | None = attrs.field(default=None)
    _vsf_bins:np.ndarray = attrs.field(
        default=None, converter=bin_array_converter)
    _vef_bins:np.ndarray = attrs.field(
        default=None, converter=bin_array_converter)


    @property
    def radial_bins(self):
        return self._radial_bins
    @property
    def mu_s_bins(self):
        return self._mu_s_bins
    @property
    def sigma_pi_bins(self):
        return self._sigma_pi_bins
    @property
    def vsf_bins(self):
        return self._vsf_bins
    @property
    def vef_bins(self):
        return self._vef_bins


    def __attrs_post_init__(self):

        if self._mu_s_bins is not None:
            mu = BinArray(self._mu_s_bins[0])
            s = BinArray(self._mu_s_bins[1])
            self._mu_s_bins = BinArray((mu, s))

        if self._sigma_pi_bins is not None:
            sigma = BinArray(self._sigma_pi_bins[0])
            pi = BinArray(self._sigma_pi_bins[1])
            self._sigma_pi_bins = BinArray((sigma, pi))


    
    def __repr__(self):
        return format_outputs.repr(self_class=self)