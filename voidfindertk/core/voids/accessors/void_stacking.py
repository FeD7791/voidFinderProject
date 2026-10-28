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

"""Void Stacking profile."""

# =============================================================================
# IMPORTS
# =============================================================================
import time
import pickle
from collections.abc import Iterable
import pickle
from functools import wraps
from itertools import chain
import pathlib


import itertools

import attrs

from joblib import Parallel, delayed

import numpy as np

from numba import njit

from scipy.integrate import quad
import scipy
from scipy.interpolate import RegularGridInterpolator

from tqdm import tqdm

import matplotlib.pyplot as plt

import seaborn as sns

from .void_stacking_plotter import ProfilePlotter
from ..counters import counter_tools
from .environment_analyzer import RadiusDensityGrid
from ....utils import format_outputs, statistics, validators


# =============================================================================
# UTILS
# =============================================================================

import os
import psutil


def memory_profile(func):
    @wraps(func)
    def wrapper(*args, **kwargs):

        process = psutil.Process(os.getpid())

        mem_before = process.memory_info().rss / 1024**3

        result = func(*args, **kwargs)

        mem_after = process.memory_info().rss / 1024**3

        print(
            f"[MEM] {func.__name__}: "
            f"{mem_before:.2f} GB -> "
            f"{mem_after:.2f} GB "
            f"(Δ {mem_after - mem_before:+.2f} GB)"
        )

        return result

    return wrapper



def timing(func):
    @wraps(func)
    def wrapper(*args, **kwargs):
        start = time.perf_counter()
        result = func(*args, **kwargs)
        end = time.perf_counter()
        
        print(f"{func.__name__} took {end - start:.6f} seconds")
        return result
    
    return wrapper


def _none_arguments_helper(elements):
    args_ = []
    for arg in elements:
        if isinstance(arg, BinArray):
            args_.append(arg.values)
        else:
            args_.append(arg)
    return args_

def none_cheking(func):
    @wraps(func)
    def wrapper(*args, **kwargs):
        if any(x is None for x in _none_arguments_helper(elements=args)):
            return None
        if any(
            x is None for x in _none_arguments_helper(elements=kwargs.values())):
            return None
        else:
            return func(*args, **kwargs)
    return wrapper


# =============================================================================
# BINS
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
    _grid_radius_bins:np.ndarray = attrs.field(
        default=None, converter=bin_array_converter)
    _grid_mean_dens_bins:np.ndarray = attrs.field(
        default=None, converter=bin_array_converter)
    _grid_get_index_radius_bins:np.ndarray = attrs.field(
        default=None, converter=bin_array_converter)
    _grid_get_index_mean_dens_bins:np.ndarray = attrs.field(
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
    @property
    def grid_radius_bins(self):
        return self._grid_radius_bins
    @property
    def grid_mean_dens_bins(self):
        return self._grid_mean_dens_bins
    @property
    def grid_get_index_radius_bins(self):
        return self._grid_get_index_radius_bins
    @property
    def grid_get_index_mean_dens_bins(self):
        return self._grid_get_index_mean_dens_bins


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






# =============================================================================
# FUNCTIONS
# =============================================================================
@attrs.define(repr=False)
class UpdateCatalogProperties:
    _catalog_volume = attrs.field(init=False, default=None)
    _n_tracers = attrs.field(init=False, default=None)


    @property
    def catalog_volume(self):
        return self._catalog_volume
    @property
    def n_tracers(self):
        return self._n_tracers
    
    @property
    def catalog_mean_density(self):
        n_tracers = self._n_tracers
        catalog_volume = self._catalog_volume
        return n_tracers / catalog_volume
    
    def __repr__(self):
        return format_outputs.repr(self_class=self)
    
    def __attrs_post_init__(self):
        self._catalog_volume = np.float64(0.0)
        self._n_tracers = np.float64(0.0)
    
    def update(self, properties):
        self._catalog_volume = self._catalog_volume + properties.catalog_volume
        self._n_tracers = self._n_tracers + properties.n_tracers



@attrs.define(repr=False)
class UpdateGlobalProperties:
    # Init parameters
    _vsf_init = attrs.field(default=None)
    _vef_init = attrs.field(default=None)
    # Distributions
    _vsf_counts = attrs.field(init=False, default=None)
    _vef_counts = attrs.field(init=False, default=None)
    _vef_vsf_hist_counts = attrs.field(init=False, default=None)
    # Number of voids
    _n_voids = attrs.field(init=False, default=None)

    # Distribution properties
    @property
    def vsf_counts(self):
        return self._vsf_counts
    @property
    def vef_counts(self):
        return self._vef_counts
    @property
    def vef_vsf_hist_counts(self):
        return self._vef_vsf_hist_counts
    @property
    def n_voids(self):
        return self._n_voids

    
    def __repr__(self):
        return format_outputs.repr(self_class=self)
    
    def __attrs_post_init__(self):
        if self._vsf_init is not None:
            self._vsf_counts = np.zeros(self._vsf_init)
        if self._vef_init is not None:
            self._vef_counts = np.zeros(self._vef_init)
        if self._vsf_init is not None and self._vef_init is not None:
            self._vef_vsf_hist_counts = np.zeros(
                shape=(self._vsf_init, self._vef_init)
                )
        self._n_voids = np.float64(0.0)



    def update(self, properties):
        self._update_vsf_counts(properties.vsf_counts)
        self._update_vef_counts(properties.vef_counts)
        self._update_vef_vsf_hist_counts(properties.vef_vsf_hist_counts)
        self._n_voids = self._n_voids + properties.n_voids

    def _update_vef_counts(self, vef_counts:np.ndarray):
        if self._vef_counts is not None:
            self._vef_counts = self._vef_counts + vef_counts
    
    def _update_vsf_counts(self, vsf_counts:np.ndarray):
        if self._vsf_counts is not None:
            self._vsf_counts = self._vsf_counts + vsf_counts
    
    def _update_vef_vsf_hist_counts(
            self, vef_vsf_hist_counts):
        if self._vsf_init is not None and self._vef_init is not None:
            self._vef_vsf_hist_counts = (
                self._vef_vsf_hist_counts + vef_vsf_hist_counts)





@attrs.define(repr=False)
class UpdateProperties:

    # Init Parameters
    _length_init_parameter = attrs.field(default=None)
    _shape_mu_s_init_parameter = attrs.field(default=None)
    _shape_sigma_pi_init_parameter = attrs.field(default=None)


    # Update parameters
    _n_tracers = attrs.field(init=False, default=None) # Environment number of tracers
    _n_voids = attrs.field(init=False, default=None)
    _n_tracers_sigma_pi = attrs.field(init=False, default=None)
    _n_tracers_mu_s = attrs.field(init=False, default=None)

    # Observer Frame
    _obs_sum_rad_v = attrs.field(init=False, default=None)
    _obs_sum_vx = attrs.field(init=False, default=None)
    _obs_sum_vx_2 = attrs.field(init=False, default=None)
    _obs_sum_vy = attrs.field(init=False, default=None)
    _obs_sum_vy_2 = attrs.field(init=False, default=None)
    _obs_sum_vz = attrs.field(init=False, default=None)
    _obs_sum_vz_2 = attrs.field(init=False, default=None)

    # Void Frame
    _vf_sum_rad_v = attrs.field(init=False, default=None)
    _vf_sum_vx = attrs.field(init=False, default=None)
    _vf_sum_vx_2 = attrs.field(init=False, default=None)
    _vf_sum_vy = attrs.field(init=False, default=None)
    _vf_sum_vy_2 = attrs.field(init=False, default=None)
    _vf_sum_vz = attrs.field(init=False, default=None)
    _vf_sum_vz_2 = attrs.field(init=False, default=None)


    # Initialization Properties:
    @property
    def length_init_parameter(self):
        return self._length_init_parameter
    @property
    def shape_mu_s_init_parameter(self):
        return self._shape_mu_s_init_parameter
    @property
    def shape_sigma_pi_init_parameter(self):
        return self._shape_sigma_pi_init_parameter

    # Update parameters
    @property
    def n_tracers(self):
        return self._n_tracers
    @property
    def n_voids(self):
        return self._n_voids
    @property
    def n_tracers_sigma_pi(self):
        return self._n_tracers_sigma_pi
    @property
    def n_tracers_mu_s(self):
        return self._n_tracers_mu_s
    
    # Observer Frame Properties
    @property
    def obs_sum_rad_v(self):
        return self._obs_sum_rad_v
    @property
    def obs_sum_vx(self):
        return self._obs_sum_vx
    @property
    def obs_sum_vx_2(self):
        return self._obs_sum_vx_2
    @property
    def obs_sum_vy(self):
        return self._obs_sum_vy
    @property
    def obs_sum_vy_2(self):
        return self._obs_sum_vy_2
    @property
    def obs_sum_vz(self):
        return self._obs_sum_vz
    @property
    def obs_sum_vz_2(self):
        return self._obs_sum_vz_2
    
    # Void Frame Properties
    @property
    def vf_sum_rad_v(self):
        return self._vf_sum_rad_v
    @property
    def vf_sum_vx(self):
        return self._vf_sum_vx
    @property
    def vf_sum_vx_2(self):
        return self._vf_sum_vx_2
    @property
    def vf_sum_vy(self):
        return self._vf_sum_vy
    @property
    def vf_sum_vy_2(self):
        return self._vf_sum_vy_2
    @property
    def vf_sum_vz(self):
        return self._vf_sum_vz
    @property
    def vf_sum_vz_2(self):
        return self._vf_sum_vz_2



    def __attrs_post_init__(self):
        """Main idea here is:
        All values are initialized as zero, those not updated will
        remain zero
        """
        if self._length_init_parameter is not None:
            self._n_tracers = np.zeros(self._length_init_parameter)

            self._vf_sum_vx = np.zeros(self._length_init_parameter)
            self._vf_sum_vy = np.zeros(self._length_init_parameter)
            self._vf_sum_vz = np.zeros(self._length_init_parameter)
            self._vf_sum_vx_2 = np.zeros(self._length_init_parameter)
            self._vf_sum_vy_2 = np.zeros(self._length_init_parameter)
            self._vf_sum_vz_2 = np.zeros(self._length_init_parameter)
            self._vf_sum_rad_v = np.zeros(self._length_init_parameter)

            self._obs_sum_vx = np.zeros(self._length_init_parameter)
            self._obs_sum_vy = np.zeros(self._length_init_parameter)
            self._obs_sum_vz = np.zeros(self._length_init_parameter)
            self._obs_sum_vx_2 = np.zeros(self._length_init_parameter)
            self._obs_sum_vy_2 = np.zeros(self._length_init_parameter)
            self._obs_sum_vz_2 = np.zeros(self._length_init_parameter)
            self._obs_sum_rad_v = np.zeros(self._length_init_parameter)


        if self._shape_mu_s_init_parameter is not None:
            self._n_tracers_mu_s = np.zeros(self._shape_mu_s_init_parameter)
        if self._shape_sigma_pi_init_parameter is not None:
            self._n_tracers_sigma_pi = np.zeros(self._shape_sigma_pi_init_parameter)

        self._n_voids = np.float64(0.0)


    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def update(self, properties):
        self._update_n_tracers(properties.n_tracers)
        self._update_n_voids(properties.n_voids)
        self._update_n_tracers_sigma_pi(properties.n_tracers_sigma_pi)
        self._update_n_tracers_mu_s(properties.n_tracers_mu_s)

        self._update_obs_sum_vk(properties.obs_sum_vk)
        self._update_obs_sum_vk_2(properties.obs_sum_vk_2)
        self._update_obs_rad_v(properties.obs_sum_rad_v)

        self._update_vf_sum_vk(properties.vf_sum_vk)
        self._update_vf_sum_vk_2(properties.vf_sum_vk_2)
        self._update_vf_rad_v(properties.vf_sum_rad_v)





    def _update_n_tracers(self, n_tracers:np.ndarray):
        if n_tracers is not None:
            self._n_tracers = self._n_tracers + n_tracers

    def _update_n_voids(self, n_voids:np.ndarray):
        if n_voids is not None:
            self._n_voids = self._n_voids + n_voids

    def _update_n_tracers_sigma_pi(self, n_tracers_sigma_pi:np.ndarray):
        """Asume 2d array"""
        if n_tracers_sigma_pi is not None:
            self._n_tracers_sigma_pi = self._n_tracers_sigma_pi + n_tracers_sigma_pi

    def _update_n_tracers_mu_s(self, n_tracers_mu_s:np.ndarray):
        """Asume 2d array"""
        if n_tracers_mu_s is not None:
            self._n_tracers_mu_s = self._n_tracers_mu_s + n_tracers_mu_s


    def _update_obs_sum_vk(self, sum_vk:np.ndarray):
        if sum_vk is not None:
            self._obs_sum_vx = self._obs_sum_vx + sum_vk.sum_vx
            self._obs_sum_vy = self._obs_sum_vy + sum_vk.sum_vy
            self._obs_sum_vz = self._obs_sum_vz + sum_vk.sum_vz

    def _update_obs_sum_vk_2(self, sum_vk_2:np.ndarray):
        if sum_vk_2 is not None:
            self._obs_sum_vx_2 = self._obs_sum_vx_2 + sum_vk_2.sum_vx_2
            self._obs_sum_vy_2 = self._obs_sum_vy_2 + sum_vk_2.sum_vy_2
            self._obs_sum_vz_2 = self._obs_sum_vz_2 + sum_vk_2.sum_vz_2

    def _update_obs_rad_v(self, sum_rad_v:np.ndarray):
        if sum_rad_v is not None:
            self._obs_sum_rad_v = self._obs_sum_rad_v + sum_rad_v


    def _update_vf_sum_vk(self, sum_vk:np.ndarray):
        if sum_vk is not None:
            self._vf_sum_vx = self._vf_sum_vx + sum_vk.sum_vx
            self._vf_sum_vy = self._vf_sum_vy + sum_vk.sum_vy
            self._vf_sum_vz = self._vf_sum_vz + sum_vk.sum_vz

    def _update_vf_sum_vk_2(self, sum_vk_2:np.ndarray):
        if sum_vk_2 is not None:
            self._vf_sum_vx_2 = self._vf_sum_vx_2 + sum_vk_2.sum_vx_2
            self._vf_sum_vy_2 = self._vf_sum_vy_2 + sum_vk_2.sum_vy_2
            self._vf_sum_vz_2 = self._vf_sum_vz_2 + sum_vk_2.sum_vz_2

    def _update_vf_rad_v(self, sum_rad_v:np.ndarray):
        if sum_rad_v is not None:
            self._vf_sum_rad_v = self._vf_sum_rad_v + sum_rad_v



@attrs.define
class CatalogProperties:
    # Box property 
    _catalog_volume:float = attrs.field(init=False, default=None)
    _n_tracers:int = attrs.field(init=False, default=None)


    @property
    def catalog_volume(self):
        return self._catalog_volume
    @property
    def n_tracers(self):
        return self._n_tracers


    def __repr__(self):
        return format_outputs.repr(self_class=self)
    
    def gather(self, voids):
        box = voids.box
        catalog_volume = box.size**3
        n_tracers = len(box)

        self._catalog_volume=catalog_volume
        self._n_tracers=n_tracers
        

    def get_properties(self, **kwargs):
        return format_outputs.Namespace(
            catalog_volume=self._catalog_volume,
            n_tracers=self._n_tracers,
        )





@attrs.define
class VoidGlobalProperties:
    _void_radius:np.ndarray = attrs.field(init=False, default=None)
    _void_mean_dens:np.ndarray = attrs.field(init=False, default=None)
    _n_voids:int = attrs.field(init=False, default=None)


    @property
    def void_radius(self):
        return self._void_radius
    @property
    def void_mean_dens(self):
        return self._void_mean_dens
    @property
    def n_voids(self):
        return self._n_voids
    
    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def gather(self, voids):
        props_ = voids.properties_
        prop_keys = props_.to_dict.keys()

        self._n_voids=len(voids)
        self._void_radius=None if "radius" not in prop_keys else props_.radius
        self._void_mean_dens=None if "denv" not in prop_keys else props_.denv
        



    def get_properties(self, bins_scheeme, **kwargs):
        """Transforms current properties to data useful for global profiles
        such as VSF and VEF.
        """
        vsf_bins = bins_scheeme.vsf_bins
        vef_bins = bins_scheeme.vef_bins
        counts_vsf = self._compute_void_radius(
            bins=vsf_bins) if vsf_bins is not None else None


        counts_vef = self._compute_void_mean_dens(
            bins=vef_bins) if vef_bins is not None else None



        counts_hist2d = self._compute_vsf_vef_hist2d(
            bins_rad=vsf_bins,
            bins_dens=vef_bins
            ) if (
                vef_bins is not None
                ) and (vef_bins is not None) else None



        n_voids=self._n_voids


        return format_outputs.Namespace(
            vsf_counts=counts_vsf,
            vef_counts=counts_vef,
            vef_vsf_hist_counts=counts_hist2d,
            n_voids=n_voids,
        )


    def _compute_void_radius(self, bins):
        if self._void_radius is not None:
            return np.histogram(
                self._void_radius, bins=bins)[0]
    
    def _compute_void_mean_dens(self, bins):
        if self._void_mean_dens is not None:
            return np.histogram(
                self._void_mean_dens, bins=bins)[0]
    
    def _compute_vsf_vef_hist2d(self, bins_rad, bins_dens):
        if self._void_radius is not None and self._void_mean_dens is not None:
            return np.histogram2d(
                self._void_radius, self._void_mean_dens,
                bins=[bins_rad, bins_dens]
            )[0]




@attrs.define
class VoidProperties:
    """Computes void properties.

    Void properties are the following:

    void_radius : Radius of the voids.
    void_mean_dens : Integrated density contrast of each void
    dist : Distance of tracers of voids
    obs_v_xyz : Velocity of tracers in the observer frame
    vf_v_xyz : Velocity of tracers in the void frame
    obs_rad_v : Radial velocity of tracers in the observer frame
    vf_rad_v : Radial velocity of tracers in the void frame
    mu : Cosine of the angle between the line of sight and the vector that goes from the void center to the tracer
    s : Distance between the void center and the tracer
    sigma : Distance between the void center and the tracer in the plane of the sky
    pi : Distance between the void center and the tracer along the line of sight

    Very important notes:
    This class works on properties of a single void and uses a single list of
    void indexes to perform void stacking.
    """

    # Void dist properties
    _dist:list = attrs.field(init=False, default=None)

    _obs_v_xyz:list = attrs.field(init=False, default=None)
    _obs_rad_v:list = attrs.field(init=False, default=None)
    _vf_v_xyz:list = attrs.field(init=False, default=None)
    _vf_rad_v:list = attrs.field(init=False, default=None)

    # Void sigma pi, mu s properties
    _mu:list = attrs.field(init=False, default=None)
    _s:list = attrs.field(init=False, default=None)
    _sigma:list = attrs.field(init=False, default=None)
    _pi:list = attrs.field(init=False, default=None)


    # Utility
    _rep_index:np.ndarray = attrs.field(init=False, default=None)



    @property
    def dist(self):
        return self._dist
    @property
    def obs_v_xyz(self):
        return self._obs_v_xyz
    @property
    def obs_rad_v(self):
        return self._obs_rad_v
    @property
    def vf_v_xyz(self):
        return self._vf_v_xyz
    @property
    def vf_rad_v(self):
        return self._vf_rad_v
    @property
    def mu(self):
        return self._mu
    @property
    def s(self):
        return self._s
    @property
    def sigma(self):
        return self._sigma
    @property
    def pi(self):
        return self._pi
    @property
    def rep_index(self):
        return self._rep_index

    @memory_profile
    def _refactor(self):
        """To perform void stacking we work on concatenated properties
        just masking them so we pass from list of lists pattern to single
        np.ndarray
        """
        if self._dist is None:
            raise ValueError("Distance properties always should be computed")
        # Cast to np.float64 and remove nan values that can propagate
        if self._obs_v_xyz is not None:
            self._obs_v_xyz = np.vstack(self._obs_v_xyz).astype(np.float64)
            self._obs_v_xyz = np.nan_to_num(self._obs_v_xyz, nan=np.float64(0.0)) # Remove Nan
        if self._obs_rad_v is not None:
            self._obs_rad_v = np.concatenate(self._obs_rad_v).astype(np.float64)
            self._obs_rad_v = np.nan_to_num(self._obs_rad_v, nan=np.float64(0.0)) # Remove Nan
        if self._vf_v_xyz is not None:
            self._vf_v_xyz = np.vstack(self._vf_v_xyz).astype(np.float64)
            self._vf_v_xyz = np.nan_to_num(self._vf_v_xyz, nan=np.float64(0.0)) # Remove Nan
        if self._vf_rad_v is not None:
            self._vf_rad_v = np.concatenate(self._vf_rad_v).astype(np.float64)
            self._vf_rad_v = np.nan_to_num(self._vf_rad_v, nan=np.float64(0.0)) # Remove Nan
        if self._mu is not None:
            self._mu = np.concatenate(self._mu).astype(np.float64)
            self._mu = np.nan_to_num(self._mu, nan=np.float64(0.0)) # Remove Nan
        if self._s is not None:
            self._s = np.concatenate(self._s).astype(np.float64)
            self._s = np.nan_to_num(self._s, nan=np.float64(0.0)) # Remove Nan
        if self._sigma is not None:
            self._sigma = np.concatenate(self._sigma).astype(np.float64)
            self._sigma = np.nan_to_num(self._sigma, nan=np.float64(0.0)) # Remove Nan
        if self._pi is not None:
            self._pi = np.concatenate(self._pi).astype(np.float64)
            self._pi = np.nan_to_num(self._pi, nan=np.float64(0.0)) # Remove Nan

        _, rep_idx = _fast_concat(self._dist)
        self._dist = np.concatenate(self._dist).astype(np.float64)
        self._dist = np.nan_to_num(self._dist, nan=np.float64(0.0))
        self._rep_index = rep_idx



    
    def __repr__(self):
        return format_outputs.repr(self_class=self)
    

    def gather(self, voids):


        if "velocity" in voids.properties_.to_dict.keys():
            velocities=voids.properties_.velocity
            obs_v_xyz=velocities.obs_v_xyz
            vf_v_xyz =velocities.vf_v_xyz
            obs_rad_v=velocities.obs_rad_v
            vf_rad_v =velocities.vf_rad_v
        else: 
            obs_v_xyz=None
            vf_v_xyz=None
            obs_rad_v=None
            vf_rad_v=None

        counts=voids.counts_


        self._dist=counts.dist
        self._obs_v_xyz=obs_v_xyz
        self._obs_rad_v=obs_rad_v
        self._vf_v_xyz=vf_v_xyz
        self._vf_rad_v=vf_rad_v
        self._mu=counts.mu
        self._s=counts.s
        self._sigma=counts.sigma
        self._pi=counts.pi

        self._refactor()





    def get_properties(
            self, bins_scheeme, voids_indexes:np.ndarray, **kwargs):
        """Transforms current properties to data useful for stacked profiles
        such as integrated density, velocity, multipole moments, dispersions.
        """
        bins = bins_scheeme.radial_bins
        mu_s_bins = bins_scheeme.mu_s_bins
        sigma_pi_bins = bins_scheeme.sigma_pi_bins

        dist_properties = self._compute_dist_properties(
            bins=bins, voids_indexes=voids_indexes
            ) if bins is not None else None
        


        counts_sigma_pi_mu_s = self._compute_mu_s_sigma_pi_properties(
            mu_s_bins=mu_s_bins,
            sigma_pi_bins=sigma_pi_bins,
            voids_indexes=voids_indexes
            )

        return format_outputs.Namespace(
            n_tracers=dist_properties.n_tracers,
            n_voids=len(voids_indexes),

            obs_sum_vk=dist_properties.obs_sum_vk,
            obs_sum_vk_2=dist_properties.obs_sum_vk_2,
            obs_sum_rad_v=dist_properties.obs_sum_rad_v,

            vf_sum_vk=dist_properties.vf_sum_vk,
            vf_sum_vk_2=dist_properties.vf_sum_vk_2,
            vf_sum_rad_v=dist_properties.vf_sum_rad_v,
            n_tracers_sigma_pi=counts_sigma_pi_mu_s.n_tracers_sigma_pi,
            n_tracers_mu_s=counts_sigma_pi_mu_s.n_tracers_mu_s,
        )

        
    def _compute_velocity_properties(
            self, dist:np.ndarray, bins:np.ndarray, v_xyz:np.ndarray, rad_v:np.ndarray):
        sum_vx = np.histogram(dist, bins=bins, weights=v_xyz[:,0])[0]
        sum_vy = np.histogram(dist, bins=bins, weights=v_xyz[:,1])[0]
        sum_vz = np.histogram(dist, bins=bins, weights=v_xyz[:,2])[0]

        sum_vx_2 = np.histogram(dist, bins=bins, weights=v_xyz[:,0]**2)[0]
        sum_vy_2 = np.histogram(dist, bins=bins, weights=v_xyz[:,1]**2)[0]
        sum_vz_2 = np.histogram(dist, bins=bins, weights=v_xyz[:,2]**2)[0]
    
        sum_rad_v = np.histogram(dist, bins=bins, weights=rad_v)[0]

        return format_outputs.Namespace(
            sum_vk=format_outputs.Namespace(
                sum_vx=sum_vx,
                sum_vy=sum_vy,
                sum_vz=sum_vz
            ),
            sum_vk_2=format_outputs.Namespace(
                sum_vx_2=sum_vx_2,
                sum_vy_2=sum_vy_2,
                sum_vz_2=sum_vz_2
            ),
            sum_rad_v=sum_rad_v
        )



    def _compute_dist_properties(self, bins, voids_indexes:np.ndarray):

        mask = np.isin(self._rep_index, voids_indexes)
        n_tracers = np.histogram(self._dist[mask], bins=bins)[0]
        if self._obs_rad_v is not None and self._vf_rad_v is not None:


            # Observer frame
            obs_frame = self._compute_velocity_properties(
                dist=self._dist[mask],
                bins=bins,
                v_xyz=self._obs_v_xyz[mask],
                rad_v=self._obs_rad_v[mask]
            )

            # Void frame
            vf_frame = self._compute_velocity_properties(
                dist=self._dist[mask],
                bins=bins,
                v_xyz=self._vf_v_xyz[mask],
                rad_v=self._vf_rad_v[mask]
            )
        else:
            obs_frame = None
            vf_frame = None



        return format_outputs.Namespace(
            n_tracers=n_tracers,
            obs_sum_vk=obs_frame.sum_vk if obs_frame is not None else None,
            obs_sum_vk_2=obs_frame.sum_vk_2 if obs_frame is not None else None,
            obs_sum_rad_v=obs_frame.sum_rad_v if obs_frame is not None else None,
            vf_sum_vk=vf_frame.sum_vk if vf_frame is not None else None,
            vf_sum_vk_2=vf_frame.sum_vk_2 if vf_frame is not None else None,
            vf_sum_rad_v=vf_frame.sum_rad_v if vf_frame is not None else None
        )
    
    def _compute_mu_s_sigma_pi_properties(self, mu_s_bins, sigma_pi_bins, voids_indexes):

        mask = np.isin(self._rep_index, voids_indexes)

        if isinstance(mu_s_bins, BinArray):

            n_tracers_mu_s = np.histogram2d(
                self._mu[mask],
                self._s[mask], bins=[mu_s_bins[0], mu_s_bins[1]])[0]

        else:
            n_tracers_mu_s = None



        if isinstance(sigma_pi_bins, BinArray):

            n_tracers_sigma_pi = np.histogram2d(
                self._sigma[mask],
                self._pi[mask],
                bins=[sigma_pi_bins[0],
                sigma_pi_bins[1]])[0]

        else:
            n_tracers_sigma_pi = None

        return format_outputs.Namespace(
            n_tracers_mu_s=n_tracers_mu_s,
            n_tracers_sigma_pi=n_tracers_sigma_pi
        )






@attrs.define
class VoidStacking:
    """Performs Void Stacking pipeline over two modes:

    Stacked Properties (Void Profiles) and Global properties (VSF - VEF)

    Example pipeline:

    1. Gather Properties
    voids catalog ----> 
    gathering_catalog_properties
    gathering_void_global_properties
    gathering_void_properties

    2. Transform input properties to counts:

    compute_stacked_properties_for_indexes(voids_indexes): Computes properties
    for voids in the index ditributions only. Generates update_stacked state.

    compute_global_properties: Compute Global properties. Generates
    update_global state.

    compute_catalog_properties: Generates update_catalog state.

    3. Update Properties

    update_stacked : Updates stacked properties
    update_global : Updates global properties

    ---> Clean stacked_props and global_prop automatically


    """

    # Binning
    _bins_scheeme:BinsScheeme = attrs.field(
        validator=validators.attrs_validator())


    # Number of index batches
    _init_indexes:int = attrs.field()



    # Update properties
    _update_stacked_properties:list = attrs.field(
        init=False, default=None)

    # Update global
    _update_global_properties:UpdateGlobalProperties = attrs.field(
        init=False, default=None)
    
    _update_catalog_properties:UpdateCatalogProperties = attrs.field(
        init=False, default=None
    )

    # Void Properties
    _void_properties:VoidProperties = attrs.field(
        init=False, default=VoidProperties()
        )
    _catalog_properties:CatalogProperties = attrs.field(
        init=False, default=CatalogProperties()
    )
    _void_global_properties:VoidGlobalProperties = attrs.field(
        init=False, default=VoidGlobalProperties()
    )


    
    @property
    def bins_scheeme(self):
        return self._bins_scheeme
    @property
    def init_indexes(self):
        return self._init_indexes
    @property
    def update_stacked_properties(self):
        return self._update_stacked_properties
    @property
    def update_global_properties(self):
        return self._update_global_properties
    @property
    def update_catalog_properties(self):
        return self._update_catalog_properties
    @property
    def void_properties(self):
        return self._void_properties
    @property
    def catalog_properties(self):
        return self._catalog_properties
    @property
    def void_global_properties(self):
        return self._void_global_properties

    def __attrs_post_init__(self):
        """Initialize update properties based on bins scheeme.
        """

        # Initializes with zeros
        update = []
        for _ in np.arange(self._init_indexes):
            update.append(
                UpdateProperties(
                length_init_parameter=len(
                    self._bins_scheeme.radial_bins
                    )-1 if self._bins_scheeme.radial_bins is not None else None,



                shape_mu_s_init_parameter=(
                    len(self._bins_scheeme.mu_s_bins)-1,
                    len(
                        self._bins_scheeme.mu_s_bins[1]
                        )-1
                        ) if self._bins_scheeme.mu_s_bins is not None else None,



                shape_sigma_pi_init_parameter=(
                    len(self._bins_scheeme.sigma_pi_bins)-1,
                    len(
                        self._bins_scheeme.sigma_pi_bins[1]
                        )-1
                        ) if self._bins_scheeme.sigma_pi_bins is not None else None,
                        )
            )
        self._update_stacked_properties = update

        self._update_global_properties = UpdateGlobalProperties(
        vsf_init=len(self._bins_scheeme.vsf_bins)-1 if self._bins_scheeme.vsf_bins is not None else None,
        vef_init=len(self._bins_scheeme.vef_bins)-1 if self._bins_scheeme.vef_bins is not None else None
        )

        self._update_catalog_properties = UpdateCatalogProperties()



    def __repr__(self):
        return format_outputs.repr(self_class=self)
    
    def flush(self):

        self._void_properties = VoidProperties()
        self._void_global_properties = VoidGlobalProperties()
        self._catalog_properties = CatalogProperties()

    @timing
    def compute_and_update(self, voids, props, voids_indexes=None):
        props.gather(voids)

        voids_indexes=[np.arange(
            len(voids))] if voids_indexes is None else voids_indexes


        if isinstance(props, VoidProperties):
            if len(voids_indexes)!=self._init_indexes:
                raise ValueError(
                    f"List of indexes should have length {self._init_indexes} \
                        but has length {len(voids_indexes)}")

            for indexes, usp in zip(voids_indexes, self._update_stacked_properties):
                p_ = props.get_properties(
                    bins_scheeme=self._bins_scheeme, voids_indexes=indexes)
                usp.update(properties=p_)


        elif isinstance(props, VoidGlobalProperties):
            p_ = props.get_properties(bins_scheeme=self._bins_scheeme)
            self._update_global_properties.update(properties=p_)


        elif isinstance(props, CatalogProperties):
            p_ = props.get_properties(bins_scheeme=self._bins_scheeme)
            self._update_catalog_properties.update(properties=p_)


        else:
            raise ValueError("Not computable property.")
        
    @timing
    def pipeline(self, voids, voids_indexes=None):
        for prop in [
            self.void_properties,
            self.void_global_properties,
            self.catalog_properties
            ]:
            self.compute_and_update(
                voids=voids, props=prop, voids_indexes=voids_indexes)


    def to_pickle(self, path, **kwargs):

        self.flush(props=self.void_properties)
        self.flush(props=self.void_global_properties)
        self.flush(props=self.catalog_properties)

        with open(path, "wb") as f:
            pickle.dump(self, f, **kwargs)


    @timing
    def compute_profiles(self, rv=False):
        integrated_density = []
        differential_density = []

        void_frame_radial_velocity = []
        obs_frame_radial_velocity = []

        void_frame_velocity_x_dispersion = []
        obs_frame_velocity_x_dispersion = []
        void_frame_velocity_y_dispersion = []
        obs_frame_velocity_y_dispersion = []
        void_frame_velocity_z_dispersion = []
        obs_frame_velocity_z_dispersion = []

        monopole_moment = []
        dipole_moment = []
        quadrupole_moment = []

        xi_mu_s_map = []
        xi_sigma_pi_map = []

        # Stacked profiles

        for properties in self._update_stacked_properties:
            integrated_density.append(
                _integrated_density_profile(
                    n_tracers=properties._n_tracers,
                    radial_bins=(
                        self._bins_scheeme._radial_bins),
                    catalog_mean_dens=(
                        self._update_catalog_properties.catalog_mean_density),
                    n_voids=properties.n_voids,
                    rv_norm=0. if rv==False else self.void_global_properties.void_radius
                )
            )
            differential_density.append(
                _differential_density_profile(
                    n_tracers=properties._n_tracers,
                    radial_bins=(
                        self._bins_scheeme._radial_bins),
                    catalog_mean_dens=(
                        self._update_catalog_properties.catalog_mean_density),
                    n_voids=properties.n_voids,
                    rv_norm=0. if rv==False else self.void_global_properties.void_radius
                )
            )

            void_frame_radial_velocity.append(
                _radial_velocity_profile(
                    n_tracers=properties._n_tracers,
                    sum_radial_v=properties._vf_sum_rad_v
                )
            )
            obs_frame_radial_velocity.append(
                _radial_velocity_profile(
                    n_tracers=properties._n_tracers,
                    sum_radial_v=properties._obs_sum_rad_v
                )
            )
            vf_dipersion = _velocity_dispersion_profile(
                    n_tracers=properties._n_tracers,
                    sum_vx=properties._vf_sum_vx,
                    sum_vy=properties._vf_sum_vy,
                    sum_vz=properties._vf_sum_vz,
                    sum_vx_2=properties._vf_sum_vx_2,
                    sum_vy_2=properties._vf_sum_vy_2,
                    sum_vz_2=properties._vf_sum_vz_2
                )
            void_frame_velocity_x_dispersion.append(vf_dipersion[0])
            void_frame_velocity_y_dispersion.append(vf_dipersion[1])
            void_frame_velocity_z_dispersion.append(vf_dipersion[0])


            obs_dipersion = _velocity_dispersion_profile(
                    n_tracers=properties._n_tracers,
                    sum_vx=properties._obs_sum_vx,
                    sum_vy=properties._obs_sum_vy,
                    sum_vz=properties._obs_sum_vz,
                    sum_vx_2=properties._obs_sum_vx_2,
                    sum_vy_2=properties._obs_sum_vy_2,
                    sum_vz_2=properties._obs_sum_vz_2
                )
            obs_frame_velocity_x_dispersion.append(obs_dipersion[0])
            obs_frame_velocity_y_dispersion.append(obs_dipersion[1])
            obs_frame_velocity_z_dispersion.append(obs_dipersion[0])



            xi_mu_s = _xi_mu_s(
                n_voids=properties._n_voids,
                n_tracers=properties._n_tracers_mu_s,
                mu_s_bins=self._bins_scheeme.mu_s_bins,
                catalog_mean_dens=(
                    self._update_catalog_properties.catalog_mean_density),
                rv_norm=0. if rv==False else self.void_global_properties.void_radius
                )
            
            xi_sigma_pi = _xi_sigma_pi(
                n_voids=properties._n_voids,
                n_tracers=properties._n_tracers_sigma_pi,
                sigma_pi_bins=(
                    self._bins_scheeme.sigma_pi_bins),
                catalog_mean_dens=(
                    self._update_catalog_properties.catalog_mean_density),
                rv_norm=0. if rv==False else self.void_global_properties.void_radius
            )

            xi_mu_s_map.append(xi_mu_s)
            xi_sigma_pi_map.append(xi_sigma_pi)

            monopole_moment.append(
                _xi_multipoles(
                    n=0,
                    xi=xi_mu_s,
                    mu_s_bins=self._bins_scheeme.mu_s_bins
                    )
                )

            dipole_moment.append(
                _xi_multipoles(
                    n=1,
                    xi=xi_mu_s,
                    mu_s_bins=self._bins_scheeme.mu_s_bins
                    )
            )

            quadrupole_moment.append(
                _xi_multipoles(
                    n=2,
                    xi=xi_mu_s,
                    mu_s_bins=self._bins_scheeme.mu_s_bins
                    )
            )

        # VSF VEF Requires: global + catalog properties

        vsf = _vsf(
            hist_counts=self._update_global_properties._vsf_counts,
            volume_catalog=self._update_catalog_properties._catalog_volume,
            radial_bins=self._bins_scheeme.vsf_bins
        )
            
        vef = _vef(
            hist_counts=self._update_global_properties._vef_counts,
            volume_catalog=self._update_catalog_properties._catalog_volume,
            dens_bins=self._bins_scheeme.vef_bins
        )

        vsf_vef_hist2d =  _vsf_vef_hist2d(
            hist2d_counts=self._update_global_properties._vef_vsf_hist_counts,
            volume_catalog=self._update_catalog_properties._catalog_volume,
            radial_bins=self._bins_scheeme.vsf_bins,
            dens_bins=self._bins_scheeme.vef_bins
            )
        

        return StackedProfiles(
            integrated_density=integrated_density,
            diff_density=differential_density,
            void_frame_radial_velocity=void_frame_radial_velocity,
            obs_frame_radial_velocity=obs_frame_radial_velocity,
            void_frame_velocity_x_dispersion=void_frame_velocity_x_dispersion,
            void_frame_velocity_y_dispersion=void_frame_velocity_y_dispersion,
            void_frame_velocity_z_dispersion=void_frame_velocity_z_dispersion,
            obs_frame_velocity_x_dispersion=obs_frame_velocity_x_dispersion,
            obs_frame_velocity_y_dispersion=obs_frame_velocity_y_dispersion,
            obs_frame_velocity_z_dispersion=obs_frame_velocity_z_dispersion,
            monopole_moment=monopole_moment,
            dipole_moment=dipole_moment,
            quadrupole_moment=quadrupole_moment,
            xi_mu_s_map=xi_mu_s_map,
            xi_sigma_pi_map=xi_sigma_pi_map,
            vsf=vsf,
            vef=vef,
            vsf_vef_dist=vsf_vef_hist2d,
            bins_scheeme=self._bins_scheeme,
        )














# =============================================================================
# UTILS
# =============================================================================


@none_cheking
def _vef(hist_counts, volume_catalog, dens_bins):
    vef = hist_counts / (volume_catalog * np.diff(dens_bins))
    error = vef / np.sqrt(hist_counts)
    error_pos = np.log10(vef + error) - np.log10(vef)
    error_neg = np.log10(vef) - np.log10(vef - error)
    mask = (
    (vef > 0.0) &
    (error_pos > 0.0) &
    (error_neg > 0.0) &
    np.isfinite(vef) &
    np.isfinite(error_pos) &
    np.isfinite(error_neg)
)

    return format_outputs.Namespace(
        vef=np.log10(vef[mask]),
        err_pos=error_pos[mask],
        err_neg=error_neg[mask],
        mask=mask
    )

@none_cheking
def _vsf(hist_counts, volume_catalog, radial_bins):
    vsf = hist_counts / (
        volume_catalog * (
            np.log10(radial_bins[1:]) - np.log10(radial_bins[:-1])))
    error = vsf / np.sqrt(hist_counts)
    error_neg = np.log10(vsf) - np.log10(vsf - error)
    error_pos = np.log10(vsf + error) - np.log10(vsf)
    mask = (
    (vsf > 0.0) &
    (error_pos > 0.0) &
    (error_neg > 0.0) &
    np.isfinite(vsf) &
    np.isfinite(error_pos) &
    np.isfinite(error_neg)
    )

    return format_outputs.Namespace(
        vsf=np.log10(vsf[mask]),
        err_pos=error_pos[mask],
        err_neg=error_neg[mask],
        mask=mask
    )


@none_cheking
def _vsf_vef_hist2d(hist2d_counts, volume_catalog, radial_bins, dens_bins):

    radial_bins_diff = (np.log10(radial_bins[1:]) - np.log10(radial_bins[:-1]))
    volume_bins = np.outer(radial_bins_diff, np.diff(dens_bins))
    vsf_vef = hist2d_counts / (volume_catalog * volume_bins)

    return np.where(vsf_vef > 0.0, np.log10(vsf_vef), np.nan)


@none_cheking
def _integrated_density_profile(
        n_tracers, radial_bins, catalog_mean_dens, n_voids, rv_norm):
    
    volume = np.cumsum(radial_bins.linear_volume) if isinstance(
        rv_norm, float
        ) else np.cumsum(radial_bins.rv_linear_volume(radius=rv_norm)) / len(rv_norm)

    rho = np.cumsum(n_tracers) / volume
    rho_med = catalog_mean_dens
    return (rho / n_voids) / rho_med - 1


@none_cheking
def _differential_density_profile(
        n_tracers, radial_bins, catalog_mean_dens, n_voids, rv_norm):
    
    volume = radial_bins.linear_volume if isinstance(
        rv_norm, float
        ) else radial_bins.rv_linear_volume(radius=rv_norm) / len(rv_norm)
    rho = n_tracers / volume
    rho_med = catalog_mean_dens
    return (rho / n_voids) / rho_med - 1


@none_cheking
def _radial_velocity_profile(n_tracers, sum_radial_v):
    return np.array(sum_radial_v) / n_tracers

@none_cheking
def _velocity_dispersion_profile(
    n_tracers, sum_vx, sum_vy, sum_vz, sum_vx_2, sum_vy_2, sum_vz_2):

    dispersion_x = np.sqrt(sum_vx_2 / n_tracers - (sum_vx / n_tracers)**2)
    dispersion_y = np.sqrt(sum_vy_2 / n_tracers - (sum_vy / n_tracers)**2)
    dispersion_z = np.sqrt(sum_vz_2 / n_tracers - (sum_vz / n_tracers)**2)

    return dispersion_x, dispersion_y, dispersion_z


@none_cheking
def _xi_mu_s(n_voids, n_tracers, mu_s_bins, catalog_mean_dens, rv_norm):
    
    volume = mu_s_bins.spherical_volume if isinstance(
        rv_norm, float
        ) else mu_s_bins.rv_spherical_volume(radius=rv_norm) / len(rv_norm)
    
    dr = n_voids*volume*catalog_mean_dens
    return n_tracers / dr - 1

@none_cheking
def _xi_sigma_pi(n_voids, n_tracers, sigma_pi_bins, catalog_mean_dens, rv_norm):
    
    volume = sigma_pi_bins.cylindrical_volume if isinstance(
        rv_norm, float
        ) else sigma_pi_bins.rv_cylindrical_volume(radius=rv_norm) / len(rv_norm)
    
    dr = n_voids*volume*catalog_mean_dens
    return n_tracers / dr - 1


@none_cheking
def _xi_multipoles(n, xi, mu_s_bins):
    mu_bins=mu_s_bins[0]
    s_bins=mu_s_bins[1]
    return _xi_s_multipoles(xi=xi, mu_bin=mu_bins, s_bin=s_bins, n=n)[0]











@attrs.define(repr=False)
class StackedProfiles:
    # Profiles
    _integrated_density = attrs.field(default=None)
    _diff_density = attrs.field(default=None)

    _obs_frame_radial_velocity = attrs.field(default=None)
    _void_frame_radial_velocity = attrs.field(default=None)

    _obs_frame_velocity_x_dispersion = attrs.field(default=None)
    _obs_frame_velocity_y_dispersion = attrs.field(default=None)
    _obs_frame_velocity_z_dispersion = attrs.field(default=None)

    _void_frame_velocity_x_dispersion = attrs.field(default=None)
    _void_frame_velocity_y_dispersion = attrs.field(default=None)
    _void_frame_velocity_z_dispersion = attrs.field(default=None)

    _monopole_moment = attrs.field(default=None)
    _dipole_moment = attrs.field(default=None)
    _quadrupole_moment = attrs.field(default=None)

    _xi_mu_s_map = attrs.field(default=None)
    _xi_sigma_pi_map = attrs.field(default=None)
    _vsf = attrs.field(default=None)
    _vef = attrs.field(default=None)
    _vsf_vef_dist = attrs.field(default=None)

    # Mids and bins
    _bins_scheeme = attrs.field(default=None)

    # color parameter
    _grid_parameter = attrs.field(default=None)



    @property
    def integrated_density(self):
        return self._integrated_density
    @property
    def diff_density(self):
        return self._diff_density

    @property
    def obs_frame_radial_velocity(self):
        return self._obs_frame_radial_velocity
    @property
    def void_frame_radial_velocity(self):
        return self._void_frame_radial_velocity


    @property
    def obs_frame_velocity_x_dispersion(self):
        return self._obs_frame_velocity_x_dispersion
    @property
    def obs_frame_velocity_y_dispersion(self):
        return self._obs_frame_velocity_y_dispersion
    @property
    def obs_frame_velocity_z_dispersion(self):
        return self._obs_frame_velocity_z_dispersion


    @property
    def void_frame_velocity_x_dispersion(self):
        return self._void_frame_velocity_x_dispersion
    @property
    def void_frame_velocity_y_dispersion(self):
        return self._void_frame_velocity_y_dispersion
    @property
    def void_frame_velocity_z_dispersion(self):
        return self._void_frame_velocity_z_dispersion
    

    @property
    def monopole_moment(self):
        return self._monopole_moment
    @property
    def dipole_moment(self):
        return self._dipole_moment
    @property
    def quadrupole_moment(self):
        return self._quadrupole_moment
    

    @property
    def xi_mu_s_map(self):
        return self._xi_mu_s_map
    @property
    def xi_sigma_pi_map(self):
        return self._xi_sigma_pi_map


    @property
    def vsf(self):
        return self._vsf
    @property
    def vef(self):
        return self._vef
    @property
    def vsf_vef_dist(self):
        return self._vsf_vef_dist

    @property
    def bins_scheeme(self):
        return self._bins_scheeme


    # Plot accessor
    plot: "ProfilePlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: ProfilePlotter(self),
            takes_self=True,
        ),
    )

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def to_pickle(self, filename, **kwargs):
        """Save Void to pickle.

        Parameters
        ----------
            filename: pathlike object, str.
                Directory where the object is saved.
        Notes
        -----
            filename = path/to/dir/void.pkl
        """
        with open(filename, "wb") as f:
            pickle.dump(self, f, **kwargs)






# =============================================================================
# UTILS
# =============================================================================




def _fast_concat(index:list):
    """Provides a fast way to concatenate lists of indexes and obtain the\
    corresponding void ids.

    Parameters
    ----------
        index : counts.index

    Returns
    -------
        flat_idx : np.ndarray
            Concatenated list of indexes.
        void_ids : np.ndarray
            Array of void ids corresponding to each index in flat_idx.
    """
    flat_idx = np.concatenate(index)
    void_ids = np.repeat(
        np.arange(len(index)),
        [len(idx) for idx in index]
    )
    return flat_idx, void_ids



# @none_cheking
# def _xi_s_multipoles(xi, mu_bin, s_bin, n):
#     import ipdb; ipdb.set_trace()
#     mu_mids = 0.5 * (mu_bin[1:] + mu_bin[:-1])
#     dmu = mu_bin[1:] - mu_bin[:-1]
#     s_mids = 0.5 * (s_bin[1:] + s_bin[:-1])


#     # Set legendre polinomial of n degree
#     pol = scipy.special.legendre(n)

#     xi_l_s = xi * (dmu * pol(mu_mids))[:, None]

#     xi_l_s = ((2 * n + 1) / 2) * np.sum(xi_l_s, axis=0)


#     return xi_l_s, s_mids


@none_cheking
def _xi_s_multipoles(xi, mu_bin, s_bin, n):
    
    s_mids = 0.5 * (s_bin[1:] + s_bin[:-1])
    mu_mids = 0.5 * (mu_bin[1:] + mu_bin[:-1])

    xi_interp = RegularGridInterpolator(
        (mu_mids, s_mids),
        xi,
        method="cubic",
        bounds_error=False,
        fill_value=None,
    )

    pol =  scipy.special.legendre(n)

    xi_l_s = np.array([
        (2 * n + 1) / 2
        * quad(lambda mu_i: xi_interp((mu_i, s_i)) * pol(mu_i), -1, 1)[0]
        for s_i in s_mids
    ])

    return xi_l_s, s_mids





