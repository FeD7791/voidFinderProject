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

"""Environment analyzer module."""

# =============================================================================
# IMPORTS
# =============================================================================
from abc import ABC
import ast
from collections.abc import Iterable
import itertools
from itertools import product



import attrs

import numpy as  np

from scipy.ndimage import gaussian_filter


from . import env_plot
from ....utils import validators, format_outputs


# =============================================================================
# INTERFACE
# =============================================================================

def grid_interface(
    # Input grid
    void_radius_bins,
    mean_density_bins,
    # Grid builder
    vdp,
    void_radius,
    mean_dens_void_radius_range=[2,3],
    mean_dens_n_examination_bins=10,
    profile_type="integrated",

):
    void_mean_density = vdp.set_mean_density(
        n_examination_bins=mean_dens_n_examination_bins,
        rv_range=mean_dens_void_radius_range,
        profile_type=profile_type
        )

    grid_builder = GridSetter(
        void_mean_density=void_mean_density,
        void_radius=void_radius,
    )

    return grid_builder.get_analysis_grid(
            void_radius_bins=void_radius_bins,
            mean_density_bins=mean_density_bins)

# =============================================================================
# ENVIRONMENT ANALYZER
# =============================================================================



@attrs.define(repr=False)
class RadiusDensityGrid:
    """
    Two-dimensional grid describing void populations as a function of
    void radius and integrated mean density.

    This class stores the binning configuration, index mappings between
    voids and grid cells, and utilities to query regions of the grid or
    construct environment maps.

    Parameters
    ----------
    _void_radius_index : list of array_like
        List where each element contains indices of voids belonging to
        a given radius bin.

    _mean_density_index : list of array_like
        List where each element contains indices of voids belonging to
        a given integrated mean density bin.

    _void_radius_references : list of str
        String representations of radius bin ranges, e.g. "(r_min, r_max)".

    _mean_density_references : list of str
        String representations of density bin ranges.

    _void_radius_bins : ndarray
        Bin edges used for void radius.

    _mean_density_bins : ndarray
        Bin edges used for integrated mean density.

    _void_radius : ndarray, shape (N,)
        Void radius values.

    _void_mean_density : ndarray, shape (N,)
        Integrated mean density values for each void.

    Attributes
    ----------
    plot : RadiusDensityGridPlotter
        Plotting interface attached to the grid.
    """
    _void_radius_index:list = attrs.define()
    _mean_density_index:list = attrs.define()
    _void_radius_references:list = attrs.define()
    _mean_density_references:list = attrs.define()
    _void_radius_bins:np.ndarray = attrs.define()
    _mean_density_bins:np.ndarray = attrs.define()
    _void_radius:np.ndarray = attrs.define()
    _void_mean_density:np.ndarray = attrs.define()

    plot: "env_plot.RadiusDensityGridPlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: env_plot.RadiusDensityGridPlotter(self),
            takes_self=True,
        ),
    )

    @property
    def void_radius_index(self):
        return self._void_radius_index
    @property
    def mean_density_index(self):
        return self._mean_density_index
    @property
    def void_radius_references(self):
        return self._void_radius_references
    @property
    def mean_density_references(self):
        return self._mean_density_references
    @property
    def void_radius_bins(self):
        return self._void_radius_bins
    @property
    def mean_density_bins(self):
        return self._mean_density_bins
    @property
    def void_radius(self):
        return self._void_radius
    @property
    def void_mean_density(self):
        return self._void_mean_density



    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)


    def _overlap(self, bin_, query):
        a1, a2 = bin_
        b1, b2 = sorted(query)
        return not (a2 <= b1 or b2 <= a1)
        

    # def get_index(self, radius_range=None, delta_range=None, n_min_elements=20):
    #     """
    #     Retrieve indices of voids located within a selected region of the
    #     radius-density grid.

    #     The method selects all grid cells overlapping the requested
    #     parameter ranges and returns combined void indices together with
    #     the corresponding bin midpoints.

    #     Parameters
    #     ----------
    #     radius_range : iterable of length 2
    #         Minimum and maximum void radius defining the selection region.

    #     delta_range : iterable of length 2
    #         Minimum and maximum integrated mean density defining the
    #         selection region.

    #     n_min_elements : int, default=20
    #         Minimum number of voids required per grid cell to perform the
    #         stacking. Cells with fewer elements are discarded.

    #     Returns
    #     -------
    #     SimpleNamespace
    #         Object containing:

    #         index : list of ndarray
    #             Lists of void indices for each valid grid cell.

    #         radius_mids : ndarray
    #             Midpoints of the selected radius bins.

    #         mean_density_mids : ndarray
    #             Midpoints of the selected density bins.

    #     Raises
    #     ------
    #     ValueError
    #         If the provided ranges do not overlap any grid bins.
    #     """
    #     validators.is_iterable(radius_range, length=2)
    #     validators.is_iterable(delta_range, length=2)

    #     rad_indices = [
    #         i for i, b in enumerate(self._void_radius_references) if self._overlap(bin_=ast.literal_eval(b), query=radius_range)]

    #     delta_indices = [
    #         i for i, b in enumerate(self._mean_density_references) if self._overlap(bin_=ast.literal_eval(b), query=delta_range)]

    #     if len(rad_indices)==0 or len(delta_indices)==0:
    #         raise ValueError(
    #             f"Empty index values caused by wrong radius_range: {radius_range}, delta_range: {delta_range}")

    #     void_radius_index = [self._void_radius_index[i] for i in rad_indices]
    #     mean_density_index = [self._mean_density_index[i] for i in delta_indices]
        
    #     index_combinations = [
    #         list(map(int,set(i)&set(j))) for i, j in product(
    #             void_radius_index, mean_density_index)]


    #     # Manage index
    #     out = _index_postprocessing(
    #         index_combinations=index_combinations,
    #         n_min_elements=n_min_elements,
    #         void_radius_bins=self._void_radius_bins,
    #         mean_density_bins=self._mean_density_bins,
    #         rad_indices=rad_indices,
    #         delta_indices=delta_indices
    #         )

    #     return format_outputs.Namespace(
    #         index= out.index_combinations,
    #         radius_mids=out.radius_mids,
    #         mean_density_mids=out.density_mids
    #     )
        
    def get_index(self, radius_bins, delta_bins, n_min_elements=20):
        combinations = _build_combinations(radius_bins, delta_bins)

        indexes = []
        for comb in combinations:
            index = _filter_based_on_density_and_radius(
                radius_arr=self._void_radius,
                dens_arr=self._void_mean_density,
                radius_range=comb[0],
                density_range=comb[1]
                )
            indexes.append(index)
        
        len_idx = list(map(len, indexes))
        item_index = np.where(np.array(len_idx)>=n_min_elements)[0]
        return [indexes[i] for i in item_index]
        

    def env_map(self, sigma=0.6):
        """
        Compute a smoothed 2D environment map in radius-density space.

        The map is constructed as a normalized 2D histogram of void radius
        versus integrated mean density and optionally smoothed with a
        Gaussian kernel.

        Parameters
        ----------
        sigma : float, default=0.6
            Standard deviation of the Gaussian kernel used to smooth
            the histogram.

        Returns
        -------
        Namespace
            Object containing:

            env_map : ndarray
                Smoothed density map.

            rad_bins : ndarray
                Radius bin edges.

            dens_bins : ndarray
                Density bin edges.
        """
        void_radius_bins = self._void_radius_bins
        mean_density_bins = self._mean_density_bins

        h, xedges, yedges = np.histogram2d(
            self._void_radius,
            self._void_mean_density,
            bins=[void_radius_bins, mean_density_bins], density=True)
        
        h_smooth = gaussian_filter(h, sigma=sigma)
        
        return format_outputs.Namespace(
            env_map=h_smooth, rad_bins=xedges, dens_bins=yedges
        )



@attrs.define
class GridSetter:
    """
    Builder class used to construct a RadiusDensityGrid from raw void
    properties.

    Parameters
    ----------
    _void_radius : ndarray, shape (n_voids,)
        Array of void radius values.

    _void_mean_density : ndarray, shape (n_voids,)
        Array of integrated mean density values.
    """
    _void_radius:np.ndarray = attrs.field()
    _void_mean_density:np.ndarray = attrs.field()

    @property
    def void_radius(self):
        return self._void_radius
    @property
    def void_mean_density(self):
        return self._void_mean_density

    def get_analysis_grid(self, void_radius_bins, mean_density_bins):
        """
        Construct a RadiusDensityGrid from user-defined binning schemes.

        Parameters
        ----------
        void_radius_bins : int or iterable
            If int, number of equally spaced bins between minimum and
            maximum radius. If iterable, explicit bin edges.

        mean_density_bins : int or iterable
            If int, number of equally spaced bins between minimum and
            maximum density. If iterable, explicit bin edges.

        Returns
        -------
        RadiusDensityGrid
            Fully constructed grid object containing bin definitions,
            references, and void index mappings.
        """

        void_radius_bins = self._void_radius_bins(void_radius_bins)
        mean_density_bins = self._void_mean_density_bins(mean_density_bins)

        # Search void indexes based on my parameter values and their bins scheme.
        void_radius_params = find_index(
            parameter_bins=void_radius_bins,
            parameter_values=self._void_radius
            )
        mean_density_params = find_index(
            parameter_bins=mean_density_bins,
            parameter_values=self._void_mean_density
        )

        # Build References
        void_radius_references = [str( (float(round(x[0], 1)), float(round(x[1],1))) ) for x in void_radius_params.bin_ranges]

        for n in np.arange(1, 10, 1):

            mean_density_references = [
                str( (
                    float(round(x[0], n)),
                    float(round(x[1], n)))
                    )  for x in mean_density_params.bin_ranges]
            # We keep adding decimal digits up to 10 until we have unique
            # elements
            intervals_num = [
                tuple(map(float, s.strip("()").split(",")))
                for s in mean_density_references
            ]

            if all(a < b for a, b in intervals_num):
                break

        return RadiusDensityGrid(
            void_radius_index=void_radius_params.index,
            mean_density_index=mean_density_params.index,
            void_radius_references=void_radius_references,
            mean_density_references=mean_density_references,
            void_radius_bins=void_radius_bins,
            mean_density_bins=mean_density_bins,
            void_radius=self._void_radius,
            void_mean_density=self._void_mean_density
        )



    def _void_radius_bins(self, void_radius_bins):
        if isinstance(void_radius_bins, int):
            return np.linspace(
                self._void_radius.min(),
                self._void_radius.max(),
                void_radius_bins)
        elif isinstance(void_radius_bins, Iterable):
            return void_radius_bins
        else:
            raise ValueError(
                "void_radius_bins must be int or iterable."
            )

    def _void_mean_density_bins(self, mean_density_bins):
        if isinstance(mean_density_bins, int):
            return np.linspace(
                self._void_mean_density.min(),
                self._void_mean_density.max(),
                mean_density_bins)
        elif isinstance(mean_density_bins, Iterable):
            return mean_density_bins
        else:
            raise ValueError(
                "void_radius_bins must be int or iterable."
            )
        



@attrs.define
class GridProfile(ABC):

    """
    Base class for stacked void profiles evaluated on a
    radius-density grid.

    This class combines individual void profiles with grid selections
    to generate averaged profiles in specific regions of parameter
    space.

    Parameters
    ----------
    _grid : RadiusDensityGrid
        Grid describing binning and void selection.

    _bins : ndarray
        Radial coordinate bins for the profile.

    _profile : ndarray
        Array of individual profiles. Typically shape (N_voids, N_bins).

    Attributes
    ----------
    plot : GridProfilePlotter
        Plotting interface for visualization.
    """
    _grid:RadiusDensityGrid = attrs.field()
    _bins:np.ndarray = attrs.field()
    _profile:np.ndarray = attrs.field()


    @property
    def grid(self):
        return self._grid
    @property
    def bins(self):
        return self._bins
    @property
    def profile(self):
        return self._profile

    plot: "env_plot.GridProfilePlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: env_plot.GridProfilePlotter(self),
            takes_self=True,
        ),
    )

    
    def _get_profiles(
            self,
            single_profiles,
            params,
            sigma
            ):
        
        """
        Retrieve grid parameters corresponding to selected ranges.

        Parameters
        ----------
        single_profiles : np.ndarray of list
            Array of individual void profiles, shape (N_voids, N_bins).

        Returns
        -------
        SimpleNamespace
            Contains:
                - profiles: 2D np.ndarray with void profiles
                - radial_bins: 1D np.ndarray
                - grid_radius_mids: 1D np.ndarray
                - grid_mean_dens_bins: 1D np.ndarray
        """
        matrix = []

        for idx in index_list_array_handler(index=params.index):
            matrix.append(np.mean(single_profiles[idx], axis=0))

        return format_outputs.Namespace(
        profiles=apply_smoothing(matrices=matrix, sigma=sigma),
        radial_bins=self._bins,
        grid_radius_mids=params.radius_mids,
        grid_mean_dens_mids=params.mean_density_mids
        )
    
    def profile(
        self,
        mean_density_range,
        void_radius_range,
        n_min_elements,
        sigma=0.6,

        ):
        """For a given mean_density_range and void_radius_range computes
        the profiles based on that grid binning by stacking voids on those
        grid spaces to build the desired profile.
        """

        params = self._grid.get_index(
                radius_range=void_radius_range,
                delta_range=mean_density_range,
                n_min_elements=n_min_elements
                )

        return self._get_profiles(
            single_profiles=self._profile,
            params=params,
            sigma=sigma
            )



# =============================================================================
# UTILS
# =============================================================================
def _build_combinations(radius_bins, delta_bins):
    """radius: list of radius values
    delta: list of delta values
    """
    radius = radius_bins
    delta = delta_bins


    list_of_tuples_of_radius = np.array(list(zip(radius[:-1], radius[1:])))
    list_of_tuples_of_delta = np.array(list(zip(delta[:-1], delta[1:])))
    combinations = [(x, y) for x, y in itertools.product(
        list_of_tuples_of_radius,
        list_of_tuples_of_delta
        )]
    return combinations

def _filter_based_on_density_and_radius(
        radius_arr, dens_arr, radius_range, density_range):
    radius = radius_range
    density = density_range

    idx_1 = set(_arr_filter(radius_arr, min_=radius[0], max_=radius[1]))
    idx_2 = set(_arr_filter(dens_arr, min_=density[0], max_=density[1]))

    idx = list(map(int, idx_1 & idx_2))
    return idx





def _arr_filter(arr, min_, max_):
    index = np.where((arr >= min_) & (arr <= max_))[0]
    return index

def find_index(parameter_bins, parameter_values):
    """Gets indexes based on bins for parameter_values.

    Parameters
    ----------
        parameter_bins:np.ndarray, shape=(n_bins+1,)
            Bins for values
        parameter_values:np.ndarray, shape=(n_values,)
            Values to be binned.
    Returns
    -------
        SimpleNamespace with:
            index : list
                List of index arrays for each bin.
            bin_ranges : list
                List of bin ranges as tuples.
    Notes
    -----
        Indexes here are void indexes in the original catalog.
    """
    index = []
    bin_ranges = []
    for bin_range in [
        (r1, r2) for r1,r2 in zip(parameter_bins[:-1], parameter_bins[1:])
        
        ]:
        idx = _arr_filter(
            arr=parameter_values, min_=bin_range[0], max_=bin_range[1]
            )
        index.append(idx)
        bin_ranges.append(bin_range)
    if len(index)==0:
            raise ValueError("Analysis parameters caused void empty profiles")

    return format_outputs.Namespace(
        index=index,
        bin_ranges=bin_ranges
    )


def _index_postprocessing(
        index_combinations,
        n_min_elements,
        void_radius_bins,
        mean_density_bins,
        rad_indices,
        delta_indices
        ):
    # Manage index
    # 0. Get mids
    radius_mids=_get_mids_on_index(arr=void_radius_bins, index=rad_indices)
    density_mids=_get_mids_on_index(arr=mean_density_bins, index=delta_indices)

    # This are the arrays above but repeated several times
    r_mids_flat = np.repeat(radius_mids, len(mean_density_bins) -1)
    d_mids_flat = np.tile(density_mids, len(void_radius_bins) - 1)

    # 1. Get lenghts from index_combinations
    size_ = np.array(list(map(len, index_combinations)))

    # 2. Find conditions for elements with n_min_elements
    item_index = np.where(size_>=n_min_elements)[0]

    # 3. Filter
    # r_mids_flat, d_mids_flat and index_combinations have the same lenght
    # we filter all of those based on item index.
    filtered_index = _filter_index(
        index=index_combinations, item_index=item_index)
    
    filtered_r_mids_flat = _filter_index(
        index=r_mids_flat, item_index=item_index
    )

    filtered_d_mids_flat = _filter_index(
        index=d_mids_flat, item_index=item_index
    )
    return format_outputs.Namespace(
        index_combinations=filtered_index,
        radius_mids=filtered_r_mids_flat,
        density_mids=filtered_d_mids_flat
    )



def _get_mids_on_index(arr, index):
    arr_ = _mids(arr=arr)
    return arr_[index] if len(arr_)>1 else arr_[0]

def _mids(arr):
    return (arr[:-1] + arr[1:]) / 2 if len(arr)>2 else [(arr[0] + arr[1]) / 2]


def _filter_index(*, index, item_index):


    index_ = []
    for idx in item_index:
        index_.append(index[idx])

    return index_


def index_list_array_handler(index):
    if isinstance(index, list):
        return index
    elif isinstance(index, np.ndarray):
        return [index]
    else:
        raise ValueError("index must be list or numpy.ndarray")
    

def apply_smoothing(matrices, sigma=0.6):
    matrices = np.array(matrices).T
    matrix = np.rot90(np.flipud(matrices), 3)
    smoothed = gaussian_filter(matrix, sigma=sigma)
    return smoothed