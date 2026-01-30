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
import ast
from collections.abc import Iterable
import gc
from itertools import product
from types import SimpleNamespace


import attrs

import numpy as  np

from scipy.ndimage import gaussian_filter


from . import plot
from ..voids.accessors import density_profile, velocity_profile, correlation_function
from ...utils import validators, format_outputs


# =============================================================================
# ENVIRONMENT ANALYZER
# =============================================================================


def interface(
        counts,
        box,
        void_radius,
        velocity_range=[0.8, 1.2],
        mean_dens_void_radius_range=[2,3],
        mean_dens_n_examination_bins=10
        ):

    counts_ = counts.copy()
    
    vdp = density_profile.interface(
            counts=counts_,
            box=box,
            radius=void_radius
            )
    vvp = velocity_profile.interface(
            counts=counts_,
            box=box,
            range=velocity_range,
            radius=void_radius
        )
    vgcf = correlation_function.interface(
        counts=counts_,
        box=box,
        void_radius=void_radius
    )

    void_mean_density = vdp.set_mean_density(
        n_examination_bins=mean_dens_n_examination_bins,
        rv_range=mean_dens_void_radius_range,
        profile_type="integrated"
        )
    
    builder = GridSetter(
        void_mean_density=void_mean_density,
        void_radius=void_radius,
    )
    return SimpleNamespace(
        vdp=vdp,
        vvp=vvp,
        vgcf=vgcf,
        builder=builder
    )












@attrs.define(repr=False)
class RadiusDensityGrid:

    _void_radius_index:list = attrs.define()
    _mean_density_index:list = attrs.define()
    _void_radius_references:list = attrs.define()
    _mean_density_references:list = attrs.define()
    _void_radius_bins:np.ndarray = attrs.define()
    _mean_density_bins:np.ndarray = attrs.define()
    _void_radius:np.ndarray = attrs.define()
    _void_mean_density:np.ndarray = attrs.define()

    plot: "plot.RadiusDensityGridPlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: plot.RadiusDensityGridPlotter(self),
            takes_self=True,
        ),
    )


    def __repr__(self) -> str:
        return f"{self.__class__.__name__}: Radius bins: {list(set(self._void_radius_bins))}\nDelta bins: {list(set(self._mean_density_bins))}"


    def _overlap(self, bin_, query):
        a1, a2 = bin_
        b1, b2 = sorted(query)
        return not (a2 <= b1 or b2 <= a1)
        

    def get_index(self, radius_range=None, delta_range=None, n_min_elements=20):
        
        validators.is_iterable(radius_range, length=2)
        validators.is_iterable(delta_range, length=2)

        rad_indices = [
            i for i, b in enumerate(self._void_radius_references) if self._overlap(bin_=ast.literal_eval(b), query=radius_range)]

        delta_indices = [
            i for i, b in enumerate(self._mean_density_references) if self._overlap(bin_=ast.literal_eval(b), query=delta_range)]

        if len(rad_indices)==0 or len(delta_indices)==0:
            raise ValueError(
                f"Empty index values caused by wrong radius_range: {radius_range}, delta_range: {delta_range}")

        void_radius_index = [self._void_radius_index[i] for i in rad_indices]
        mean_density_index = [self._mean_density_index[i] for i in delta_indices]
        
        index_combinations = [
            list(map(int,set(i)&set(j))) for i, j in product(
                void_radius_index, mean_density_index)]


        # Manage index
        out = _index_postprocessing(
            index_combinations=index_combinations,
            n_min_elements=n_min_elements,
            void_radius_bins=self._void_radius_bins,
            mean_density_bins=self._mean_density_bins,
            rad_indices=rad_indices,
            delta_indices=delta_indices
            )

        return SimpleNamespace(
            index= out.index_combinations,
            radius_mids=out.radius_mids,
            mean_density_mids=out.density_mids
        )
        

    def env_map(self, sigma=0.6):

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
    _void_radius:np.ndarray = attrs.field()
    _void_mean_density:np.ndarray = attrs.field()


    def get_analysis_grid(self, void_radius_bins, mean_density_bins):
            """
            Returns
            -------
            Dictionary with:
                index : list
                    List of index combinations for each void radius and mean density bin.
                bin_ranges : list
                    List of string representations of the bin ranges.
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
            mean_density_references = [str( (float(round(x[0], 1)), float(round(x[1],1))) )  for x in mean_density_params.bin_ranges]


            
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
        


# =============================================================================
# UTILS
# =============================================================================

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
    
    return SimpleNamespace(
        index=index,
        bin_ranges=bin_ranges
    )




def _arr_filter(arr, min_, max_):
    index = np.where((arr >= min_) & (arr <= max_))[0]
    return index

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
    return SimpleNamespace(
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