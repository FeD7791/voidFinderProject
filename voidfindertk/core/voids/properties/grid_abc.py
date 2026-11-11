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

"""Grid for joint distribution methods."""

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC, abstractmethod
import itertools


import attrs

import numpy as np


from .properties_abc import NumericPropertiesABC
from ....utils import format_outputs
from ...binning import BinArray

# =============================================================================
# Methods
# =============================================================================



@attrs.define(repr=False)
class Grid(ABC):
    """
    Two-dimensional grid describing void populations as a function of
    void property1 and integrated mean density.

    This class stores the binning configuration, index mappings between
    voids and grid cells, and utilities to query regions of the grid or
    construct environment maps.

    Parameters
    ----------
    _property1_index : list of array_like
        List where each element contains indices of voids belonging to
        a given property1 bin.

    _property2_index : list of array_like
        List where each element contains indices of voids belonging to
        a given integrated mean density bin.

    _property1_references : list of str
        String representations of property1 bin ranges, e.g. "(r_min, r_max)".

    _property2_references : list of str
        String representations of density bin ranges.

    _property1_bins : ndarray
        Bin edges used for void property1.

    _property2_bins : ndarray
        Bin edges used for integrated mean density.

    _property1 : ndarray, shape (N,)
        Void property1 values.

    _property2 : ndarray, shape (N,)
        Integrated mean density values for each void.

    Attributes
    ----------
    plot : property1DensityGridPlotter
        Plotting interface attached to the grid.
    """

    _property1_bins:np.ndarray = attrs.define()
    _property2_bins:np.ndarray = attrs.define()
    _property1:NumericPropertiesABC = attrs.define()
    _property2:NumericPropertiesABC = attrs.define()



    @property
    def property1_bins(self):
        return self._property1_bins
    @property
    def property2_bins(self):
        return self._property2_bins
    @property
    def property1(self):
        return self._property1
    @property
    def void_property2(self):
        return self._property2



    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)


    def _overlap(self, bin_, query):
        a1, a2 = bin_
        b1, b2 = sorted(query)
        return not (a2 <= b1 or b2 <= a1)


    def get_index(self, n_min_elements=20):

        idx1 = self._property1.filter_by_bins(self._property1_bins)

        idx2 = self._property2.filter_by_bins(self._property2_bins)

        idx1 = list(map(set, idx1))
        idx2 = list(map(set, idx2))

        indexes = [id1 & id2 for id1, id2 in itertools.product(idx1, idx2)]
        indexes = list(map(list, indexes))

        return list(filter(lambda x: len(x) > n_min_elements, indexes))




# =============================================================================
# UTILS
# =============================================================================


def _build_combinations(property1_bins, property2_bins):
    """property1: list of property1 values
    property2: list of property2 values
    """
    property1 = property1_bins
    property2 = property2_bins


    list_of_tuples_of_property1 = np.array(list(zip(property1[:-1], property1[1:])))
    list_of_tuples_of_property2 = np.array(list(zip(property2[:-1], property2[1:])))
    combinations = [(x, y) for x, y in itertools.product(
        list_of_tuples_of_property1,
        list_of_tuples_of_property2
        )]
    return combinations


def _filter(
        property1_arr, dens_arr, property1_range, density_range):
    property1 = property1_range
    density = density_range

    idx_1 = set(_arr_filter(property1_arr, min_=property1[0], max_=property1[1]))
    idx_2 = set(_arr_filter(dens_arr, min_=density[0], max_=density[1]))

    idx = list(map(int, idx_1 & idx_2))
    return idx

def _arr_filter(arr, min_, max_):
    index = np.where((arr >= min_) & (arr <= max_))[0]
    return index