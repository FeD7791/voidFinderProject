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

"""Abstract Base Class for properties accessors."""

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC


import attrs

import numpy as np



from ..accessors.void_stacking import BinArray
from ....utils import validators, format_outputs


# =============================================================================
# METHOD
# =============================================================================


@attrs.define
class PropertiesABC(ABC):
    """Abstract Base Class for properties accessors."""

    _property: np.ndarray = attrs.field(converter=np.array)

    @property
    def property(self):
        """Get the property."""
        return self._property
    
    def __getitem__(self, index):
        return self._property[index]
    
    def __len__(self):
        """Property lenght"""
        return len(self._property)
    
    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)



    def _filtered_copy(self, filtered_property):
        # busca el alias que tiene el field "_property" en la subclase
        field = next(
            f for f in attrs.fields(type(self)) if f.name == "_property"
        )

        return attrs.evolve(self, **{field.alias: filtered_property})
    

    def filter_by_index(self, index: list | tuple | np.ndarray | BinArray):
        """Filter the property by index and return a filtered copy.

        Parameters
        ----------
        index : int | list | np.ndarray
            Index or indices to select.

        Returns
        -------
        PropertiesABC
            A new instance of the same class with the filtered property.
        """
        return self._filtered_copy(self._property[index])


    
    def filter_by_bins(self, bins) -> list:

        validators.isinstance_of(
            value=bins, obj=list | tuple | np.ndarray | BinArray)


        index = np.arange(len(self._property))

        digits = np.digitize(self._property, bins) - 1

        indexes = [index[digits==i] for i in bins]

        return indexes
    
    def filter_by_range(self, frange):

        validators.isinstance_of(
            frange, obj=list | tuple | np.ndarray | BinArray
            )

        return _arr_filter(arr=self._property, min_=frange[0], max_=frange[1])




def _arr_filter(arr, min_, max_):
    index = np.where((arr >= min_) & (arr <= max_))[0]
    return index