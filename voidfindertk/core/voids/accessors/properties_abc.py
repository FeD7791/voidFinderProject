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

from abc import ABC, abstractmethod


import attrs

import numpy as np

import pandas as pd


# =============================================================================
# METHOD
# =============================================================================


@attrs.define
class PropertiesABC(ABC):
    """Abstract Base Class for properties accessors."""

    def _filter_by_index(self, property, index: int | list | np.ndarray):
        """Filter the property by index.

        Parameters
        ----------
        index : int | list | np.ndarray
            Index to filter the property by.

        Returns
        -------
        filtered_property : object
            Filtered property.
        """
        return _property_filter(property, index)
    
    def _filter_by(self, property, min, max):
        return _arr_filter(property, min, max)
    
    @abstractmethod
    def filter_by_index(self):
        pass










def _property_filter(value, index):

    if isinstance(index, list):
        index = np.array(index)

    # Keep only iterables
    if isinstance(value, pd.DataFrame):
        # Reseting index since when doing prop.index could give
        # indexes outs of range.
        return (value.iloc[index]).reset_index(drop=True)
    elif isinstance(value, pd.Series):
        return value.to_numpy()[index]
    elif isinstance(value, list):
        return [value[idx] for idx in index]
    elif isinstance(value, np.ndarray):
        return np.array(value)[index]
    else:
        raise NotImplementedError(
            f"Type {type(value)} not implemented for filtering."
        )


def _arr_filter(arr, min_, max_):
    index = np.where((arr >= min_) & (arr <= max_))[0]
    return index