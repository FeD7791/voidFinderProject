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

"""Format Outputs Module."""

# =============================================================================
# IMPORTS
# =============================================================================
import copy
import inspect
import types

import numpy as np

# =============================================================================
# FUNCTIONS
# =============================================================================


def kwargs_filter(kwargs, filter_values: list):
    """Separates kwargs keys in filter_values into a new dict.

    Parameters
    ----------
        kwargs : dict
            Input dict to separate keys and values.
        filter_values : list
            List of values to filter.
    Return
    ------
        filtered_kwargs : dict
            New filtered dict
    """
    filtered_kwargs = {
        key: value for key, value in kwargs.items() if key in filter_values
    }

    return filtered_kwargs


class Namespace(types.SimpleNamespace):
    """``types.SimpleNamespace`` used to group outputs."""

    def __repr__(self):
        """Return the string representation."""
        names = ", ".join(vars(self).keys())
        return f"<Outputs: {names}>"

    def copy(self, deep=False):
        """Return a copy of the namespace.

        Parameters
        ----------
        deep : bool, default False
            If True, copy the attribute values with ``copy.deepcopy``;
            otherwise the new namespace shares them.

        Returns
        -------
        Namespace
        """
        if deep:
            return Namespace(**copy.deepcopy(self.__dict__))
        else:
            return Namespace(**self.__dict__)

    @property
    def to_dict(self):
        """Attributes of the namespace as a dict (``vars(self)``)."""
        return vars(self)

    def save_to_txt(self, filename="namespace.txt", fmt="%.6f"):
        """Save numeric attributes to a text file with headers.

        Parameters
        ----------
        filename : str
            The output file path.
        fmt : str
            Format for the numbers (default "%.6f").
        """
        d = vars(self)
        keys = []
        values = []
        for key, value in d.items():
            if value.ndim == 1:
                keys.append(key)
                values.append(value)
            elif value.ndim > 1:
                print(f"Skipping attribute '{key}' with ndim={value.ndim}")
            else:
                print(f"Skipping attribute '{key}' since is not a numpy array")
        arr = np.column_stack(values)
        header = " ".join(keys)
        np.savetxt(filename, arr, fmt=fmt, header=header, delimiter=",")
        print(
            "Namespace numeric attributes saved as text with headers in "
            f"'{filename}'"
        )


def repr(self_class):
    """Short representation listing the public properties and methods.

    Parameters
    ----------
    self_class : object
        Instance to represent.

    Returns
    -------
    str
        ``<ClassName properties=[...] methods=[...]>``; methods whose name
        starts with ``_`` are omitted.
    """
    cls_name = self_class.__class__.__name__

    # collect properties
    props = [
        name
        for name, obj in inspect.getmembers(self_class.__class__)
        if isinstance(obj, property)
    ]

    # collect methods (skip dunders, skip abstractmethod wrapper objects)
    methods = [
        name
        for name, obj in inspect.getmembers(
            self_class.__class__, inspect.isfunction
        )
        if not name.startswith("_")
    ]

    return f"<{cls_name} properties={props} methods={methods}>"
