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
    def __repr__(self):
        names = ", ".join(vars(self).keys())
        return f"<Outputs: {names}>"

    def copy(self, deep=False):
        if deep:
            return Namespace(**copy.deepcopy(self.__dict__))
        else:
            return Namespace(**self.__dict__)

    @property
    def to_dict(self):
        return vars(self)


def repr(self_class):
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
