#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================


"""Table reader module."""


# =============================================================================
# IMPORTS
# =============================================================================
import os
import pickle
import warnings

from astropy import units as u

import pandas as pd


from .core import box

# =============================================================================
# FUNCTIONS
# =============================================================================


def to_pickle(obj, path_or_flag):
    """Saves object to pickle binary.

    Parameters
    ----------
        obj : any
            Object to be saved as binary.
        path_or_flag : str or bool
            If type(path_or_flag) is str then saves object to a path.
            If type(path_or_flag) is bool then saves object to current dir.
    """
    if path_or_flag:
        if isinstance(path_or_flag, (str, os.PathLike)):
            fname = path_or_flag
        else:
            fname = f"{obj.__class__.__name__}.pkl"

    with open(file=fname, mode="wb") as file:
        pickle.dump(obj=obj, file=file)


def load_from_pickle(filename):
    """Loads Void data from filename.

    Parameters
    ----------
        filename : file location of the pickle object (.pkl)

    Returns
    -------
        voidfindertk.Voids : Void object.
    """
    with open(filename, "rb") as f:
        return pickle.load(f)


def read_table(
        path_or_buffer, **kwargs):

    kwargs.setdefault("sep", r"\s+")
    kwargs.setdefault("usecols", [0, 1, 2, 3, 4, 5, 6])
    kwargs.setdefault("names", ["x", "y", "z", "vx", "vy", "vz", "m"])

    box_data = {}
    for key in ["size", "redshift", "cosmo"]:
        if key in kwargs.keys():
            value = kwargs.pop(key)
            box_data[key] = value


    # handle DataFrame input
    if isinstance(path_or_buffer, pd.DataFrame):
        data = path_or_buffer.copy()

        # ensure column names match expected ones
        if list(data.columns) != kwargs["names"]:
            data.columns = kwargs["names"][:len(data.columns)]
    else:
        data = pd.read_csv(path_or_buffer, **kwargs, header=None)

    # --- rest stays the same ---
    check_values = data.notnull().values.all()
    if not check_values:
        warnings.warn("There are some null or missing values, removing...")
        data = data.dropna()   # ⚠️ fix: you forgot assignment

    data.drop_duplicates(ignore_index=True, inplace=True)


    box_data = {
        name: data[name] if name in data.columns else None
        for name in ["x", "y", "z", "vx", "vy", "vz", "m"]
    }
    return box.Box(**box_data)


# def read_table(
#         path_or_buffer, **kwargs):

#     kwargs.setdefault("sep", r"\s+")
#     kwargs.setdefault("usecols", [0, 1, 2, 3, 4, 5, 6])
#     kwargs.setdefault("names", ["x", "y", "z", "vx", "vy", "vz", "m"])

#     box_data = {}
#     for key in ["size", "redshift", "cosmo"]:
#         if key in kwargs.keys():
#             value = kwargs.pop(key)
#             box_data[key] = value


#     # handle DataFrame input
#     if isinstance(path_or_buffer, pd.DataFrame):
#         data = path_or_buffer.copy()

#         # ensure column names match expected ones
#         if list(data.columns) != kwargs["names"]:
#             data.columns = kwargs["names"][:len(data.columns)]
#     else:
#         data = pd.read_csv(path_or_buffer, **kwargs, header=None)

#     # --- rest stays the same ---
#     check_values = data.notnull().values.all()
#     if not check_values:
#         warnings.warn("There are some null or missing values, removing...")
#         data = data.dropna()   # ⚠️ fix: you forgot assignment

#     data.drop_duplicates(ignore_index=True, inplace=True)


#     box_data = {
#         name: data[name] if name in data.columns else None
#         for name in ["x", "y", "z", "vx", "vy", "vz", "m"]
#     }
#     return box.Box(**box_data)