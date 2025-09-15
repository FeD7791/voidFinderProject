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


def read_table(path_or_buffer, **kwargs):
    """Input reader.

    Read a table from a file or buffer and returns a `box.Box` object.

    The table must contain 7 columns, with the following format:

    x y z vx vy vz m


    where:

    * `x`, `y`, and `z` are the coordinates of the box center
    * `vx`, `vy`, and `vz` are the velocities of the box center
    * `m` is the mass of the box

    Parameters
    ----------
        path_or_buffer: The path to the file or buffer containing the table.
        **kwargs: Keyword arguments to be passed to `pandas.read_csv()`.

    Returns
    -------
        A `box.Box` object containing the data from the table.

    """
    kwargs.setdefault("sep", r"\s+")
    kwargs.setdefault("usecols", [0, 1, 2, 3, 4, 5, 6])
    kwargs.setdefault("names", ["x", "y", "z", "vx", "vy", "vz", "m"])
    data = pd.read_csv(path_or_buffer, **kwargs, header=None)

    check_values = data.notnull().values.all()
    if not check_values:
        warnings.warn("There are some null or missing values, removing...")
        data.dropna()

    # Clean duplicates
    data.drop_duplicates(ignore_index=True, inplace=True)

    # We will generate Box properties only for columns that are provided
    box_data = {
        name: data[name] if name in kwargs["names"] else None
        for name in ["x", "y", "z", "vx", "vy", "vz", "m"]
    }
    the_box = box.Box(
        x=box_data["x"],
        y=box_data["y"],
        z=box_data["z"],
        vx=box_data["vx"],
        vy=box_data["vy"],
        vz=box_data["vz"],
        m=box_data["m"],
    )
    return the_box
