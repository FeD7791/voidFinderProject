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
import pathlib

import pandas as pd


from .core import catalogue
from .utils import validators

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
        path_or_buffer:pathlib.Path | str | pd.DataFrame,
        name:str,
        cosmo:catalogue.cosmology.VFTKCosmology,
        **kwargs):

    kwargs.setdefault("sep", r"\s+")
    validators.isinstance_of(
        value=path_or_buffer,
        obj=pathlib.Path | str | pd.DataFrame,
        name="path_or_buffer"
    )
    validators.isinstance_of(
        value=name,
        obj=str,
        name="name"
    )
    validators.isinstance_of(
        value=cosmo,
        obj=catalogue.cosmology.VFTKCosmology,
        name="cosmo"
    )


    # handle DataFrame input
    if isinstance(path_or_buffer, pd.DataFrame):
        data = path_or_buffer.copy()
        return catalogue.Catalogue(
            data=data,
            cosmo=cosmo,
            name=name
            )

    else:
        data = pd.read_table(path_or_buffer, **kwargs, header=None)
        return catalogue.Catalogue(
            data=data,
            cosmo=cosmo,
            name=name
            )
