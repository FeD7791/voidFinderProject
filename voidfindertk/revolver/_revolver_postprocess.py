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

"""Revolver Postrprocess module."""

# =============================================================================
# IMPORTS
# =============================================================================


import pandas as pd

# =============================================================================
# POSTPROCESS
# =============================================================================


def get_revolver_properties(properties_filepath):
    """Read a Revolver void catalogue into a DataFrame.

    Parameters
    ----------
    properties_filepath : str or pathlib.Path
        Path to the Revolver void catalogue file.

    Returns
    -------
    pandas.DataFrame
        Void properties: ``id``, ``x``, ``y``, ``z``, ``radius``,
        ``delta_min``, ``delta_avg``, ``lambda_v`` and ``dens_ratio``.
    """
    return pd.read_csv(
        properties_filepath,
        sep=r"\s+",
        skiprows=2,
        names=[
            "id",
            "x",
            "y",
            "z",
            "radius",
            "delta_min",
            "delta_avg",
            "lambda_v",
            "dens_ratio",
        ],
    )
