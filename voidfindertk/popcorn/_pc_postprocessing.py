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

"""Module for process data obtained from PopCorn void finder."""

# =============================================================================
# IMPORTS
# =============================================================================


import numpy as np

import pandas as pd

# =============================================================================
# FUNCTIONS
# =============================================================================



def get_properties(filename):
    """Parse the output file from the PopCorn Void Finder and extract \
    properties of voids and spheres.

    This function reads the output file, processes its contents, and returns
    two pandas DataFrames: one containing the properties of voids, and the
    other containing the properties of spheres. The function assumes a specific
    format for the input file, where each line contains space-separated values
    corresponding to the properties of voids and spheres.

    Parameters
    ----------
    filename : str
        The path to the output file from the PopCorn Void Finder.

    Returns
    -------
    voids : pandas.DataFrame
        A DataFrame containing the properties of voids. The columns are:
        - 'id': The identifier of the void (int).
        - 'n_mem': The number of members in the void (int).
        - 'volume': The volume of the void (float).
        - 'n_part': The number of particles in the void (int).
        - 'flag': A flag indicating void properties (int).
        - 'tracers': A list of tracers (1D array).

    sphere : pandas.DataFrame
        A DataFrame containing the properties of spheres. The columns are:
        - 'x': The x-coordinate of the sphere's center (float).
        - 'y': The y-coordinate of the sphere's center (float).
        - 'z': The z-coordinate of the sphere's center (float).
        - 'radius': The radius of the sphere (float).
        - 'fracvol': The fractional volume of the sphere (float).
        - 'level': The level of the sphere (int).
        - 'id': The identifier of the void to which the sphere belongs (int).

    Notes
    -----
    File format is the following:

    1. First integer value is the number of voids
    2. Lines of 5 elements are: "id", "n_mem", "volume", "n_part", "flag"
    3. Lines of 6 elements are: "x", "y", "z", "radius", "fracvol", "level"
    4. Remaining lines are integers, where "n_part" of them are whithin each
    void.
    """
    # Read the file, all lines of the file are in lines variable
    with open(filename, 'r') as file:
        lines = file.readlines()

    # We will look for lines with specific lenght and retrieve their values
    # See Notes. Here out_i refers to all the values of lines with i elements.
    out_5 = _splitline(lines, 5)
    out_6 = _splitline(lines, 6)
    out_1 = _splitline(lines, 1)

    # I will cast the values of the void tracers index to int
    out_1_ = list(map(int, np.concatenate(out_1)))

    out1,out2,out3,out4 = _recover_popcorn_parameters(out_5, out_6, out_1_)

    # For manipulation purposes i will cast outs to numpy arrays
    out2 = np.array(out2)
    out3 = np.array(out3)

    # Now it is time to build the dataframes for the void catalog and the
    # spheres catalog
    void_properties_names = ["id", "n_mem", "volume", "n_part", "flag", "tracers"]
    sphere_properties_names = ["x", "y", "z", "radius", "fracvol", "level", "id"]

    # Build a DataFrame for the void catalog
    popcorn_voids = pd.DataFrame(dict(zip(void_properties_names, [
    out2.T[0],
    out2.T[1],
    out2.T[2],
    out2.T[3],
    out2.T[4],
    out4
    ])))

    # Build a DataFrame for the spheres catalog
    spheres = pd.DataFrame(dict(zip(sphere_properties_names, [
    out3.T[0],
    out3.T[1],
    out3.T[2],
    out3.T[3],
    out3.T[4],
    out3.T[5],
    out3.T[6]
    ])))

    # Type Transformation
    spheres = spheres.astype(
        {
            "x": float,
            "y": float,
            "z": float,
            "radius": float,
            "fracvol": float,
            "level": int,
            "id":int
            })
    
    popcorn_voids = popcorn_voids.astype(
        {
            "id":int,
            "n_mem":int,
            "volume":float,
            "n_part":int,
            "flag":int,
        }
    )
    

    # A small sanity check
    if not popcorn_voids.shape[0]==out1:
        raise IndexError(
            "Different number of voids and properties found when retrieving \
                popcorn data")

    return popcorn_voids, spheres


# =============================================================================
# UTILS
# =============================================================================

def _splitline(lines, n_values):
    """For a list of lines split them by space and return the values of the
    lines that have n_values items.
    """
    out_values = []
    for line in lines:
        values = line.split()
        if len(values) == n_values:
            out_values.append(values)
        else:
            pass
    return out_values

def _recover_popcorn_parameters(out_5_, out_6_, out_1_):
    """This function recovers the line parameters of the popcorn output based
    on the output lenght values of the lines.
    """

    # First line is always the number of pop voids
    n_pop = out_1_[0]

    # Here we will save the tracers index
    tracers_index = []

    # Here we will append the values asociated to all lines of lenght 5 i.e:
    # "id", "n_mem", "volume", "n_part", "flag"
    # Each void has asociated one line of this kind because it refers to
    # global properties of a void
    line_5 = []

    # Here we will append the values of lines with lenght 6 , with values:
    # "x", "y", "z", "radius", "fracvol", "level"
    # For a single void there could be "n_part" lines of this kind, since it
    # refers to the member spheres of a void.
    line_6 = []


    # idx_ value is used for appendig the tracers within a void
    idx_ = 1

    # We will iterate over the lines of 5 elements.
    for idx, element in enumerate(out_5_):

        # And append their values to list line_5.
        line_5.append(element)

        # Now we have 2 for loops:

        # 1) This for loop will append lines of lenght 6, and will change each
        # element in the line appending the "id" value of the void, so each
        # line has now a reference of which void belongs to.
        for i in np.arange(idx + 1 , idx + 1 + int(element[1]), 1, dtype=int):
            line_6.append(out_6_[i]+ [int(element[0])])


        tracers_ = []
        # 2) This for loop is for appending th e tracers that belong to each
        # void.
        for j in np.arange(idx_ , idx_ + int(element[3]), 1, dtype=int):

            tracers_.append(out_1_[j])


            idx_ = j + 1

        tracers_index.append(tracers_)
    return n_pop, line_5, line_6, tracers_index