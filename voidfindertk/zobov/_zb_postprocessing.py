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

"""Contains functions to parse output files from the ZOBOV void finder."""

# =============================================================================
# IMPORTS
# =============================================================================

import ctypes
import struct


import numpy as np

import pandas as pd

from voidfindertk.utils import periodicity


# =============================================================================
# FILE PARSERS
# =============================================================================
def parse_zones_in_void_output(
    *, executable_path, input_file_path, output_file_path
):
    """
    Parse tracers in zones output using a C library.

    Parameters
    ----------
    executable_path : str
        Path to the C library executable.
    input_file_path : str
        Path to the input file with tracers in zones data.
    output_file_path : str
        Path where the parsed output will be saved.

    Notes
    -----
    Uses ctypes to call a C function for parsing tracers in zones output.
    """
    # Get library
    clibrary = ctypes.CDLL(str(executable_path), mode=ctypes.RTLD_GLOBAL)

    # Input argtypes
    clibrary.process_files.argtypes = [ctypes.c_char_p, ctypes.c_char_p]

    # Call function
    clibrary.process_files(
        str(input_file_path).encode(), str(output_file_path).encode()
    )


def parse_tracers_in_zones_output(
    *, executable_path, input_file_path, output_file_path
):
    """
    Parse tracers in zones output using a C library.

    Parameters
    ----------
    executable_path : str
        Path to the C library executable.
    input_file_path : str
        Path to the input file with tracers in zones data.
    output_file_path : str
        Path where the parsed output will be saved.

    Notes
    -----
    Uses ctypes to call a C function for parsing tracers in zones output.
    """
    # Get library
    clibrary = ctypes.CDLL(str(executable_path), mode=ctypes.RTLD_GLOBAL)

    # Input argtypes
    clibrary.get_tracers_in_zones.argtypes = [ctypes.c_char_p, ctypes.c_char_p]

    # Call function
    clibrary.get_tracers_in_zones(
        str(input_file_path).encode(), str(output_file_path).encode()
    )


# =============================================================================
# FILE READERS
# =============================================================================


def _get_tracers_in_zones(*, tracers_in_zones_path):
    """
    Read a file containing tracers in zones information and returns the \
    tracers associated with each zone.

    Parameters
    ----------
    tracers_in_zones_path : str
        Path to the file that contains information about tracers in each zone.


    Returns
    -------
    list of numpy.ndarray
        A list where each element is a NumPy array containing the tracer
        indices (as integers) corresponding to each zone. The list is ordered
        by the ascending index of the "CoreParticle" for each zone.

    """
    with open(tracers_in_zones_path, "r") as f:  # Read Parsed file
        zones_tracers = f.readlines()

    # List that will hold for each entrance, an array of member tracers
    tracers_in_zones = []

    for i, zp in enumerate(zones_tracers):
        # Deal with the format of the tracers in zones file
        if zp.startswith(" Nparticles"):
            tracers = np.array(zones_tracers[i + 2].split(" ")[:-1], dtype=int)
            # tracer[0] = CoreParticle index
            # tracers_in_zones is sorted in ascending order of CoreParticle
            # values.
            tracers_in_zones.append(tracers)

    return tracers_in_zones


def _get_zones_in_void(zones_in_void_file_path):
    """
    Get zones belonging to voids.

    Read the output file containing zones in each void and returns an array
    maping zones to the void they belong.

    Parameters
    ----------
    zones_in_void_file_path : str
        Path to the output file containing zones in each void

    Returns
    -------
    list of numpy.ndarray
        A list of numpy arrays where the first element of each array is an
        index. The following elements are the zones inside the void, with
        the void index being the same as the first element of the array.

        Void# in txt file is the same as first element of each array.
    """
    with open(zones_in_void_file_path, "r") as f:
        zones = f.readlines()
    zones_in_void = [np.array(zone.split(), dtype=int) for zone in zones[2:]]
    return zones_in_void


# =============================================================================
# MAIN POSTPROCESS
# =============================================================================


def get_tracers_in_voids(
    *, tracers_in_zones_path, zones_in_void_path, jozov_output_path
):
    """
    Construct tracer-to-void assignments and properties from ZOBOV outputs.

    This function combines the three main ZOBOV outputs:
    
    - Tracers-in-zones (from parsed file).
    - Zones-in-voids (from parsed file).
    - Void properties (from JOZOV output text).
    
    It produces a properties DataFrame annotated with tracer memberships and
    a list of tracer indices grouped by void.

    Parameters
    ----------
    tracers_in_zones_path : str or path-like
        Path to the parsed file containing tracers belonging to each zone.
    zones_in_void_path : str or path-like
        Path to the parsed file containing zone-to-void assignments.
    jozov_output_path : str or path-like
        Path to the JOZOV ASCII output containing void properties.

    Returns
    -------
    tuple
        A tuple containing:
        
        - properties_dataframe : pandas.DataFrame
            Void properties table with an additional column
            ``"Tracers_in_void"`` listing tracer indices for each void.
        - tracers_in_voids : list of numpy.ndarray
            A list of NumPy arrays, where each array contains the indices
            of tracers belonging to a given void.
    
    Notes
    -----
    - Tracer indices are consistent with the Box input object provided to
      ZOBOV.
    - The tracer membership for each void is built by concatenating all
      tracers from the zones assigned to that void.
    - The void index used follows the ``Void#`` field in the JOZOV output.
    """
    # Get properties as dataframe
    properties_dataframe = pd.read_csv(
        jozov_output_path,
        sep=r"\s+",
        header=1,
    )
    # Get the tracers in zones from the parsed file
    # tracers_in_zones is a dict where each key is CoreParticle index value.
    # keys is sorted in ascending order of CoreParticle values.
    tracers_in_zones = _get_tracers_in_zones(
        tracers_in_zones_path=tracers_in_zones_path
    )
    # Get the zones in each void from the parsed file
    zones_in_void = _get_zones_in_void(
        zones_in_void_file_path=zones_in_void_path
    )

    # Sort by CoreParticle ascending
    df = properties_dataframe.sort_values(by=["CoreParticle"])
    df["tinz"] = tracers_in_zones
    tinv = []

    for zone in zones_in_void:
        # Get all the indexes of tracers that are in each zone , then ...
        # ... merge them into single array that contains all the indexes of...
        # ... tracers that are inside a void that is form by the combination
        # ... of these zones.
        df_cut = df[df["FileVoid#"].isin(list(zone))]
        indx_tracers_in_void = np.concatenate(np.array(df_cut["tinz"]))
        # Index of tracers in zobov goes from [0,N]
        # You can confirm this by loking at the min value index for tracers
        # asociated with Void# = 1, min value goes from 0

        # Hierarchy: The void that will have this tracers assigned is the...
        # ...void with lowest "Void#"
        tinv.append((np.min(df_cut["Void#"]), indx_tracers_in_void))

    # Sort array based on the first value of tuples.

    tinv.sort(key=lambda x: x[0])
    tinv = [p[1] for p in tinv]

    properties_dataframe["Tracers_in_void"] = tinv
    # to test : len of tracers in Void elements should be the same as the
    # correlated Void#Part
    return properties_dataframe, tinv


# =============================================================================
# CENTERS
# =============================================================================


def get_center_method(center_method):
    """
    Select the function used to compute void centers.

    Parameters
    ----------
    center_method : {"barycenter", "core_particle"}
        String identifier of the method to compute void centers:
        
        - ``"barycenter"`` : Uses a volume-weighted barycentre of all tracers.
        - ``"core_particle"`` : Uses the position of the core particle.

    Returns
    -------
    callable
        A function implementing the selected center method. The callable
        accepts ``properties_df`` and ``box`` (and optionally extra kwargs)
        and returns an array of void centers.

    Raises
    ------
    ValueError
        If an unsupported ``center_method`` string is provided.

    Examples
    --------
    >>> center_fn = get_center_method("barycenter")
    >>> centers = center_fn(
    ...     tracers_volumes_file_path="voloutput_vozinit.dat",
    ...     tracers_in_voids=tinv,
    ...     box=box
    ... )
    """
    """Perform method selection based on string reference."""
    if center_method == "barycenter":
        return _centers_barycentre_method
    if center_method == "core_particle":
        return _center_core_particle_method
    else:
        raise ValueError("This center_method is not available!")


# =============================================================================
# CENTERS 1) By Core Particle
# =============================================================================


def _center_core_particle_method(*, properties_df, box, **kwargs):
    """
    Extract the coordinates of core particles from a simulation box.

    This function retrieves the (x, y, z) coordinates from the given `box`
    and selects only the core particles based on indices provided in
    `properties_df["CoreParticle"]`.

    Parameters
    ----------
    properties_df : pandas.DataFrame
        A DataFrame containing at least a "CoreParticle" column, which
        holds indices indicating the core particles to extract.
    box : object
        An object with an attribute `arr_` containing `x`, `y`, and `z`
        attributes, representing spatial coordinates.

    Returns
    -------
    numpy.ndarray
        A `(N, 3)` array containing the (x, y, z) coordinates of the selected
        core particles.

    """
    x = box.arr_.x
    y = box.arr_.y
    z = box.arr_.z
    indx = properties_df["CoreParticle"]
    xyz = np.column_stack((x, y, z))
    return xyz[indx]


# =============================================================================
# CENTERS 2) By Baricentre
# =============================================================================


def _read_volume_file(*, filename):
    """
    Read data from the binary volume file and return it as a NumPy array.

    Parameters
    ----------
    filename : str
        The path to the binary volume file containing the volume data. This
        file contains the volumes of the voronoi cells where each particle is
        in.

    Returns
    -------
    volumes : numpy.ndarray
        A 1-D NumPy array of type `np.float32` containing the volume data read
        from the binary file.

    Notes
    -----
    The indexes of the returned array are directly related to the tracers
    index in the box object.

    Examples
    --------
    >>> volumes = read_volume_file(filename='voloutput_vozinit.dat')
    >>> print(volumes)
    [1.234 5.678 9.101]
    """
    with open(filename, "rb") as f:
        # Read number of tracers
        number_voids = struct.unpack("i", f.read(4))[0]
        # Read volumes
        volumes = np.zeros(number_voids, dtype=np.float32)
        for i in range(number_voids):
            volume = struct.unpack("d", f.read(8))[0]
            volumes[i] = np.float32(volume)
    return volumes


def _get_tracers_xyz(*, box):
    """
    Get the x,y,z coordinates of the tracers inside the box.

    Parameters
    ----------
    box : Object Box
        Object that holds the properties of the input tracers

    Returns
    -------
    xyz_arr : numpy.array
        Array of N rows, 3 cols where each row is the x,y,z position of a
        tracer.
    """
    tracer_x = box.arr_.x
    tracer_y = box.arr_.y
    tracer_z = box.arr_.z
    xyz_arr = np.stack([tracer_x, tracer_y, tracer_z], axis=1)
    return xyz_arr


def _centers_barycentre_method(
    *, tracers_volumes_file_path, tracers_in_voids, box, **kwargs
):
    """
    Calculate the center by barycentre method of each void.

    Parameters
    ----------
    tracers_volumes_file_path : pathlike object, str
        Path to binary file that holds volumes fund by ZOBOV Void Finder.
    tracers_in_voids : list
        List of indexes of all the tracers within voids.
    box : Object
        Box Object that holds information about the tracers data.

    Returns
    -------
    centers : list
        List of (x,y,z) coordinates of each void center.

    """
    # Get volumes
    tracer_volumes = _read_volume_file(filename=tracers_volumes_file_path)
    # Get tracers xyz coords
    tracers_xyz = _get_tracers_xyz(box=box)
    # boxsize
    boxsize = box.size()
    # Get centers
    centers = []
    for index in tracers_in_voids:
        center = periodicity.find_barycenter(
            arr=tracers_xyz[index],
            box_length=boxsize,
            weights=tracer_volumes[index],
            ref=None,
        )
        centers.append(center)
    centers = np.array(centers)
    return centers
