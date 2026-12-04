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

"""Module for process data obtained from PopCorn void finder."""

# =============================================================================
# IMPORTS
# =============================================================================


import numpy as np

import pandas as pd

# =============================================================================
# FUNCTIONS
# =============================================================================


def build_tracers_file_from_voids(voids, filename):
    """Write the tracers of a void catalogue in the PopCorn input format.

    Each row holds a zero mass, the position and zero velocities.

    Parameters
    ----------
    voids : Voids
        Void catalogue whose ``box`` holds the tracers.
    filename : str or pathlib.Path
        Output file path.
    """
    xyz = voids.box.xyz_
    mxyz = np.column_stack((np.zeros(len(xyz)), xyz))
    n_xyz_v_xyz = np.column_stack((mxyz, np.zeros((len(xyz), 3))))
    np.savetxt(filename, n_xyz_v_xyz)


def build_popcorn_spheres_file_from_voids(voids, delta, filename):
    """Write the voids of a catalogue as a PopCorn spheres file.

    Each row holds an id (starting at 1), the radius, the centre and
    ``delta``.

    Parameters
    ----------
    voids : Voids
        Void catalogue with ``radius`` in its properties and centres.
    delta : float
        Density contrast assigned to every sphere.
    filename : str or pathlib.Path
        Output file path.
    """
    radius = np.asarray(voids.properties_.radius, dtype=float)
    centers = np.asarray(voids.centers_, dtype=float)
    id = np.arange(1, len(voids) + 1, 1)
    delta = np.ones(len(voids)) * delta
    sphfile_elements = np.column_stack((id, radius, centers, delta))
    np.savetxt(
        filename,
        sphfile_elements,
        fmt=["%6d", "%20.15e", "%20.15e", "%20.15e", "%20.15e", "%20.15e"],
        delimiter="    ",
    )


def get_properties(filename):
    """Parse the output file from the PopCorn Void Finder and extract \
    properties of voids and spheres.

    Parameters
    ----------
    filename : str
        The path to a PopFile or RawpopFile written by the PopCorn Void
        Finder.

    Returns
    -------
    voids : pandas.DataFrame
        A DataFrame containing the properties of voids. The columns are:
        - 'id': The identifier of the void, the id of its root sphere (int).
        - 'n_mem': The number of member spheres in the void (int).
        - 'n_part': The number of tracers in the void (int).
        - 'volume': The volume of the void (float).
        - 'delta': The integrated density contrast of the void (float).
        - 'tracers': The tracer IDs inside the void (1D array).
    spheres : pandas.DataFrame
        A DataFrame containing the properties of spheres. The columns are:
        - 'x', 'y', 'z': The center of the sphere (float).
        - 'radius': The radius of the sphere (float).
        - 'volume': The accumulated volume of the void up to this sphere
          (float).
        - 'delta': The accumulated density contrast of the void up to this
          sphere (float).
        - 'level': The order of the sphere in the void, 0 being the root
          sphere (int).
        - 'id': The identifier of the void to which the sphere belongs (int).

    Notes
    -----
    Each void is written as:
    1. A header line: "root_id", "n_spheres", "n_tracers", "volume", "delta".
    2. "n_spheres" lines: "x", "y", "z", "radius", "acc_volume", "acc_delta".
    3. "n_tracers" lines with a tracer ID (row index of the tracer file).
    """
    with open(filename, "r") as file:
        lines = [line.split() for line in file if line.strip()]

    void_rows, sphere_rows, tracers = [], [], []
    i = 0
    while i < len(lines):
        root_id, n_mem, n_part, volume, delta = lines[i]
        root_id, n_mem, n_part = int(root_id), int(n_mem), int(n_part)
        void_rows.append([root_id, n_mem, n_part, float(volume), float(delta)])

        for level, sphere in enumerate(lines[i + 1 : i + 1 + n_mem]):
            sphere_rows.append([*map(float, sphere), level, root_id])

        start = i + 1 + n_mem
        tracers.append(
            np.array([int(t[0]) for t in lines[start : start + n_part]])
        )
        i = start + n_part

    popcorn_voids = pd.DataFrame(
        void_rows, columns=["id", "n_mem", "n_part", "volume", "delta"]
    )
    popcorn_voids["tracers"] = tracers

    spheres = pd.DataFrame(
        sphere_rows,
        columns=["x", "y", "z", "radius", "volume", "delta", "level", "id"],
    )
    return popcorn_voids, spheres
