#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

"""Module for performing void cleaning."""

# =============================================================================
# IMPORTS
# =============================================================================


import ctypes
import os
import pathlib
import shutil
import tempfile

import grispy as gsp

import numpy as np

import pandas as pd



from .....utils import install_assistant


# =============================================================================
# CONSTANTS
# =============================================================================

# Column names for DataFrames
_CENTER_COLUMNS = ["x", "y", "z"]
_CATALOGUE_COLUMNS = ["x", "y", "z", "rad", "param"]

# Temporary file naming
_TEMP_DIR_SUFFIX = "cbl_cleaner"
_INPUT_TRACERS_FILENAME = "input_tracers.txt"
_INPUT_CENTERS_FILENAME = "input_xyz_rad.txt"
_CLEANED_CATALOGUE_FILENAME = "cleaned_catalogue.txt"

# C library configuration
_CLEANER_LIB_NAME = "libcleaner.so"
_CLEANER_LIB_MODE = ctypes.RTLD_GLOBAL
_CLEANER_LIB_PATH = (
    pathlib.Path(os.path.dirname(os.path.abspath(__file__)))
    / _CLEANER_LIB_NAME
)

# C library function argument types
_CBL_ARGTYPES = [
    ctypes.c_char_p,  # file_voids
    ctypes.c_char_p,  # file_tracers
    ctypes.c_double,  # ratio
    ctypes.c_bool,  # initial_radius
    ctypes.POINTER(ctypes.c_double),  # delta_r_min
    ctypes.POINTER(ctypes.c_double),  # delta_r_max
    ctypes.c_double,  # threshold
    ctypes.c_char_p,  # output_path
    ctypes.c_bool,  # ol_criterion
    ctypes.c_bool,  # rescale
    ctypes.c_bool,  # checkoverlap
]


# =============================================================================
# CLEANER INTERFACE
# =============================================================================


def get_cleaner(*, cleaner_method):
    """Return the appropriate cleaner function based on the specified method.

    Parameters
    ----------
    cleaner_method : str
        The cleaning method to use. Must be one of:
        - `"overlap"`: Uses `_overlap_cleaner`.
        - `"cbl"`: Uses `_cbl_cleaner`.

    Returns
    -------
    function
        The corresponding cleaner function.

    Raises
    ------
    ValueError
        If an invalid `cleaner_method` is provided.
    """
    if cleaner_method == "overlap":
        return _overlap_cleaner
    if cleaner_method == "cbl":
        # Verify if cbl is installed
        install_assistant.cbl_installation_assistant()
        return _cbl_cleaner
    else:
        raise ValueError(f"{cleaner_method} in not a valid cleaner method")


# =============================================================================
# DEFAULT CLEANER
# =============================================================================


# def _overlap_cleaner(center, radius, boxsize, **kwargs):
#     """Remove overlapping voids based on their centers and radii by \
#     comparing the distances between void centers and their combined radii.

#     This function identifies pairs of voids that overlap (based on the sum of
#     their radii) and removes the void with the smaller radius from each
#     overlapping pair. If there are multiple overlaps, only the largest void is
#     retained in each pair.

#     Parameters
#     ----------
#     center : array_like, shape (n, 3)
#         A 2D array containing the (x, y, z) coordinates of the centers of the
#         voids. `n` represents the number of void centers.

#     radius : array_like, shape (n,)
#         A 1D array containing the radii of the voids. Each entry corresponds
#         to the radius of the void with the same index in the `center` array.

#     kwargs : keyword arguments, optional
#         Additional parameters that can be passed for further customization.
#         These are not currently used within the function, but they allow for
#         future extensions.

#     Returns
#     -------
#     v_idx : ndarray
#         Indexes of the voids that do not overlap with any other voids.

#     Raises
#     ------
#     Warning
#         If all voids overlap and have the same radius, a warning is raised
#         stating that all voids overlap and none are retained.

#     Notes
#     -----
#     This function computes a distance matrix between all pairs of void centers
#     and checks for overlaps by comparing the distance between the centers with
#     the sum of their radii. Voids with smaller radii in overlapping pairs are
#     removed from the results.

#     """
#     size = len(center)

#     # This matrix has zeros at diagonals
#     # tree = cKDTree(center, boxsize=boxsize)
#     # dist, _ = tree.query(center, k=size)
#     delta = center[:, None, :] - center[None, :, :]
#     delta -= boxsize * np.round(delta / boxsize)
#     dist = np.linalg.norm(delta, axis=-1)

#     # Matrix with entrances r[i]+r[j]
#     matrix0 = np.vstack([radius] * len(center))
#     # np.eye(size)*2*radius will make diagonal elements zero in mat r[i]+r[j]
#     matrix_ = matrix0 + matrix0.T - np.eye(size) * (2 * radius) - dist
#     v_idx = np.unique(
#         [
#             np.where(col >= 0)[0][np.argmax(radius[np.where(col >= 0)[0]])]
#             for col in matrix_
#         ]
#     )

#     return v_idx

def _overlap_cleaner(center, radius, boxsize, box_min=0, **kwargs):

    grid = gsp.GriSPy(center, N_cells=64)

    periodic = {
        0: (box_min, box_min + boxsize),
        1: (box_min, box_min + boxsize),
        2: (box_min, box_min + boxsize),
    }
    grid.set_periodicity(periodic, inplace=True)

    near_dist, near_ind = grid.nearest_neighbors(center, n=len(center))
    # First element of near_dist and near_ind refers to the point itself, so we ignore it
    # Second element is the distance to the nearest neighbor, and the corresponding index in near_ind
    # it is useful to vstack them so we deal with matrices instead of lists of arrays
    # In a vstack we ignore first column
    # Second column then is the data of the nearest neighbor.

    # Get the radius of the nearest neighbor for each point
    # This matrix has the radius ordered from the closest to the furthest neighbor

    index_matrix = np.vstack(near_ind)
    distances = np.vstack(near_dist)


    radius_ordered = np.vstack([radius[idx] for idx in index_matrix])
    
    distances = np.vstack(near_dist)

    examination_matrix = distances - radius_ordered
    # The critical values are the negativa ones. You can examine each row
    # to search for all the negative values of this matrix.

    bool_mask = examination_matrix < 0




    argmax_indexes = [np.argmax(radius[bool_mask_]) for radius, bool_mask_ in zip(radius_ordered, bool_mask)]
    indexes = [list(np.sort(idx[bool_mask_])) for idx, bool_mask_ in zip(index_matrix, bool_mask)]

    index_to_remove = [[v for j, v in enumerate(idx) if j != argmax_idx] for idx, argmax_idx in zip(indexes, argmax_indexes)]
    # deduplicate
    unique = {tuple(np.sort(arr)) for arr in indexes}

    # convert once
    sets = [set(t) for t in unique]

    # sort by size
    sets.sort(key=len, reverse=True)

    cleaned = []
    for s in sets:
        if not any(s.issubset(t) for t in cleaned):
            cleaned.append(list(s))

    import ipdb; ipdb.set_trace()
    final_indexes 
    size = len(center)

    # Periodic distances
    delta = center[:, None, :] - center[None, :, :]
    delta -= boxsize * np.round(delta / boxsize)
    dist = np.linalg.norm(delta, axis=-1)

    # Overlap condition: r_i + r_j - d_ij >= 0
    overlap = (radius[:, None] + radius[None, :] - dist) >= 0


    np.fill_diagonal(overlap, True)

    selected = []

    for i in range(size):
        idx = np.where(overlap[i])[0]

        # Safety (should not happen now, but just in case)
        if idx.size == 0:
            selected.append(i)
            continue

        # Keep the largest radius in the overlapping group
        j = idx[np.argmax(radius[idx])]
        selected.append(j)

    return np.unique(selected)

# =============================================================================
# CBL CLEANER
# =============================================================================


def _cbl_cleaner(
    center,
    radius,
    box,
    *,
    # temp directory
    temporal_dir_path=".",
    clean_directory=True,
    # cbl parameters:
    # Initial radio pruning
    initial_radius=True,
    delta_r_min=10.0,
    delta_r_max=100.0,
    # Density contrast
    ratio=1.5,
    # Central density
    threshold=0.2,
    # Overlap
    ol_crit="central_density",
    checkoverlap=True,
    # Other
    rescale=False,
    **kwargs,
):
    """Set working directories and input files to perform the CBL cleaning \
    using the function _cbl_cleaner_interface.

    Parameters
    ----------
    center : array_like
        An array of shape (n, 3), where n is the number of void centers,
        containing the (x, y, z) positions of the void centers.

    radius : array_like
        An array of shape (n,), where n is the number of void centers,
        containing the radius of the voids.

    box : object
        An object representing the box that contains properties of tracers.
        The structure of this object is assumed to be specific to the
        implementation and is passed to other functions for saving tracers and
        centers.

    temporal_dir_path : str, optional
        The path to the temporary directory where files will be stored during
        the process. Default is the current directory (`'.'`).

    clean_directory : bool, optional
        If True, the temporary directory and files will be removed after the
        function completes. Default is True.

    ratio : float, optional
        Variable of compute_densityContrast(tracers_catalogue, ChM, ratio), it
        allows to get r_in, r_out.
            Forbiden values:
                ratio=1 : r_in = r_out
                ratio>3
                ratio=0
        Default is 1.5.

    initial_radius : bool, optional
        If True, the initial radius will be considered during the cleaning
        process. Default is True.

    delta_r_min : float, optional
        Minimum delta radius for void cleaning.
        Default is 10.0.

    delta_r_max : float, optional
        Maximum delta radius for void cleaning.
        Default is 100.0.

    threshold : float, optional
        Variable for compute_centralDensity and Radius Rescaling step.
        Default is 0.2.

    ol_crit : {density_contrast, central_density} , default = central_density
        Criterion for removing Overlapping voids.
        Only used when checkoverlap = True


    rescale : bool, optional
        If True, rescaling is applied during the cleaning process.
        Default is False.

    checkoverlap : bool, optional
        If True, overlap checks will be performed during the cleaning.
        Default is True.

    kwargs : keyword arguments, optional
        Additional parameters passed to other functions in the workflow,
        typically to control additional options in the cleaning process. The
        exact parameters depend on the implementation of the specific cleaning
        functions.

    Returns
    -------
    tuple of (ndarray, ndarray)
        - centers : ndarray
            The cleaned (x, y, z) positions of the void centers, sorted by the
            norm of their positions.
        - radius : ndarray
            The cleaned radius values of the voids, sorted in the same order
            as the centers.

    Notes
    -----
    This function creates a temporary working directory, where it saves input
    files and calls the CBL cleaning interface to process the void centers and
    radii. After the cleaning is completed, the function reads the cleaned
    catalogue, removes the temporary directory (if requested), and returns the
    cleaned and sorted void centers and radii.

    """
    # Temporal Directory
    directory_path = pathlib.Path(
        tempfile.mkdtemp(suffix=_TEMP_DIR_SUFFIX, dir=temporal_dir_path)
    )
    cleaned_catalogue_path = (
        pathlib.Path(directory_path) / _CLEANED_CATALOGUE_FILENAME
    )
    # Setting variables
    input_tracers_path = directory_path / _INPUT_TRACERS_FILENAME
    input_centers_path = directory_path / _INPUT_CENTERS_FILENAME

    # Overlap criterion
    if ol_crit == "density_contrast":
        _crit = True
    elif ol_crit == "central_density":
        _crit = False
    else:
        raise ValueError("Not a valid overlap Criterion variable")

    _save_xyz_tracers(box=box, path=input_tracers_path)
    _save_r_eff_center(centers=center, r_eff=radius, path=input_centers_path)
    _cbl_cleaner_interface(
        file_voids=input_centers_path,
        file_tracers=input_tracers_path,
        ratio=ratio,
        initial_radius=initial_radius,
        delta_r_min=delta_r_min,
        delta_r_max=delta_r_max,
        threshold=threshold,
        output_path=cleaned_catalogue_path,
        ol_crit=_crit,
        rescale=rescale,
        checkoverlap=checkoverlap,
    )

    centers, radius = _read_cleaned_catalogue(
        cleaned_catalogue_path=cleaned_catalogue_path
    )
    centers_norm = np.linalg.norm(centers, axis=1)
    # Remove temporal dir and files?
    if clean_directory:
        shutil.rmtree(directory_path)
    # Return arrays sorted ascending
    return centers[np.argsort(centers_norm)], radius[np.argsort(centers_norm)]


def _cbl_cleaner_interface(
    *,
    file_voids,
    file_tracers,
    ratio,
    initial_radius,
    delta_r_min,
    delta_r_max,
    threshold,
    output_path,
    ol_crit,
    rescale,
    checkoverlap,
):
    """
    Perform the CBL cleaning over a void catalogue.

    The cleaning is done by providing radius and center coordinates of a
    void catalogue provided by a void finder method.

    Parameters
    ----------
    file_voids : str
    Path to the file that holds a void catalogue. By default
    the first 4 columns are going to be considered as inputs for
    x,y,z,r_eff where x,y,z are the barycentre of the void (see
    get_center_and_radii).

    file_tracers : str
    Path to the file that holds the input tracers. By default the first 3
    columns of the file are considered as inputs x,y,z refering to the
    positions of each tracer.

    ratio : float (0 < ratio < 1)
    Distance from the void centre at which the density contrast is
    evaluated in units of the void radius. Ex: ratio = 0.1
    =>  10% of the void radius lenght

    initial_radius : bool
    If true erase voids with effective radii outside a given range delta_r.

    delta_r : list
    Interval of accepted radii. Voids whose effective radius do not belong
    to a selected range delta_r = delta_r = r_max - r_min for [r_min,r_max]
    are erased.

    threshold : float
    Erase voids with underdensities higher than a given threshold.


    output_path : str
    Path to the output cleaned catalogue.

    ol_crit : bool
    The criterion for the overlap step.
        True : The void with the lower density constrast is rejected.
        False : The void with the higher central density is rejected.

    Notes
    -----
    This function calculates the central density and the density contrast
    automatically using the ratio input variable.

    The central density (in units of the average density) is
    computed as the density of a sphere centred in the void centre and
    with radius R = ratio * R_eff.

    The density contrast is the ratio between the central density and the
    density within the sphere centred in the void centre and with radius:
    R = R_eff
    """
    # Prepare variables
    file_voids_bytes = str(file_voids).encode("utf-8")
    file_tracers_bytes = str(file_tracers).encode("utf-8")

    delta_r_min_pointer = (ctypes.c_double * 1)(delta_r_min)
    delta_r_max_pointer = (ctypes.c_double * 1)(delta_r_max)
    output_path_bytes = str(output_path).encode("utf-8")

    # C LIBRARY LOADING
    # This has to be done inside the function to avoid issues with importing
    cleaner_lib = ctypes.CDLL(str(_CLEANER_LIB_PATH), mode=_CLEANER_LIB_MODE)
    cleaner_lib.process_catalogues.argtypes = _CBL_ARGTYPES
    cleaner_lib.process_catalogues.restype = None

    # Call the C++ function
    cleaner_lib.process_catalogues(
        file_voids_bytes,
        file_tracers_bytes,
        ratio,
        initial_radius,
        delta_r_min_pointer,
        delta_r_max_pointer,
        threshold,
        output_path_bytes,
        ol_crit,
        rescale,
        checkoverlap,
    )


def _save_r_eff_center(*, centers, r_eff, path):
    """
    Save centers and effective radii to a tab-separated values file.

    Parameters
    ----------
    centers : array-like, shape (n_samples, 3)
        An array or list of coordinates representing the centers. Each entry
        should be a sequence of three values, corresponding to x, y, and z
        coordinates.

    r_eff : array-like, shape (n_samples,)
        An array or list of effective radii, where each value corresponds to
        the effective radius for the respective center.

    path : str
        The file path where the tab-separated values file will be saved.

    Returns
    -------
    None
        This function does not return any value.

    Notes
    -----
    The output file will have columns for x, y, z coordinates and r_eff,
    separated by tabs. The file will not include an index or header row.
    """
    df = pd.DataFrame(centers)
    df.columns = _CENTER_COLUMNS
    df["r_eff"] = r_eff
    df.to_csv(path, index=False, header=False, sep="\t")


def _save_xyz_tracers(*, box, path):
    """
    Save x,y,z coordinates from box into a file.

    Save x, y, and z coordinates from a box object to a tab-separated values
    file.

    Parameters
    ----------
    box : object
        An object with attributes `x`, `y`, and `z`, each of which should have
        a `value` attribute that is an array-like sequence of coordinates.

    path : str
        The file path where the tab-separated values file will be saved.

    Returns
    -------
    None
        This function does not return any value.

    Notes
    -----
    The output file will have columns for x, y, and z coordinates, separated
    by tabs. The file will not include an index or header row.
    """
    x = box.arr_.x
    y = box.arr_.y
    z = box.arr_.z
    xyz = np.column_stack((x, y, z))
    df = pd.DataFrame(xyz)
    df.to_csv(path, index=False, header=False, sep="\t")


def _read_cleaned_catalogue(*, cleaned_catalogue_path):
    """Read a void cleaned catalogue located in cleaned_catalogue_path and \
    returns the asociated center and radius.

    Parameters
    ----------
        cleaned_catalogue_path : str
            Path to te location of the catalgue file.

    Returns
    -------
        center, radius : tuple
        center : array of (x,y,z) positions of centers of voids
        radius : array of radius of voids.

    Notes
    -----
        param value in names is one of : [DensityContrast, CentralDensity]
        and this depends on ol_crit selected in parameters
        _cbl_cleaner_interface

    """
    df = pd.read_csv(
        cleaned_catalogue_path,
        delim_whitespace=True,
        names=_CATALOGUE_COLUMNS,
    )
    center = np.array(df[_CENTER_COLUMNS])
    radius = np.array(df["rad"])
    return center, radius
