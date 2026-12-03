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

"""VERSUS postprocess: read the outputs of ``_run.py``."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pandas as pd

from ..utils.void_finder_utils import group_tracers_by_label

# =============================================================================
# POSTPROCESS
# =============================================================================


def read_voids(filepath):
    """Void catalogue (``id, x, y, z, radius``) as a DataFrame."""
    voids = np.load(filepath).reshape(-1, 5)
    properties = pd.DataFrame(voids, columns=["id", "x", "y", "z", "radius"])
    properties["id"] = properties["id"].astype(np.int64)
    return properties


def tracers_cells(xyz, shape, boxsize, origin):
    """Mesh cell ``(i, j, k)`` of each tracer.

    VERSUS paints the mesh with pyrecon NGP in float32: cell ``i`` is
    centred at ``origin + i * cellsize`` and the box is periodic.
    """
    shape = np.asarray(shape)
    xyz = np.asarray(xyz, dtype=np.float32).astype(np.float64) - origin
    return np.floor(xyz * (shape / boxsize) + 0.5).astype(np.int64) % shape


def tracers_in_voids(xyz, membership, void_ids, boxsize, origin):
    """Tracers of each void: those in the mesh cells marked with its ID.

    Parameters
    ----------
    xyz : array_like, shape (n, 3)
        Tracer positions.
    membership : numpy.ndarray, shape (nx, ny, nz)
        VERSUS ``cell_membership``: void ID of every cell (0 = no void).
    void_ids : array_like of int
        Void IDs, in the order of the output.
    boxsize, origin : float
        Box side and lower corner.

    Returns
    -------
    tuple of numpy.ndarray
        Indices of the tracers inside each void, aligned with ``void_ids``.
    """
    cells = tracers_cells(xyz, membership.shape, boxsize, origin)
    labels = membership[cells[:, 0], cells[:, 1], cells[:, 2]]
    return group_tracers_by_label(labels, void_ids)
