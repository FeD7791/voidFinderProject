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

"""Void finder utils."""

# =============================================================================
# IMPORTS
# =============================================================================

import gc


import numpy as np


from voidfindertk.core.voids.counters import select_counter

# =============================================================================
# UTILS
# =============================================================================


def find_tracers_on_radius_based_void(
    *, void_radius, counter_method, box, centers
):
    """Indices of the tracers within ``void_radius`` of each void center.

    Runs a bubble counter with the minimum image convention and without
    counting a tracer twice.

    Parameters
    ----------
    void_radius : float or array_like
        Search radius (``max_rad`` of the counter).
    counter_method : str
        Name of a bubble counter (see ``select_counter``), e.g.
        ``"grispy_bubble"``.
    box : Box
        Box with the tracers.
    centers : numpy.ndarray, shape (n_voids, 3)
        Coordinates of the void centers.

    Returns
    -------
    list of numpy.ndarray
        Per void, the indices of its tracers in the box.
    """
    method = select_counter(name=counter_method)
    counter = method(tracers=box, centers=centers)

    print("Searching for tracers within voids...")
    counts = counter.get_counts(
        max_rad=void_radius,
        min_image_conv=True,
        radial=False,
        filter_unique=True,
    )
    index = counts.index

    del counts
    gc.collect()
    return index


def compute_density_on_spherical_voids(tracers, radius):
    """Compute density in each void.

    Parameters
    ----------
        n_tracers : list
            list of n numpy.ndarray
        radius : list
            list of float
    """
    print("Computing density of voids...")
    n_ = list(map(len, tracers))

    sphere_factor = (4 / 3) * np.pi
    v_ = [sphere_factor * r**3 for r in radius]

    return np.array([n / v for n, v in zip(n_, v_)]) - 1


def group_tracers_by_label(labels, void_ids):
    """Indices of the tracers of each void from a label per tracer.

    Used by grid based void finders, where each tracer takes the void ID of
    the cell it falls in.

    Parameters
    ----------
    labels : numpy.ndarray, shape (n,)
        Void ID of every tracer (0 = no void).
    void_ids : array_like of int
        Void IDs, in the order of the output.

    Returns
    -------
    tuple of numpy.ndarray
        Indices of the tracers inside each void, aligned with ``void_ids``.
    """
    order = np.argsort(labels, kind="stable")
    sorted_labels = labels[order]
    void_ids = np.asarray(void_ids, dtype=labels.dtype)
    start = np.searchsorted(sorted_labels, void_ids, side="left")
    end = np.searchsorted(sorted_labels, void_ids, side="right")
    return tuple(order[s:e] for s, e in zip(start, end))
