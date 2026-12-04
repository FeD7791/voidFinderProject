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

"""Modulus for various pair counting strategies."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import grispy as gsp

import numpy as np

from scipy.spatial import cKDTree

from . import counter_abc
from .counter_tools import min_image_convention

# =============================================================================
# COUNTERS INTERFACE
# =============================================================================


def select_counter(name: str):
    """Return the counter class associated with the given name.

    Parameters
    ----------
    name : str
        Identifier of the counter implementation.

    Returns
    -------
    CounterClass
        The corresponding counter class.

    Raises
    ------
    ValueError
        If the counter name is not recognized.
    """
    try:
        return _COUNTER_REGISTRY[name]
    except KeyError:
        raise ValueError(
            f"Unknown counter '{name}'. "
            f"Available counters: {list(_COUNTER_REGISTRY)}"
        )


# =============================================================================
# SHELL COUNTER
# =============================================================================


@attrs.define
class GrispyShellCounter(counter_abc.Counter):
    """Shell counter based on GriSPy ``shell_neighbors``.

    Finds the tracers at distances between ``r_min`` and ``r_max`` from each
    void center. ``get_counts`` takes ``r_min``, ``r_max``,
    ``min_image_conv`` (apply the minimum image convention to the positions),
    ``radial`` (return the positions relative to the void center) and extra
    keyword arguments for the GriSPy grid.
    """

    def _perform_counts(
        self, *, r_min, r_max, min_image_conv, radial, **grispy_kwargs
    ):
        xyz, dist, index = _grispy_shell_counter_interface(
            box=self._tracers,
            centers=self._centers,
            r_min=r_min,
            r_max=r_max,
            min_image_conv=min_image_conv,
            **grispy_kwargs,
        )
        return (
            (
                _transform_to_void_frame(xyz=xyz, centers=self._centers)
                if radial
                else xyz
            ),
            dist,
            index,
        )


def _grispy_shell_counter_interface(
    *, box, r_min, r_max, centers, min_image_conv, **grispy_kwargs
):

    dist, index = _grispy_shell_counter(
        box=box, r_min=r_min, r_max=r_max, centers=centers, **grispy_kwargs
    )

    xyz = _apply_min_image_conv_and_find_xyz(
        box=box,
        min_image_conv=min_image_conv,
        centers=centers,
        index=index,
    )
    return xyz, dist, index


def _grispy_shell_counter(*, box, r_min, r_max, centers, **grispy_kwargs):
    grid = get_grispy_grid_from_box(box=box, **grispy_kwargs)
    dist, index = grid.shell_neighbors(
        centres=centers, distance_lower_bound=r_min, distance_upper_bound=r_max
    )
    return dist, index


# =============================================================================
# BUBBLE COUNTERS
# =============================================================================
@attrs.define
class KDTreePointCounter(counter_abc.Counter):
    """Bubble counter based on ``cKDTree.query_ball_point``.

    Finds the tracers within ``max_rad`` of each void center.

    ``get_counts`` takes ``max_rad``, ``min_image_conv`` (apply the minimum
    image convention to the positions), ``radial`` (return the positions
    relative to the void center), ``filter_unique`` (drop the tracers counted
    more than once) and extra keyword arguments for the query.
    """

    def _perform_counts(
        self,
        *,
        max_rad,
        min_image_conv,
        radial,
        filter_unique,
        **ckdtree_kwargs,
    ):
        xyz, dist, index = _kdtree_bubble_counter_interface(
            box=self._tracers,
            centers=self._centers,
            max_rad=max_rad,
            min_image_conv=min_image_conv,
            search_kind="point",
            **ckdtree_kwargs,
        )

        xyz_ = (
            _transform_to_void_frame(xyz=xyz, centers=self._centers)
            if radial
            else xyz
        )

        val = np.all([len(x_) == len(x) for x_, x in zip(xyz_, xyz)])

        if not val:
            raise ValueError(
                "Problem with _transform_to_void_frame in counters module"
            )

        if filter_unique:
            xyz_, dist, index = _filter_unique(xyz_, dist, index)

        return (xyz_, dist, index)


@attrs.define
class KDTreeTreeCounter(counter_abc.Counter):
    """Bubble counter based on ``cKDTree.query_ball_tree``.

    Finds the tracers within ``max_rad`` of each void center.

    ``get_counts`` takes ``max_rad``, ``min_image_conv`` (apply the minimum
    image convention to the positions), ``radial`` (return the positions
    relative to the void center), ``filter_unique`` (drop the tracers counted
    more than once) and extra keyword arguments for the query.
    """

    def _perform_counts(
        self,
        *,
        max_rad,
        min_image_conv,
        radial,
        filter_unique,
        **ckdtree_kwargs,
    ):
        xyz, dist, index = _kdtree_bubble_counter_interface(
            box=self._tracers,
            centers=self._centers,
            max_rad=max_rad,
            min_image_conv=min_image_conv,
            search_kind="tree",
            **ckdtree_kwargs,
        )

        xyz_ = (
            _transform_to_void_frame(xyz=xyz, centers=self._centers)
            if radial
            else xyz
        )

        val = np.all([len(x_) == len(x) for x_, x in zip(xyz_, xyz)])

        if not val:
            raise ValueError(
                "Problem with _transform_to_void_frame in counters module"
            )

        if filter_unique:
            xyz_, dist, index = _filter_unique(xyz_, dist, index)

        return (xyz_, dist, index)


@attrs.define
class GrispyBubbleCounter(counter_abc.Counter):
    """Bubble counter based on GriSPy ``bubble_neighbors``.

    Finds the tracers within ``max_rad`` of each void center.

    ``get_counts`` takes ``max_rad``, ``min_image_conv`` (apply the minimum
    image convention to the positions), ``radial`` (return the positions
    relative to the void center), ``filter_unique`` (drop the tracers counted
    more than once) and extra keyword arguments for the GriSPy grid.
    """

    def _perform_counts(
        self,
        *,
        max_rad,
        min_image_conv,
        radial,
        filter_unique,
        **grispy_kwargs,
    ):
        xyz, dist, index = _grispy_bubble_counter_interface(
            box=self._tracers,
            centers=self._centers,
            max_rad=max_rad,
            min_image_conv=min_image_conv,
            **grispy_kwargs,
        )

        xyz_ = (
            _transform_to_void_frame(xyz=xyz, centers=self._centers)
            if radial
            else xyz
        )

        val = np.all([len(x_) == len(x) for x_, x in zip(xyz_, xyz)])

        if not val:
            raise ValueError(
                "Problem with _transform_to_void_frame in counters module"
            )

        if filter_unique:
            xyz_, dist, index = _filter_unique(xyz_, dist, index)

        return (xyz_, dist, index)


# =============================================================================
# COUNTER METHODS
# =============================================================================


# =============================================================================
# KDTree METHODS
# =============================================================================


def _kdtree_query_ball_tree(
    centers, tracers, boxsize, max_rad, **ckdtree_kwargs
):
    centers_tree = cKDTree(centers, boxsize=boxsize)
    tracers_tree = cKDTree(tracers, boxsize=boxsize)
    index = centers_tree.query_ball_tree(
        tracers_tree, r=max_rad, **ckdtree_kwargs
    )
    """kdtree search using ball tree.
    Note:
    - This method does not allow for paralell search
    - This method allows only max_rad: float
    """
    return index


def _kdtree_query_ball_point(
    centers, tracers, boxsize, max_rad, **ckdtree_kwargs
):
    """Kdtree search using ball point query.

    Notes
    -----
    - This method allows for paralell search
    - This method allows both max_rad:float and max_rad: np.ndarray
    """
    tracers_tree = cKDTree(tracers, boxsize=boxsize)
    index = tracers_tree.query_ball_point(centers, r=max_rad, **ckdtree_kwargs)
    return index


def _kdtree_search_kind_interface(kind):
    if kind == "tree":
        return _kdtree_query_ball_tree
    if kind == "point":
        return _kdtree_query_ball_point
    else:
        raise ValueError("kdtree method not implemented")


def _kdtree_bubble_counter_interface(
    *, box, centers, max_rad, min_image_conv, search_kind, **ckdtree_kwargs
):

    _kdtree_method = _kdtree_search_kind_interface(kind=search_kind)
    index = _kdtree_method(
        centers=centers,
        tracers=box.xyz_,
        boxsize=box.size,
        max_rad=max_rad,
        **ckdtree_kwargs,
    )

    # Cast index elements to integer numpy arrays. A void without neighbours
    # gives [], and np.array([]) would be float, which cannot index xyz_.
    index = [np.asarray(i, dtype=np.intp) for i in index]

    # Apply min image conv if needed
    xyz = _apply_min_image_conv_and_find_xyz(
        box=box,
        min_image_conv=min_image_conv,
        centers=centers,
        index=index,
    )

    # Compute distances
    # This are the distances relative to the void centers.
    # TODO: This should be moved to the section of counts wrapper.
    dist = [
        np.linalg.norm(xyz_i, axis=1)
        for xyz_i in _transform_to_void_frame(xyz=xyz, centers=centers)
    ]
    return xyz, dist, index


# =============================================================================
# GRISPY METHODS
# =============================================================================


def _grispy_bubble_counter_interface(
    *, box, centers, max_rad, min_image_conv, **grispy_kwargs
):
    """Interface for the Grispy bubble counter.

    Parameters
    ----------
        box : voidfindertk.box
            Box with the tracers data.
        centers : numpy.ndarray
            Center (x,y,z) coordinates of the void centers.
        max_rad : float
            Max radius of bubble search.
        min_image_con : bool
            Wether to apply or not the min image convention.
        grispy_kwargs : dict
            Grispy bubble search arguments.

    Returns
    -------
        xyz : list
            List of the tracers within a radial distance of max_rad from the
            void center for each input void.
    """
    # Perform grispy serach

    dist, index = _grispy_bubble_counter(
        box=box, centers=centers, max_rad=max_rad, grispy_kwargs=grispy_kwargs
    )

    xyz = _apply_min_image_conv_and_find_xyz(
        box=box,
        min_image_conv=min_image_conv,
        centers=centers,
        index=index,
    )

    return xyz, dist, index


def _grispy_bubble_counter(box, centers, max_rad, **grispy_kwargs):
    """Find the tracers up to a given distance from each void center.

    Given a box of tracers and void centers this function will find the tracers
    up to a given distance from a center

    Parameters
    ----------
        box : Box
            Box with the tracers.

        centers : np.ndarray, shape (n,3)
            Array of (x,y,z) positions of void centers

        max_rad : float
            Maximun radius to perform search.

    Returns
    -------
        dist, index : tuple
        Tuple of lists of :
            - dist: distances from tracer to a particular center
            - index: indexes of the tracers that lie close to the center
    """
    grid = get_grispy_grid_from_box(box=box, **grispy_kwargs)
    dist, index = grid.bubble_neighbors(
        centres=centers, distance_upper_bound=max_rad, sorted=True
    )
    # We will patch the index values since some have np.int64 and others
    # np.int32
    index = [np.asarray(a, dtype=np.int32) for a in index]

    return dist, index


# =============================================================================
# UTILS
# =============================================================================


def get_grispy_grid_from_box(box, **grispy_kwargs):
    """Gets a periodical grispy grid from box."""
    grispy_kwargs.setdefault("N_cells", 64)
    grispy_kwargs.setdefault("copy_data", False)

    # Build a grispy grid using the box
    x = box.arr_.x
    y = box.arr_.y
    z = box.arr_.z
    xyz = np.column_stack((x, y, z))
    grid = gsp.GriSPy(
        xyz,
        copy_data=grispy_kwargs["copy_data"],
        N_cells=grispy_kwargs["N_cells"],
    )
    periodic = {
        0: (box.min_, box.min_ + box.size),
        1: (box.min_, box.min_ + box.size),
        2: (box.min_, box.min_ + box.size),
    }
    grid.set_periodicity(periodic, inplace=True)
    return grid


def _transform_to_void_frame(xyz, centers):
    """Transform coordinates (x, y, z) to (x - x_c, y - y_c, z - z_c).

    Performs the transformation coordinates (x,y,z) - (x_c, y_c, z_c) where
    _c means center coordinates.
    """
    radial_vectors = []
    for x, c in zip(xyz, centers):
        c_ = x - c
        mask = np.all(c_ == 0, axis=1)
        c_[mask] = 1e-5  # Avoid conflictive zero values
        radial_vectors.append(c_)

    return radial_vectors


def _filter_unique(xyz, dist, index):
    """Filters elements to avoid double counting.

    In a periodic box, if mar_rad is big enough, you will be counting some
    tracers twice or more than twice. This function will return unique elemnts
    to avoid double counting.
    """
    xyz = list(map(np.array, xyz))
    dist = list(map(np.array, dist))
    index = list(map(np.array, index))

    index_ = []
    xyz_ = []
    dist_ = []

    for id_, x_, d_ in zip(index, xyz, dist):

        id = np.unique(id_, return_index=True)[1]

        index_.append(id_[id])
        xyz_.append(x_[id])
        dist_.append(d_[id])

    return xyz_, dist_, index_


def _apply_min_image_conv_and_find_xyz(*, box, min_image_conv, centers, index):
    # box.xyz_ builds a new (n_tracers, 3) array on every access: once.
    tracers_xyz = box.xyz_
    xyz = [tracers_xyz[idx] for idx in index]

    # Apply min image conv if needed
    if min_image_conv:
        boxsize = box.size
        xyz_ = [
            min_image_convention(arr=arr, box_length=boxsize, ref=center)
            for arr, center in zip(xyz, centers)
        ]
    else:
        xyz_ = xyz

    if not len(xyz_) == len(xyz):
        raise ValueError(
            "Min Image Convention problem: Not the same xyz elements."
        )

    return xyz_


_COUNTER_REGISTRY = {
    "grispy_bubble": GrispyBubbleCounter,
    "grispy_shell": GrispyShellCounter,
    "kdtree_point_bubble": KDTreePointCounter,
    "kdtree_tree_bubble": KDTreeTreeCounter,
}
