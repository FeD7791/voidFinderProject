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

import numpy as np

from . import counter_abc
from ....utils import box_to_grid
from ....utils import periodicity


# =============================================================================
# COUNTERS
# =============================================================================


def select_counter(value):
    if value == "grispy_bubble":
        return GrispyBubbleCounter
    if value == "grispy_shell":
        return GrispyShellCounter


# =============================================================================
# SHELL
# =============================================================================


@attrs.define
class GrispyShellCounter(counter_abc.Counter):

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
                _transform_to_radial(xyz=xyz, centers=self._centers)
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

    xyz, dist, index = _apply_min_image_conv_and_find_xyz(
        box=box,
        min_image_conv=min_image_conv,
        centers=centers,
        dist=dist,
        index=index,
    )
    return xyz, dist, index


def _grispy_shell_counter(*, box, r_min, r_max, centers, **grispy_kwargs):
    grid = box_to_grid.get_grispy_grid_from_box(box=box, **grispy_kwargs)
    dist, index = grid.shell_neighbors(
        centres=centers, distance_lower_bound=r_min, distance_upper_bound=r_max
    )
    return dist, index


# =============================================================================
# BUBBLE
# =============================================================================


@attrs.define
class GrispyBubbleCounter(counter_abc.Counter):

    def _perform_counts(
        self, *, max_rad, min_image_conv, radial, **grispy_kwargs
    ):
        xyz, dist, index = _grispy_bubble_counter_interface(
            box=self._tracers,
            centers=self._centers,
            max_rad=max_rad,
            min_image_conv=min_image_conv,
            **grispy_kwargs,
        )

        xyz_ = (
            _transform_to_radial(xyz=xyz, centers=self._centers)
            if radial
            else xyz
        )

        val = np.all([len(x_) == len(x) for x_, x in zip(xyz_, xyz)])

        if not val:
            raise ValueError(
                "Problem with _transform_to_radial in counters module"
            )

        return (xyz_, dist, index)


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

    xyz, dist, index = _apply_min_image_conv_and_find_xyz(
        box=box,
        min_image_conv=min_image_conv,
        centers=centers,
        dist=dist,
        index=index,
    )

    return xyz, dist, index


def _grispy_bubble_counter(box, centers, max_rad, **grispy_kwargs):
    """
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
    grid = box_to_grid.get_grispy_grid_from_box(box=box, **grispy_kwargs)
    dist, index = grid.bubble_neighbors(
        centres=centers, distance_upper_bound=max_rad, sorted=True
    )
    # We will patch the index values since some have np.int64 and others
    # np.int32
    index = [np.asarray(a, dtype=np.int32) for a in index]

    return dist, index


def _transform_to_radial(xyz, centers):
    """Performs the transformation coordinates (x,y,z) - (x_c, y_c, z_c) \
    where _c means center coordinates.
    """
    radial_vectors = []
    for x, c in zip(xyz, centers):
        c_ = x - c
        mask = np.all(c_ == 0, axis=1)
        c_[mask] = 1e-5  # Avoid conflictive zero values
        radial_vectors.append(c_)

    return radial_vectors


# =============================================================================
# UTILS
# =============================================================================


def _apply_min_image_conv_and_find_xyz(
    *, box, min_image_conv, centers, dist, index
):
    xyz = [box.xyz_[idx] for idx in index]

    # Apply min image conv if needed
    if min_image_conv:
        boxsize = box.size()
        xyz_ = [
            periodicity.min_image_convention(
                arr=arr, box_length=boxsize, ref=center
            )
            for arr, center in zip(xyz, centers)
        ]
    else:
        xyz_ = xyz

    if not len(xyz_) == len(xyz):
        raise ValueError(
            "Min Image Convention problem: Not the same xyz elements."
        )

    return xyz_, dist, index
