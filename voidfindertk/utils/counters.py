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

"""Modulus for various pair counting strategies."""

# =============================================================================
# IMPORTS
# =============================================================================



import attrs

import numpy as np


from . import counter_abc
from . import box_to_grid
from . import periodicity


# =============================================================================
# COUNTERS
# =============================================================================

def select_counter(value):
    if value=="grispy_bubble":
        return GrispyBubbleCounter


@attrs.define
class GrispyBubbleCounter(counter_abc.Counter):

    def get_dd_counts(self, max_rad, min_image_conv=True, radial=False):
        if self._xyz_centers is None or self._box_tracers is None:
            return None

        xyz = _grispy_bubble_counter_interface(
            box=self.box_tracers,
            centers=self._xyz_centers,
            max_rad=max_rad,
            min_image_conv=min_image_conv
        )
        return _transform_to_radial(xyz=xyz, centers=self._xyz_centers) if radial else xyz


    def get_dr_counts(self, max_rad, min_image_conv=True, radial=False):
        if self._xyz_centers is None or self._box_tracers is None:
            return None

        xyz = _grispy_bubble_counter_interface(
            box=self.box_tracers,
            centers=self._xyz_centers_random,
            max_rad=max_rad,
            min_image_conv=min_image_conv
        )
        return _transform_to_radial(xyz=xyz, centers=self._xyz_centers) if radial else xyz


        
    
    def get_rd_counts(self, max_rad, min_image_conv=True, radial=False):
        if self._xyz_centers is None or self._box_tracers is None:
            return None
        
        xyz = _grispy_bubble_counter_interface(
            box=self.box_tracers_random,
            centers=self._xyz_centers,
            max_rad=max_rad,
            min_image_conv=min_image_conv
            )
        return _transform_to_radial(xyz=xyz, centers=self._xyz_centers) if radial else xyz

        
    
    def get_rr_counts(self, max_rad, min_image_conv=True, radial=False):
        if self._xyz_centers is None or self._box_tracers is None:
            return None
        xyz = _grispy_bubble_counter_interface(
            box=self.box_tracers_random,
            centers=self._xyz_centers_random,
            max_rad=max_rad,
            min_image_conv=min_image_conv
            )
        return _transform_to_radial(xyz=xyz, centers=self._xyz_centers) if radial else xyz


def _grispy_bubble_counter_interface(*, box, centers, max_rad, min_image_conv):
    dist, index = _grispy_bubble_counter(
                box=box,
                centers=centers,
                max_rad=max_rad
                )

    xyz = [box.xyz_[idx] for idx in index]

    if min_image_conv:
        boxsize = box.size()
        xyz_ = [periodicity.min_image_convention(
            arr=arr,
            box_length=boxsize,
            ref=center) for arr,center in zip(xyz, centers)]
        return xyz_
    else:
        return xyz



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

    return dist, index

def _transform_to_radial(xyz, centers):
    radial_vectors = []
    for x, c in zip(xyz, centers):
        c_ = x - c

        # Get all centers different from zero
        mask = ~np.all(c_ == 0, axis=1)
        radial_vectors.append(c_[mask])
    return radial_vectors

