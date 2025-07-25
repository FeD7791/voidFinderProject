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

from abc import ABC, abstractmethod


import attrs


from . import box_to_grid


# =============================================================================
# COUNTERS
# =============================================================================

@attrs.define
class Counter(ABC):

    _box_tracers = attrs.field()
    _xyz_centers = attrs.field()
    _box_tracers_random = attrs.field()
    _xyz_centers_random = attrs.field()

    @property
    def box_tracers(self):
        return self._box_tracers
    @property
    def xyz_centers(self):
        return self._xyz_centers
    @property
    def box_tracers_random(self):
        return self._box_tracers_random
    @property
    def xyz_centers_random(self):
        return self._xyz_centers_random

    @abstractmethod
    def get_dd_counts(self):
        pass

    @abstractmethod
    def get_dr_counts(self):
        pass

    @abstractmethod
    def get_rr_counts(self):
        pass

    @abstractmethod
    def get_rd_counts(self):
        pass


class GrispyBubbleCounter(Counter):
    
    def get_dd_counts(self, max_rad):
        if self._xyz_centers is not None and self._box_tracers is not None:
            dist, index = _grispy_bubble_counter(box=self._box_tracers, centers=self._xyz_centers, max_rad=max_rad)
            xyz = [self.box.xyz_[idx] for idx in index]
            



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


# def get_xyz_center
