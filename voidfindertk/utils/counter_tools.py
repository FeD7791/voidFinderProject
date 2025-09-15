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

"""Module for various counting methods based on counter object.

    This methods are based on any of: xyz, dist, index attributes obtained
    from a counter.
"""


# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np


from voidfindertk.utils import format_outputs

# =============================================================================
# METHODS
# =============================================================================

@attrs.define(repr=False)
class CountsWrapper:
    _counts = attrs.field()
    _xyz = attrs.field(init=False)
    _dist = attrs.field(init=False)
    _index = attrs.field(init=False)

    def __attrs_post_init__(self):
        self._xyz = self._counts.xyz
        self._dist = self._counts.dist
        self._index = self._counts.index

    @property
    def counts(self):
        return self._counts
    @property
    def xyz(self):
        return self._xyz
    @property
    def dist(self):
        return self._dist
    @property
    def index(self):
        return self._index

    def filter_by_index(self, index):

        xyz_ = [self._xyz[i] for i in index]
        dist_ = [self._dist[i] for i in index]
        idx_ = [self._index[i] for i in index]

        counts_ =  format_outputs.Namespace(
            xyz=xyz_,
            dist=dist_,
            index=idx_
        )
        return CountsWrapper(counts_)
    
    def __repr__(self) -> str:
        return f"<counts n values:{len(self.xyz)}, properties: \
            [counts, xyz, dist, index] methods: filter_by_index>"


def remove_bulk(arr, index, mean):
    """Perform arr - mean for each void."""
    return [arr[idx] - mean_ for idx, mean_ in zip(index, mean)]


def single_property_by_index(arr, index):
    """Given a property arr, get all the arr[index]
    """
    return arr[index]

def get_property_by_index(arr, index):
    
    props = [arr[idx] for idx in index]
    return props



def normalize_counts_by_weight(xyz, weights):

    """Normalize counter coordinates by weights."""

    return [arr/w for arr,w in zip(xyz, weights)]


def get_unitary_xyz(xyz, dist):
    """ Transforms each position vector to unitary vector.

    Parameters
    ----------
        counter : Counter object
            A counter object.
    Returns
    -------
        list
            List of (x,y,z) unitary vectors for tracers within voids.
    """

    return [(x.T/d).T for x,d in zip(xyz,dist)]


def digitize_by_attribute(attribute, bins):
    """Build bins and indexes by digitizing the attribute of tracers to \
    void center.

    Parameters
    ----------
        bins : int or arraylike
            Bins to divide the distances.
        attribute : list
            List of array distances.
    Returns
    -------
        bins : numpy.ndarray
            Array of bins.
        index : list
            List of digitize indexes for each void. Each index here, is a
            int value that indicates which bin the tracer belongs to.
        available_indexes : numpy.ndarray
            Array of all the posible values of indexes, if we have n bins
            then we will have indexes from 1 to n.
    """

    max_rad = np.max(np.concatenate(attribute))

    # If the bins provided where int, then build them artificially
    if isinstance(bins, int):
        bins = np.linspace(0, max_rad, bins + 1)

    index = [
        np.digitize(d_, bins=bins) - 1 for d_ in attribute
    ]  # With this index starts from 0
    available_indexes = np.arange(0, len(bins) - 1)

    return bins, index, available_indexes