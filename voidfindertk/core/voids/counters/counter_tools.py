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
import pickle

import attrs
import copy

import numpy as np


from ....utils import format_outputs, validators, coordinates

# =============================================================================
# METHODS
# =============================================================================


# TODO : REBUILD THIS, YOU HAVE TO REMOVE IT TO KEEP COUNTER_ABC WRAPPER ONLY
# THIS IS KEPT FOR BACKWARD COMPATIBILITY
@attrs.define(repr=False)
class CountsWrapper:
    _counts = attrs.field()
    _xyz = attrs.field(init=False)
    _dist = attrs.field(init=False)
    _index = attrs.field(init=False)
    _extra = attrs.field(factory=dict, init=False)

    def __attrs_post_init__(self):
        self._xyz = self._counts.xyz
        self._dist = self._counts.dist
        self._index = self._counts.index

    def __getattr__(self, name):
        # fallback: access extra data
        if name in self._extra:
            return self._extra[name]
        raise AttributeError(name)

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
    

    def mu_s(self, void_radius):
        return coordinates.MuS(xyz=self._xyz, rv=void_radius)
    
    def sigma_pi(self, void_radius):
        return coordinates.SigmaPi(xyz=self._xyz, rv=void_radius),
    

    def filter_by_index(self, index):

        xyz_ = [self._xyz[i] for i in index]
        dist_ = [self._dist[i] for i in index]
        idx_ = [self._index[i] for i in index]

        counts_ = format_outputs.Namespace(xyz=xyz_, dist=dist_, index=idx_)
        return CountsWrapper(counts_)
    
    def copy(self, deep=True, **updates):
        base_counts = copy.deepcopy(self._counts) if deep else self._counts
        new = CountsWrapper(base_counts)
        new._extra = copy.deepcopy(self._extra)
        new._extra.update(updates)
        return new
    
    def to_pickle(self, filename, **kwargs):
        """Save Counts to pickle.

        Parameters
        ----------
            filename: pathlike object, str.
                Directory where the object is saved.
        Notes
        -----
            filename = path/to/dir/counts.pkl
        """
        with open(filename, "wb") as f:
            pickle.dump(self, f, **kwargs)

    def __repr__(self) -> str:
        return f"<counts n values:{len(self.xyz)}, properties: \
            [counts, xyz, dist, index] methods: filter_by_index>"
    

def void_radius_dist(counts, radius):

    rv_dist = [d/r for d,r in zip(counts.dist, radius)]
    return rv_dist


def mean_velocity(v_xyz_, counts, range, radius):
    """
    Compute the mean velocity vector of tracers around each void 
    within a specified radial range (in units of the void radius).

    Parameters
    ----------
    box : object
        Simulation box object containing tracer velocities. Must have 
        an attribute `v_xyz_` of shape (N, 3), where N is the total 
        number of tracers and each row corresponds to a 3D velocity vector.
    counts : object
        Object containing per-void tracer data. Must have the following attributes:
        
        - `dist` : list of numpy.ndarray
            Distances of tracers from each void center.
        - `index` : list of numpy.ndarray
            Indices of tracers belonging to each void.
        - `radius` : numpy.ndarray
            Radii of the voids. Required to compute the scaled range.
        
        Additionally, `counts._extra` must contain the key `"radius"`.
    range : list or tuple of float
        Two-element sequence defining the lower and upper bounds of the 
        radial shell to average over, expressed as multiples of each void’s radius.
        For example, `(0.8, 1.2)` selects tracers between 0.8R_void and 1.2R_void.

    Returns
    -------
    numpy.ndarray of shape (n_voids, 3)
        Mean velocity vectors for each void, computed by averaging tracer 
        velocities within the specified radial range. Each row corresponds 
        to a void, and columns represent the x, y, and z components.

    Raises
    ------
    ValueError
        If the `'radius'` key is missing from `counts._extra`.

    """
    v_xyz = v_xyz_
    dist = counts.dist
    index = counts.index
    radius = radius


    range_ = np.array([[range[0] * rv, range[1] * rv] for rv in radius])
    v_mean = [
        np.mean(
            v_xyz[idx][np.where((d_ > ran[0]) & (d_ <= ran[1]))[0]], axis=0
        )
        for d_, ran, idx in zip(dist, range_, index)
    ]

    return np.array(v_mean)



def radial_velocity(counts, velocity):
    """Calculates radial velocity for each void using existing counts

    Parameters
    ----------
        counts : object
            counts object with the dist, velocity attributes.
        v_mean : numpy.ndarray, shape=(n_voids,)

    """

    n_voids = len(counts.dist)

    rho_vel = []
    for id in np.arange(n_voids):
        xyz = counts.xyz[id] / counts.dist[id][:, None]
        vel = velocity[id]
        rho_vel.append(np.einsum("ij,ij->i", vel, xyz))

    return rho_vel


def remove_bulk(arr, index, mean):
    """Perform arr - mean for each void."""
    return [arr[idx] - mean_ for idx, mean_ in zip(index, mean)]


def single_property_by_index(arr, index):
    """Given a property arr, get all the arr[index]"""
    return arr[index]


def get_property_by_index(arr, index):

    props = [arr[idx] for idx in index]
    return props


def normalize_counts_by_weight(xyz, weights):
    """Normalize counter coordinates by weights."""

    return [arr / w for arr, w in zip(xyz, weights)]


def get_unitary_xyz(xyz, dist):
    """Transforms each position vector to unitary vector.

    Parameters
    ----------
        counter : Counter object
            A counter object.
    Returns
    -------
        list
            List of (x,y,z) unitary vectors for tracers within voids.
    """

    return [(x.T / d).T for x, d in zip(xyz, dist)]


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



# =============================================================================
# PERIODICITY
# =============================================================================


def single_mic(arr, box_length):
    return arr - box_length * np.round(arr / box_length)


def min_image_convention(*, arr, box_length, ref):
    """
    Implements min image convention for periodicity calculations.

    Parameters
    ----------
        arr : numpy.ndarray, shape=(n,3)
            Array of (x,y,z) coordinates of the set of tracers within a void.

        box_length : float
            Length of the side of the box, used to compute periodicity
    Returns
    -------
        cluster_coordinates : numpy.ndarray, shape=(n,3)
            New coordinates, with the tracers "clustered" (real spatial
            location - without the periodicity division).
    Notes
    -----
        - The function expects that only a set of tracers from a single void
        are -re mapped to cluster coordinates at a time.

        - It works on the asumption that tracers are relatively clustered
        inside the void and that this void is smaller than half size of the
        box.
    """
    if ref is None:
        ref = arr[0]  # pick first tracer as reference

    # Validate ref
    validators.validator_mic(ref=ref)

    # Shift all the tracers by ref
    delta = arr - ref

    # apply MIC relative to ref
    delta -= box_length * np.round(delta / box_length)

    # Unshift all the tracers by ref
    cluster_coordinates = ref + delta
    return cluster_coordinates


def find_barycenter(*, arr, box_length, ref, weights):
    """
    Finds the barycenter for periodic tracers.

    Parameters
    ----------
        arr : numpy.ndarray, shape=(n,3)
            Array of (x,y,z) coordinates of the set of tracers within a void.

        box_length : floatref=ref
        weights: numpy.ndarray, shape=(n,3)
            Weights used to compute the average.

    Returns
    -------
        barycenter : numpy.ndarray, shape=(3,)
            Barycenter calculation.

    """

    # Get cluster coordinates
    cluster_coordinates = min_image_convention(
        arr=arr, box_length=box_length, ref=ref
    )

    # Calculate center (barycenter)
    center = np.average(cluster_coordinates, weights=weights, axis=0)

    # Shift center to the box
    barycenter = center % box_length

    return barycenter