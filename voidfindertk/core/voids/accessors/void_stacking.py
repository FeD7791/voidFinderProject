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

"""Void Stacking profile."""

# =============================================================================
# IMPORTS
# =============================================================================
from collections.abc import Iterable

import itertools

import attrs

import numpy as np

import scipy

from tqdm import tqdm

import matplotlib.pyplot as plt

import seaborn as sns

from ....utils import format_outputs, statistics, validators

# =============================================================================
# FUNCTIONS
# =============================================================================
def interface(counts, bins, box, void_radius, bins_mus:tuple):
    


    validators.isinstance_of(value=bins, obj=Iterable, name="bins")

    index_matrix = build_1d_index_matrix(
        dist=counts.dist, bins=bins)
    
    mus = counts.mu_s(void_radius=void_radius)

    index_matrix_2d = build_2d_index_matrix(
        prop1=mus.mu(),
        prop2=mus.s(rv=False),
        bins1=bins_mus[0],
        bins2=bins_mus[1]
    )

    properties = TracersInVoidsProperties(
        v_xyz=np.vstack([box.v_xyz_[idx] for idx in counts.index]),
        xyz=np.vstack(counts.xyz)
    )

    void_stacking = VoidStacking(
        index_matrix=index_matrix,
        index_matrix_2d=index_matrix_2d,
        radial_bin_scheeme=bins,
        mus_bin_scheeme=bins_mus
    )

    return Profiles(
        void_stacking=void_stacking,
        box=box,
        properties=properties
    )

@attrs.define
class GlobalFileNames:
    n_tracers_1d = "counts_1d.txt"
    radial_velocity_matrix = "radial_velocity_matrix.txt"

@attrs.define
class TracersInVoidsProperties:
    _v_xyz:np.ndarray=attrs.field() # Void Frame / Observer Frame - Velocity
    _xyz:np.ndarray=attrs.field()

    def radial_v_xyz(self):

        unit_vector = self._xyz / np.linalg.norm(self._xyz, axis=1)[:, None]
        
        return np.einsum("ij,ij->i", self._v_xyz, unit_vector)




@attrs.define
class VoidStacking:
    _index_matrix = attrs.field()
    _index_matrix_2d = attrs.field()
    _radial_bin_scheeme = attrs.field()
    _mus_bin_scheeme = attrs.field()


    def filter_index_matrix(self, voids_index, index_matrix):
        """ Filters both index matrix 1d or 2d based on void index.
        """
        if voids_index is None:
            return index_matrix
        else:
            # validators.isinstance_of(value=index, obj=Iterable, name="index")
            # validators.array_dtype_validator(
            #     array=index, dtype=np.integer, name="index")
            return [index_matrix[idx] for idx in voids_index]

    def count(self, index_matrix):
        return count_elements(
            index_matrix=index_matrix
            )
    
    def stack_axis0(self, index_matrix):
        return stack_tracers_by_radial_bin_index_axis0(
            index_matrix=index_matrix
            )
    
    def stack_axis1(self, index_matrix):
        return cumulative_radial_bin_index_matrix_axis1(
            index_matrix=index_matrix
            )
    
    def stack_2d_index_matrices(self, index_matrix_2d:list):
        return stack_index_matrices(*index_matrix_2d)

# 1. Dame la matriz filtrada por indices
# 2. Stackeame de forma A (Input matriz)
# 3. Stackeame de forma B (Input matriz)


@attrs.define
class Profiles:
    _void_stacking:VoidStacking = attrs.field()
    _box:object = attrs.field()
    _properties:TracersInVoidsProperties = attrs.field()

    def _volumes(self):
        bins = self._void_stacking._radial_bin_scheeme
        dr = bins[1:] ** 3 - bins[:-1] ** 3
        volumes = (4 / 3) * np.pi * dr
        return volumes
    
    def _mids(self):
        bins = self._void_stacking._radial_bin_scheeme
        return (bins[1:] + bins[:-1]) / 2

    def differential_density_profile(self, voids_indexes):
        """diff \delta profile"""

        index_matrix = self._void_stacking.filter_index_matrix(
            voids_index=voids_indexes,
            index_matrix=self._void_stacking._index_matrix
        )
        
        n_tracers = self._void_stacking.count(
            index_matrix=index_matrix
        )
        
        rho = n_tracers / self._volumes()
        rho_med = self._box.rho_med_
        return rho / rho_med - 1
    
    def stacked_density_profile(self, voids_indexes):

        index_matrix = self._void_stacking.filter_index_matrix(
            voids_index=voids_indexes,
            index_matrix=self._void_stacking._index_matrix
        )

        n_tracers = self._void_stacking.count(
            index_matrix=index_matrix)



        rho = n_tracers / self._volumes()
        rho_med = self._box.rho_med_
        return np.mean(rho, axis=0) / rho_med - 1
    
    def stacked_integrated_density_profile(self, voids_indexes):
        index_matrix = self._void_stacking.filter_index_matrix(
            voids_index=voids_indexes,
            index_matrix=self._void_stacking._index_matrix
        )

        n_tracers = self._void_stacking.count(
            index_matrix=index_matrix)

        n_tracers = np.cumsum(n_tracers, axis=1)
        rho = n_tracers / np.cumsum(self._volumes())
        rho_med = self._box.rho_med_

        return np.mean(rho, axis=0) / rho_med - 1
    

    def stacked_void_velocity_profile(self, voids_indexes):

        index_matrix = self._void_stacking.filter_index_matrix(
            voids_index=voids_indexes,
            index_matrix=self._void_stacking._index_matrix
        )
        n_tracers = self._void_stacking.count(
            index_matrix=index_matrix)
        
        n_tracers = np.sum(n_tracers, axis=0)
        # Stacking axis 0
        index_matrix = self._void_stacking.stack_axis0(
            index_matrix=index_matrix
        )

        # Computar propiedad (sumar velocidades radiales)
        radial_v_xyz = self._properties.radial_v_xyz()
        

        sum_radial_v = compute_property(
            property_arr=radial_v_xyz,
            index_row=index_matrix,
            operation=np.sum, axis=None
        )
        return np.array(sum_radial_v) / n_tracers
    

    def velocity_dispersion(self, voids_indexes=None):
        index_matrix = self._void_stacking.filter_index_matrix(
            voids_index=voids_indexes,
            index_matrix=self._void_stacking._index_matrix
        )

        # Stacking axis 0
        index_matrix = self._void_stacking.stack_axis0(
            index_matrix=index_matrix
        )

        dispersion_z = compute_property(
            property_arr=self._properties._v_xyz[:,2],
            index_row=index_matrix,
            operation=np.nanstd, axis=None
        )
        return dispersion_z

    def diff_vel(self, voids_indexes=None):
        index_matrix = self._void_stacking.filter_index_matrix(
            voids_index=voids_indexes,
            index_matrix=self._void_stacking._index_matrix
        )
        n_tracers = self._void_stacking.count(
            index_matrix=index_matrix)
        


        # Computar propiedad (sumar velocidades radiales)
        radial_v_xyz = self._properties.radial_v_xyz()

        sum_radial_v = []
        for idx_mat in index_matrix:
            sum_radial_v.append(compute_property(
                property_arr=radial_v_xyz,
                index_row=idx_mat,
                operation=np.sum, axis=None
            ))
        return sum_radial_v , n_tracers
    

    def plot(self, profile, ax=None):
        ax = plt.gca() if ax==None else ax
        if len(profile.shape)==2:
            for prof in profile:
                ax = sns.lineplot(x=self._mids(), y=prof, ax=ax)
        else:
            ax = sns.lineplot(x=self._mids(), y=profile, ax=ax)
        return ax


    def xi_mu_s(self, voids_indexes):
        index_matrix = self._void_stacking.filter_index_matrix(
            voids_index=voids_indexes,
            index_matrix=self._void_stacking._index_matrix_2d
        )

        n_voids = len(index_matrix)

        index_matrix = self._void_stacking.stack_2d_index_matrices(
            index_matrix_2d=index_matrix)
        
        n_tracers = self._void_stacking.count(
            index_matrix=index_matrix)
        
        n_tracers = np.array(n_tracers)



        mu_bins = self._void_stacking._mus_bin_scheeme[0]
        s_bins = self._void_stacking._mus_bin_scheeme[1]


        mu = mu_bins[1:] - mu_bins[:-1]
        rad3 = (s_bins**3)[1:] - (s_bins**3)[:-1]
        dr = 2 * np.pi * (1 / 3) * np.outer(mu, rad3)

        dr = n_voids*dr*self._box.rho_med_

        return n_tracers / dr - 1
    

    def xi_multipoles(self, n, void_indexes):
        xi = self.xi_mu_s(voids_indexes=void_indexes)
        mu_bins = self._void_stacking._mus_bin_scheeme[0]
        s_bins = self._void_stacking._mus_bin_scheeme[1]

        return _xi_s_multipoles(
            xi=xi, mu_bin=mu_bins, s_bin=s_bins, n=n)
    

    def pipeline(self, workdir):
        index_matrix = self._void_stacking.filter_index_matrix(
            voids_index=None,
            index_matrix=self._void_stacking._index_matrix
        )
        # 1. 1D - Counts
        n_tracers = np.array(
            self._void_stacking.count(index_matrix=index_matrix)
            )
        np.savetxt(workdir / GlobalFileNames.n_tracers_1d, n_tracers)

        # 2. radial velocity matrix
        radial_v_xyz = self._properties.radial_v_xyz()

        sum_radial_v_matrix = []
        for row in index_matrix:
            sum_radial_v = compute_property(
                property_arr=radial_v_xyz,
                index_row=row,
                operation=np.sum, axis=None
            )
            sum_radial_v_matrix.append(sum_radial_v)

        np.savetxt(
            workdir / GlobalFileNames.radial_velocity_matrix(), 
            np.array(sum_radial_v_matrix))



def _xi_s_multipoles(xi, mu_bin, s_bin, n):

    mu_mids = 0.5 * (mu_bin[1:] + mu_bin[:-1])
    dmu = mu_bin[1:] - mu_bin[:-1]
    s_mids = 0.5 * (s_bin[1:] + s_bin[:-1])


    # Set legendre polinomial of n degree
    pol = scipy.special.legendre(n)

    xi_l_s = xi * (dmu * pol(mu_mids))[:, None]

    xi_l_s = ((2 * n + 1) / 2) * np.sum(xi_l_s, axis=0)


    return xi_l_s, s_mids



def compute_property(property_arr, index_row, operation, axis):
    """Computes some operation on properties obtained from index.

    The properties are applied as a 'row' , meaning that you will work in two
    ways: Stacking indexes axis=0 so you have a single list of lists where
    each element is a list of indexes:

    [[index1], [index2], [index3], ..., [indexN]]

    So you get the properties: 

    properties[index1]

    And perform operation:

    operation(properties[index1], axis)
    """
    property_per_bin = []
    for idx in index_row:
        with np.errstate(invalid='ignore', divide='ignore'):
            # Deal with the empty slices that are expected so nan values
            # will appear
            if axis is not None:
                property_per_bin.append(
                    operation(property_arr[idx], axis=axis)
                )
            else:
                property_per_bin.append(
                    operation(property_arr[idx])
                )
    return property_per_bin

def count_elements(index_matrix):
    return [_count_number_of_elements_per_bin(row) for row in index_matrix]

def _count_number_of_elements_per_bin(row_index_matrix):
    return list(map(len, row_index_matrix))



def stack_tracers_by_radial_bin_index_axis0(index_matrix:list):
    """Stacks tracers indexes by radial binning.

    Parameters
    ----------
        index_matrix: list of lists
            List of n_bins elements on which each element is a list of any
            size. It expects empty lists also.

    Returns
    -------
        index_matrix_: list of lists
            Another index matrix with the same amount of elements.

    Notes
    -----
        The stacing is done in the numpy axis0 fashion.
    """
    index_matrix_ = [sum((block[i] for block in index_matrix), [])
    for i in range(len(index_matrix[0]))
    ]
    return index_matrix_


def cumulative_radial_bin_index_matrix_axis1(index_matrix):
    result = []

    for block in index_matrix:
        cum_block = []
        running = []

        for row in block:
            running.extend(row)
            cum_block.append(running.copy())

        result.append(cum_block)

    return result


def _get_index_from_property(property:np.ndarray, bins:np.ndarray, sum_idx):

    digitize_index = np.digitize(property, bins=bins) - 1

    indices_per_bin = []
    for i in range(len(bins) - 1):
        indices_per_bin.append(
            np.where(digitize_index == i)[0] + sum_idx
        )
    return list(map(list, indices_per_bin))


def build_1d_index_matrix(dist:list, bins:np.ndarray):
    """Build index matrix"""
    indexes = []
    maxidx = 0
    for d in dist:
        indexes_ = _get_index_from_property(property=d, bins=bins, sum_idx=maxidx)
        indexes.append(indexes_)
        maxidx = maxidx + len(d)

    return indexes

def _build_2d_matrix_from_indexes(index_a, index_b):
    sets_b = [set(b) for b in index_b]

    return [
        [list(set(a).intersection(sb)) for sb in sets_b]
        for a in index_a
    ]

def build_2d_index_matrix(
        prop1:list, prop2:list, bins1:np.ndarray, bins2:np.ndarray):
    
    index_matrix_2d = []

    maxidx = 0
    # Prop1 y prop2 deben tener el mismo numero de elementos ya que son las
    # listas de alguna propiedad por void.
    for p1, p2 in zip(prop1, prop2):


        idx1 = _get_index_from_property(
            property=p1, bins=bins1, sum_idx=maxidx)
        idx2 = _get_index_from_property(
            property=p2, bins=bins2, sum_idx=maxidx)


        index_matrix_2d.append(
            _build_2d_matrix_from_indexes(
        index_a=idx1, index_b=idx2)
        )
        maxidx = maxidx + len(p1)

    return index_matrix_2d # Debe tener largo igual a len(prop1)=len(prop2)


def stack_index_matrices(*matrices):
    n_rows = len(matrices[0])
    n_cols = len(matrices[0][0])

    result = []
    for i in range(n_rows):
        row = []
        for j in range(n_cols):
            merged = set()
            for M in matrices:
                merged.update(M[i][j])
            row.append(list(merged))
        result.append(row)

    return result


# =============================================================================
# OLD
# =============================================================================

def stack_voids_by_dist(
    *, concatenated_dist, concatenated_property, bins, range
):
    """Build list of properties of tracers based on distance binning.

    Parameters
    ----------
        concatenated_dist : numpy.ndarray
            Array of distance property of all voids.
        concatenated_property : numpy.ndarray
            Array of some other poperty of all voids.
        bins_ : iterable or int. shape=(n_bins,)
            Distance bins used for calculation.
        range : float.
            Range values for bins.
    Returns
    -------
        props_per_bin : list , len(props_per_bin) = n_bins
            list of numpy.ndarrays with the properties for each tracer within
            each bin.
    """
    bins_ = np.histogram(concatenated_dist, bins=bins, range=range)[1]

    rbin = np.arange(len(bins_))

    digitize_index = np.digitize(concatenated_dist, bins=bins_) - 1

    props_per_bin = []
    for i in rbin[:-1]:
        props_per_bin.append(concatenated_property[digitize_index == i])
    return format_outputs.Namespace(bins=bins_, properties=props_per_bin)


def jackknife(
    *, dist, property, bins_: np.ndarray, n_batches: int, estimator, range
):
    """Perform jackknife error calculation.

    Parameters
    ----------
        dist : list
            List of lists of float numbers that represent the distance from a
            tracer to a void center.
        bins_ : numpy.ndarray
            Arrays of bins.
        n_batches : int
            Number of batches used to divide the input dist list.
        estimator : Any
            The desired estimator for performing the jackknife.
    Returns
    -------
        cov : numpy.ndarray, shape = (n_bins, n_bins)
            Covariance matrix.
    """
    # Split Into batches
    dist_batches = statistics.split_list(lst=dist, n=n_batches)
    prop_batches = statistics.split_list(lst=property, n=n_batches)

    # Perform concatenation on the batches.
    dist_batches = list(map(np.concatenate, dist_batches))
    prop_batches = list(map(np.concatenate, prop_batches))

    theta_i = []
    for i in tqdm(np.arange(n_batches), desc="Jackknife progress"):

        dist_subbatch = dist_batches[:i] + dist_batches[i + 1 :]
        prop_subbatch = prop_batches[:i] + prop_batches[i + 1 :]
        props_ = stack_voids_by_dist(
            concatenated_dist=np.concatenate(dist_subbatch),
            concatenated_property=np.concatenate(prop_subbatch),
            bins=bins_,
            range=range,
        )

        # len(props_) = n_bins
        theta_i.append(np.array(list(map(estimator, props_.properties))))

    theta_i = np.array(theta_i)  # shape = (n_batches, n_bins)
    theta_mean = np.mean(theta_i, axis=0)  # shape = (n_bins,)

    coef = (n_batches - 1) / n_batches  # float

    jack = theta_i - theta_mean  # shape = (n_batches, n_bins)

    jack2 = [np.outer(j_, j_) for j_ in jack]  # list of n_bins x n_bins

    cov = coef * np.sum(jack2, axis=0)  # shape=(n_bins, n_bins)

    return cov


# =============================================================================
# SCALED RADIUS
# =============================================================================


def scaled_radius_bins(*, bins, range, radius):
    """
    Generate scaled radius bins for multiple voids.

    Creates distance bins normalized by void radius for scaled radius profiles.
    Each void can have its own binning scaled by its radius.

    Parameters
    ----------
    bins : int or array-like
        Number of bins or specific bin edges. If integer, creates linearly
        spaced bins between the range scaled by each void's radius.
    range : None, list, or array-like
        Radial range as multiples of void radius. Can be:
        - None: Uses default [0, 1] for all voids
        - List of 2 elements: Applies same range to all voids [min, max]
        - Array of shape (n_voids, 2): Different range for each void
    radius : array-like
        Array of void radii used for scaling the bins.

    Returns
    -------
    bins_ : numpy.ndarray
        Array of bin edges for each void, shape (n_voids, n_bins+1)
    range : numpy.ndarray
        Array of ranges used for each void, shape (n_voids, 2)
    mids : numpy.ndarray
        Array of bin centers for each void, shape (n_voids, n_bins)

    Examples
    --------
    >>> # Create bins scaled by void radii
    >>> bins, ranges, mids = scaled_radius_bins(
    ...     bins=10,
    ...     range=[0, 2],  # From 0 to 2 times void radius
    ...     radius=void_radii
    ... )
    >>>
    >>> # Use different ranges for different voids
    >>> custom_ranges = [[0, 1.5], [0, 2.0], [0, 1.8]]  # for 3 voids
    >>> bins, ranges, mids = scaled_radius_bins(
    ...     bins=15,
    ...     range=custom_ranges,
    ...     radius=void_radii
    ... )

    Notes
    -----
    - Scaled radius profiles allow comparison across voids of different sizes
    - The function handles both uniform and void-specific binning ranges
    - Bin centers (mids) are useful for plotting and analysis
    """
    if range is None:
        range = []
        for _ in radius:
            range.append([0, 1])
    if len(range) == 2:
        range_ = []
        for _ in radius:
            range_.append([range[0], range[1]])
    if len(range) == len(radius):
        range_ = range
    if isinstance(bins, int):
        bins_ = []
        for rad, ran in zip(radius, range_):
            bins_.append(np.linspace(rad * ran[0], rad * ran[1], bins))
    else:
        bins_ = bins

    bins_ = np.array(bins_)
    range = np.array(range)

    mids = (bins_[:, 1:] + bins_[:, :-1]) / 2
    return bins_, range, mids


def property_profile_based_on_dist(*, dist, prop, bins, profile_type):
    """Return, for each void, the values of some proerty [prop] for a tracer \
    within a bin, for all bins defined by distance.

    Parameters
    ----------
        dist : list
            List of float numbers that represent the distance from a tracer
            to a defined void center.
        prop : list
            List of Any values that represent some property for a tracer
            related to a void center.
        bins : numpy.ndarray
            Array of bin values.
        profile_type : str ; {"scaled_radius", "fixed_scale"}
            Type of the desired profile.
    Returns
    -------
        properties : dict
            Properties, with key values as int, where each key represents a
            single void. The values for each key, is a list, of n_bin lists
            where each individual list has the properties for a tracer within
            a bin.
        n_tracers_matrix : numpy.ndarray, shape=(n_voids, n_binss)
            Matrix with the number of tracers in each bin for each void.
    """
    # First we digitize based on input bins a and profile type:
    if profile_type == "fixed_scale":
        digi_idx = [np.digitize(d_, bins=bins) - 1 for d_ in dist]
    if profile_type == "scaled_radius":
        digi_idx = [np.digitize(d_, bins=b_) - 1 for d_, b_ in zip(dist, bins)]

    # Array of all the available indexes representing the bins
    # We take out last index since digitize will place non belongin bins
    # elements with last index
    available_index = np.arange(len(bins[0]))[:-1]

    # Properties: each key represents a single void:
    # properties[i] = [void_i_values(bin1), void_i_values(bin2)]
    # where void_i_values(binj) is a list of values of property for each tracer
    properties = {}
    n_tracers_matrix = []
    counter = 0
    for idx, p_ in zip(digi_idx, prop):

        # Output the list of lists in props_:
        props_ = _properties_single_void(
            idx=idx, prop=p_, available_index=available_index
        )
        # Append this to properties dict:
        properties[str(counter)] = props_

        # Count the number of tracers in each bin and add that to
        # n_tracers_matrix
        n_tracers_matrix.append(list(map(len, props_)))

        counter = counter + 1
    return properties, np.array(n_tracers_matrix)


def _properties_single_void(idx, available_index, prop):
    """Return a property of all tracers within single void.

    Parameters
    ----------
        idx : np.array
            array of digitize indexes of all tracers within a void.
        available_index : np.array
            array of all the available indexes within a void.
        prop : np.array
            array of property values for tracers within voids.
    """
    properties = [prop[idx == i] for i in available_index]
    return properties


def concatenate_props(properties_dict, n_bins):
    """
    Concatenate properties across voids by bin.

    Takes a dictionary of binned properties for multiple voids and concatenates
    them bin-by-bin, creating a list where each element contains all property
    values for that distance bin across all voids.

    Parameters
    ----------
    properties_dict : dict
        Dictionary from property_profile_based_on_dist where keys are void
        indices and values are lists of property arrays per bin.
    n_bins : int
        Number of distance bins (should match the binning used originally).

    Returns
    -------
    list
        List of concatenated property arrays, one per bin. Each element
        contains all property values for that bin across all voids.

    Examples
    --------
    >>> # Concatenate velocity properties across voids
    >>> all_bin_properties = concatenate_props(void_properties, n_bins=20)
    >>>
    >>> # Calculate mean velocity in each bin across all voids
    >>> mean_velocities = [np.mean(bin_props) for bin_props in
    all_bin_properties]
    >>>
    >>> # Properties in first bin across all voids
    >>> all_bin1_props = all_bin_properties[0]

    Notes
    -----
    - Useful for creating stacked profiles while preserving bin structure
    - The output length is n_bins (typically n_bins-1 to exclude overflow)
    - Uses itertools.chain for efficient concatenation of lists
    - Result can be used for statistical analysis per bin
    """
    concatenated_values = []

    for i in np.arange(n_bins)[:-1]:

        concatenated_values.append(
            list(
                itertools.chain.from_iterable(
                    d[i] for d in properties_dict.values()
                )
            )
        )
    return concatenated_values
