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

"""Void-Galaxy Correlation Function Module."""

# =============================================================================
# IMPORTS
# =============================================================================
from abc import ABC, abstractmethod
from types import SimpleNamespace


import attrs

import grispy as gsp

import numpy as np

from scipy.integrate import simpson
from scipy.ndimage import gaussian_filter1d
from scipy.special import legendre


from voidfindertk.core import plot_acc
from voidfindertk.utils import periodicity, box_to_grid


# =============================================================================
# FUNCTIONS
# =============================================================================


def vgcf_statistic(
    *,
    centers,
    box,
    box_randoms,
    max_rad,
    weights,
    estimator,
):
    # Mandatory parameters for the first search
    params = {
        "centers": centers,
        "box": box,
        "box_randoms": box_randoms,
        "max_rad": max_rad,
        "weights": weights,
    }
    if estimator == "classic":
        return ClassicPeebles(**params)


# =============================================================================
# GRISPY COUNTER
# =============================================================================


def _grispy_counter(max_rad, box, centers, weights, **grispy_kwargs):
    """
    Compute normalized distances from centers to nearby tracers using a Grispy
    grid.


    Parameters
    ----------
    max_rad : float
        Maximum search radius around each center.
    box : Box
        Simulation box object containing the tracers and the box properties.
    centers : np.ndarray of shape (N, 3)
        Coordinates of the center points from which distances to tracers will
        be computed.
    weights : np.ndarray of shape (N,)
        Normalization weights for each center. Typically, these correspond to
        a physical scale like void radii.
    **grispy_kwargs
        Additional keyword arguments passed to the `get_grispy_grid_from_box()`
        function to customize the grid creation.

    Returns
    -------
    normalized_distances : list of np.ndarray
        A list of arrays, one for each center, containing the normalized
        (x, y, z) distances from the center to each tracer found within
        `max_rad`. Each array has shape (M_i, 3), where M_i is the number of
        tracers found around center `i`.

    Raises
    ------
    ValueError
        If the number of centers and weights do not match.

    """
    # Validators:
    # 1) centers.shape == weights.shape (both shall be np.ndarray)
    if not centers.shape[0] == weights.shape[0]:
        raise ValueError(
            "center and weight shall be numpy arrays of the same shape"
        )
    
    xyz = box.xyz_

    # Map xyz ---> grid (Grispy)
    grid = box_to_grid.get_grispy_grid_from_box(box=box, **grispy_kwargs)

    # Bubble search using grispy
    bubble_dist, bubble_ind = grid.bubble_neighbors(
        centers, distance_upper_bound=max_rad
    )
    box_size = box.size()
    # Compute distances from void
    # Given a set of id of box within a void, calculate the distance from
    # that tracer to that void center.
    xyz_center_tracer = []
    for id_, center in zip(bubble_ind, centers):
        c_coordinates = periodicity.min_image_convention(
            arr=xyz[id_], box_length=box_size, ref=center
        )

        # Clean [0,0,0] values. This values are obtained when ref=center
        # is one of the tracers

        c_ = c_coordinates - center
        mask = ~np.all(c_ == 0, axis=1)
        xyz_center_tracer.append(c_[mask])
    # In this step we will normalize the distances to the weights
    # This weights could be for example the radius of a void
    # The number of weight should be the same number as voids and centers

    normalized_distances = [
        dist / w for dist, w in zip(xyz_center_tracer, weights)
    ]
    # You will then be returning (x,y,z) vectors that go from the center
    # of the void to each tracer within it

    return normalized_distances


# =============================================================================
# STRATEGIES FOR COORDINATE MAPPING
# =============================================================================

# =============================================================================
# ABC - MAPPING
# =============================================================================


@attrs.define
class Mapping(ABC):
    """
    Abstract base class for coordinate mappings of normalized distance vectors.

    This class defines the interface for computing two coordinate mappings, 
    commonly referred to as alpha and beta, from normalized distance vectors.
    Subclasses must implement the `_alpha_mapping` and `_beta_mapping` methods
    to define how these coordinates are computed.

    Attributes
    ----------
    normalized_distance_vectors : list of np.ndarray, optional
        List of arrays containing normalized (x, y, z) distance vectors
        from void centers to tracers.
    
    alpha_ : list of numpy.ndarray. len(alpha_) = n_voids
        List of alpha coordinates per void. Each element of the list is an
        array of tracers in alpha coordinates for a particular void.

    beta_ : list of numpy.ndarray. len(beta_) = n_voids
        List of beta coordinates per void. Each element of the list is an
        array of tracers in beta coordinates for a particular void.

    Methods
    -------
    _alpha_mapping()
        Abstract method. Should be implemented to compute the alpha coordinates
        for the normalized distance vectors.
    
    _beta_mapping()
        Abstract method. Should be implemented to compute the beta coordinates
        for the normalized distance vectors.

    """
    # This are the distance vector from void center to box
    normalized_distance_vectors = attrs.field(default=None)

    alpha_ = attrs.field(init=False)
    beta_ = attrs.field(init=False)

    def __attrs_post_init__(self):
        self.alpha_ = self._alpha_mapping()  # list of 1d arrays of alpha
        self.beta_ = self._beta_mapping()  # list of 1d arrays of beta

    @abstractmethod
    def _alpha_mapping(self):
        pass

    @abstractmethod
    def _beta_mapping(self):
        pass



# =============================================================================
# MAPPINGS
# =============================================================================


@attrs.define(repr=False)
class MuS(Mapping):
    """
    Mapping implementation for the (μ, s) coordinate system.

    Attributes
    ----------
    normalized_distance_vectors : list of np.ndarray
        List of arrays, each with shape (N_i, 3), containing normalized
        (x, y, z) distance vectors from void centers to tracers.
    
    alpha_beta_ : list of np.ndarray of shape (N_i, 2)
        List of 2D arrays where each array contains the (μ, s) coordinates for
        the tracers in a given void. These are computed automatically during
        initialization.

    Methods
    -------
    _alpha_mapping()
        Computes μ = |z / r| for each tracer distance vector.
    
    _beta_mapping()
        Computes s = r, the Euclidean distance for each tracer.

    """
    mu = attrs.field(init=False)
    s = attrs.field(init=False)
    def __attrs_post_init__(self):
        super().__attrs_post_init__()
        self.mu = self.alpha_
        self.s = self.beta_

    def _alpha_mapping(self):
        # Use this to map to the mu coordinate
        # $\mu = |cos(\theta)| = |z/r|$ ; xyz_void.T[2] = z , dist = r
        # First calculate r for each distance
        cos_mu = [
            # np.linalg.norm(xyz, axis=0) : for (x,y,z) --> r
            # xyz.T[2] = z coordinate of (x,y,z)
            # The below expression is then: z/r
            np.abs(xyz.T[2] / np.linalg.norm(xyz, axis=1))
            for xyz in self.normalized_distance_vectors
        ]

        return cos_mu

    def _beta_mapping(self):
        # Use this to map to the s coordinate
        s = [
            np.linalg.norm(xyz, axis=1)
            for xyz in self.normalized_distance_vectors
        ]

        return s

    def __repr__(self):
        return "<MuS>"


@attrs.define(repr=False)
class SigmaPi(Mapping):
    """
    Mapping implementation for the (σ, π) coordinate system.

    Attributes
    ----------
    normalized_distance_vectors : list of np.ndarray
        List of arrays, each with shape (N_i, 3), containing normalized
        (x, y, z) distance vectors from void centers to tracers.
    
    alpha_beta_ : list of np.ndarray of shape (N_i, 2)
        List of 2D arrays where each array contains the (σ, π) coordinates for
        the tracers in a given void.

    Methods
    -------
    _alpha_mapping()
        Computes σ = sqrt(x² + y²) for each tracer distance vector.

    _beta_mapping()
        Computes π = |z| for each tracer distance vector.

    """
    sigma = attrs.field(init=False)
    pi = attrs.field(init=False)

    def __attrs_post_init__(self):
        super().__attrs_post_init__()
        self.sigma = self.alpha_
        self.pi = self.beta_

    def _alpha_mapping(self):
        # sigma = sqrt(x**2 + y**2)
        sigma = [
            np.sqrt(xyz.T[0] ** 2 + xyz.T[1] ** 2)
            for xyz in self.normalized_distance_vectors
        ]
        return sigma

    def _beta_mapping(self):
        # pi = z
        pi = [np.abs(xyz.T[2]) for xyz in self.normalized_distance_vectors]
        return pi

    def __repr__(self):
        return "<SigmaPi>"




# =============================================================================
# ABC -ESTIMATOR
# =============================================================================


@attrs.define
class Estimator(ABC):

    # Calculated values
    _dd_counts_ = attrs.field(init=False, repr=False)
    _rr_counts_ = attrs.field(init=False, repr=False)
    _dr_counts_ = attrs.field(init=False, repr=False)
    _rd_counts_ = attrs.field(init=False, repr=False)

    # Dict that holds extra values if needed
    _extra = attrs.field(repr=False, validator=attrs.validators.instance_of(dict))

    # Plot accessor
    plot: "plot_acc.VGCFPlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: plot_acc.VGCFEstimatorPlotter(self), takes_self=True
        ),
    )

    def __attrs_post_init__(self):
       # Perform counts
            dd_ = self._calculate_dd_counts()
            rr_ = self._calculate_rr_counts()
            dr_ = self._calculate_dr_counts()
            rd_ = self._calculate_rd_counts()

            counts = [dd_, rr_, dr_, rd_]

            maps_ = [
                (
                _perform_mapping(mapping="mu_s", ab=ab),
                _perform_mapping(mapping="sigma_pi", ab=ab)
                ) for ab in counts if counts is not None
                ]
            
            self._dd_counts_ = maps_[0] # (MuS, SigmaPi)
            self._rr_counts_ = maps_[1] # (MuS, SigmaPi)
            self._dr_counts_ = maps_[2] # (MuS, SigmaPi)
            self._rd_counts_ = maps_[3] # (MuS, SigmaPi)


    @abstractmethod
    def _calculate_dd_counts(self):
        pass

    @abstractmethod
    def _calculate_dr_counts(self):
        pass

    @abstractmethod
    def _calculate_rr_counts(self):
        pass

    @abstractmethod
    def _calculate_rd_counts(self):
        pass

    @abstractmethod
    def xi_mu_s(self):
        pass

    @abstractmethod
    def xi_sigma_pi(self):
        pass

    @abstractmethod
    def xi_mu_s_multiples(self):
        pass

    @property
    def dd_counts_(self):
        return self._dd_counts_

    @property
    def rr_counts_(self):
        return self._rr_counts_

    @property
    def dr_counts_(self):
        return self._dr_counts_

    @property
    def rd_counts_(self):
        return self._rd_counts_





# =============================================================================
# ESTIMATORS
# =============================================================================

@attrs.define
class ClassicPeebles(Estimator):

    def _calculate_dd_counts(self):
        normalized_distances = _grispy_counter(
            max_rad=self._extra['max_rad'],
            box=self._extra['box'],
            centers=self._extra['centers'],
            weights=self._extra['weights'],
        )

        return normalized_distances

    def _calculate_dr_counts(self):
        """Dummy implementation"""
        return None

    def _calculate_rr_counts(self):
        """Dummy implementation"""
        return None

    def _calculate_rd_counts(self):
        """Dummy implementation"""
        return None

    def xi_mu_s(self, mu_bins, s_bins, n_batches):
        
        # Select MuS coordinates
        mus_dd = self.dd_counts_[0]

        
        # For DD perform histogram
        hist2d, mubin, sbin = _perform_histogram2d(
            alpha=mus_dd.mu,
            beta=mus_dd.s,
            alpha_bins=mu_bins,
            beta_bins=s_bins
        )

        # calculate DR
        dr = _get_dr(
            map_="mu_s",
            box=self._extra['box'],
            centers=self._extra['centers'],
            alpha_bins=mubin,
            beta_bins=sbin
            )

        counts_mean_jackknife, cov = _block_jackknife(
            var_=hist2d, n_blocks=n_batches
        )

        # Build xi estimator:
        xi_ = np.sum(hist2d, axis=0) / dr
        xi_ = xi_ - 1
        return xi_, cov, mubin, sbin



    def multipoles(self, n, s_bins, mu_bins, n_batches=10):
        xi, cov, mubin, sbin = self.xi_mu_s(
            mu_bins=mu_bins,
            s_bins=s_bins,
            n_batches=n_batches
            )
        return xi_s_multipoles(xi=xi, s_bins=sbin, mu_bin=mubin, n=n)



    def xi_sigma_pi(self, sigma_bins, pi_bins, n_batches):
        
        # Select SigmaPi coordinates
        sigma_pi_dd = self.dd_counts_[1]

        # For DD perform histogram
        hist2d, sigmabin, pibin = _perform_histogram2d(
            alpha=sigma_pi_dd.sigma,
            beta=sigma_pi_dd.pi,
            alpha_bins=sigma_bins,
            beta_bins=pi_bins
        )

        # calculate DR
        dr = _get_dr(
            map_="mu_s",
            n_box=self._extra['n_box'],
            n_voids=self._extra['n_voids'],
            box_volume=self._extra['box_volume'],
            alpha_bins=sigmabin,
            beta_bins=pibin
            )

        counts_mean_jackknife, cov = _block_jackknife(
            var_=hist2d, n_blocks=n_batches
        )

        # Build xi estimator:
        xi_ = np.sum(hist2d, axis=0) / dr
        xi_ = xi_ - 1
        return xi_, cov, sigmabin, pibin




# =============================================================================
# UTILS
# =============================================================================

def _get_dr(map_, box, centers, alpha_bins, beta_bins):
    """Calculates DR, based on bins.

    Parameters
    ----------
        map_: str , [mu_s, sigma_pi]
            Mapping selection
        n_box : int
            Number of tracers in the box (len(box))
        box_volume : float
            Volume of the box (box.size()**3)
        n_voids : int
            Number of voids
        alpha_bins : numpy.ndarray
        beta_bins : numpy.ndarray
    Returns
    -------
        dr : numpy.ndarray
    """
    n_voids = len(centers)
    n_box = len(box)
    box_volume = box.size()**3
    factor = n_voids * n_box / box_volume

    if map_ == "mu_s":
        mu = alpha_bins[1:] - alpha_bins[:-1]
        rad3 = (beta_bins**3)[1:] - (beta_bins**3)[:-1]
        dr = 2 * 2 * np.pi * (1 / 3) * np.outer(mu, rad3)

    if map_ == "sigma_pi":
        sigma = (alpha_bins**2)[1:] - (alpha_bins**2)[:-1]
        pi = beta_bins[1:] - beta_bins[:-1]
        dr = 2 * 2 * np.pi * np.outer(sigma, pi)

    return factor * dr

def _selector(value):
    """Converter for Estimator Class."""
    mappings = {"mu_s": MuS, "sigma_pi": SigmaPi}
    return mappings[value]

def _perform_mapping(mapping, ab):

    """Maps counts in (x,y,z) coordinates to an specified coordinate.

    Parameters
    ----------
        mapping: str, ["mu_s", "sigma_pi"].
            Coordinate selection used to perform the mapping
        
        ab: list
            List of (x,y,z) coordinates of tracers within array.
    """

    map_ = _selector(value=mapping)

    mapped_values = map_(normalized_distance_vectors=ab)


    return mapped_values



def _perform_histogram2d(alpha, beta, alpha_bins, beta_bins):
    # each xy_alpha_beta_counts has a list of (N,2) arrays (alpha, beta):
    # (mu,s) or (sigma, pi)
    # Here N = number of voids
    """Calculates histogram2d for a given void
    Parameters
    ----------
        xy_alpha_beta_counts : list
            List of (alpha, beta) coordinates for each void. The list has
            length of N, where N is the number of voids
    Returns
    -------
        hist2d, abin, bbin : tuple
        hist2d : List of 2d histograms for each of the N voids.
        abin : np.ndarray of alpha coordinates bins
        bbin : np.ndarray of beta coordinates bins
    """


    hist2d = []
    for a, b in zip(alpha, beta):
        h, abin, bbin = np.histogram2d(
            x=a,
            y=b,
            bins=[alpha_bins, beta_bins],
            range=[(np.min(a), np.max(a)), (np.min(b), np.max(b))]
        )
        hist2d.append(h)
    return hist2d, abin, bbin


def _split_list(lst, n):
    """
    Split a list into n parts as evenly as possible.

    Parameters:
        lst (list): The list to split.
        n (int): The number of parts to split into.

    Returns:
        List of lists: A list containing n sublists.
    """
    k, r = divmod(len(lst), n)
    return [
        lst[i * k + min(i, r) : (i + 1) * k + min(i + 1, r)] for i in range(n)
    ]


def _simpson_integration(x, y):

    # Integration
    area_simpson = simpson(
        y=y, x=x
    )  # Better for smooth data with even spacing

    # Error
    # x = bin centers or edges, y = histogram values
    h = np.mean(np.diff(x))
    # Smooth y to reduce noise before differentiating
    y_smooth = gaussian_filter1d(y, sigma=1.0)
    f4 = np.gradient(
        np.gradient(np.gradient(np.gradient(y_smooth, x), x), x), x
    )
    f4_max = np.max(np.abs(f4))

    # Simpson's rule error estimate
    error_simpson = (x[-1] - x[0]) * h**4 * f4_max / 180
    return area_simpson, error_simpson


def _remove_single_block_and_calculate_theta_i(blocks, n_var):
    """Calculates theta(i) removing a block at a time. Each block has
    m number of variables (voids). The total number of variables are n_var
    (This would be the total number of voids)

    Parameters
    ----------
        blocks : list
            List of blocks
        n_var : int
            Total number of variables
    Return
    ------
        theta_i : list
            List of theta(i) values where each is calculated removing a block.
    """
    # Because you will have blocks with different amount of elements np.sum
    # cannot be performed, we will have to map each block to the sum of
    # elements in each block
    # The following is a list of the same len(blocks)
    map_blocks_to_sum = list(map(lambda x: np.sum(x, axis=0), blocks))
    len_of_each_block = list(map(len, blocks))
    sum_of_all_blocks = np.sum(map_blocks_to_sum, axis=0)
    # But each block now its is just a matrix element instead of serveral.

    # Remove single contribution of each block (that is theta_i)
    blocks_minus_single_block = sum_of_all_blocks - map_blocks_to_sum
    return [
        b / lenb
        for b, lenb in zip(blocks_minus_single_block, len_of_each_block)
    ]


def _block_jackknife(var_: list, n_blocks: int):
    """
    Parameters
    ----------
        var_ : list
            List of the estochastic variable var to be used to calculate the
            covariance matrix.
        n_blocks : int
            Number of blocks the list input of var_ is going to be devided.
            Each batch will contain m var_ elements.
    Notes
    -----
        We are asuming that var_ has a list of N values, and the covariance
        matrix is calculted using the remove 1 element at a time.
    """
    # 1) Divide data in B blocks
    blocks = _split_list(var_, n_blocks)

    # 2) For each block we remove block i and calculate theta(i)
    list_of_theta_i = _remove_single_block_and_calculate_theta_i(
        blocks=blocks, n_var=len(var_)
    )

    # 3) Build theta_jack summing over the theta_i (This is the mean)
    theta_jack = (1 / n_blocks) * np.sum(list_of_theta_i, axis=0)

    # 4) Compute the variance factor
    var_factor = (n_blocks - 1) / n_blocks

    # 5) Construct theta(i)-theta_{jack}
    theta_blocks = list_of_theta_i - theta_jack

    # 6)Flatten mean and each block (Generate B 1d arrays of abin+bbin long)
    blocks_reshaped = np.reshape(theta_blocks, (n_blocks, -1))

    # Finally calculate matrix for variance, this should be  abin+bbin x
    # abin+bbin
    matrix = blocks_reshaped.T @ blocks_reshaped
    # Multiply by factor to get the final covariance
    covariance = var_factor * matrix
    return theta_jack, covariance


def xi_s_multipoles(xi, mu_bin, s_bin, n):

    # Elaborate mu bins
    mu_mids = 0.5 * (mu_bin[1:] + mu_bin[:-1])

    # Set legendre polinomial of n degree
    pol = legendre(n)

    # Elaborate weihgts for the sum
    # weights = (2 * n + 1) * pol(mu_mids) * dmus
    weights = (2 * n + 1) * pol(mu_mids)

    # Perform integration
    # mpols = np.sum((xi.T*weights).T, axis=0)
    mpols = (xi.T * weights).T

    # Now perform integration on each row:
    integration_full_out = np.array(
        [_simpson_integration(x=mu_mids, y=y) for y in mpols.T]
    )

    integration_value = integration_full_out.T[0]
    integration_error = integration_full_out.T[1]

    # Calculate mids of s coordinates
    s_mids = 0.5 * (s_bin[1:] + s_bin[:-1])

    return integration_value, s_mids, integration_error
