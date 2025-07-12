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
    if estimator == "peebles_hauser":
        return PeeblesHauser(**params)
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
    
    alpha_beta_ : list of np.ndarray of shape (N_i, 2)
        List of 2D arrays where each array contains the mapped coordinates
        (alpha, beta) for a void.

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

    alpha_beta_ = attrs.field(
        init=False
    )  # List of arr (N,2) <--> (alpha, beta)

    def __attrs_post_init__(self):
        alpha = self._alpha_mapping()  # list of 1d arrays of alpha
        beta = self._beta_mapping()  # list of 1d arrays of beta
        self.alpha_beta_ = [
            np.array([a, b]).T for a, b in zip(alpha, beta)
        ]  # list of 2D (alpha, beta) arrays

    @abstractmethod
    def _alpha_mapping(self):
        pass

    @abstractmethod
    def _beta_mapping(self):
        pass


# =============================================================================
# MAPPING CONTEXT
# =============================================================================


@attrs.define
class MappingContext:
    strategy: Mapping

    @property
    def alpha_beta(self):
        return self.strategy.alpha_beta_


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
def selector(value):
    """Converter for Estimator Class."""
    mappings = {"mu_s": MuS, "sigma_pi": SigmaPi}
    return mappings[value]

@attrs.define
class Estimator(ABC):
    # Public -changeable- values
    n_batches = attrs.field(default=1)
    _mu_s_bins = attrs.field(default=None)
    _sigma_pi_bins = attrs.field(default=None)
    # input values (Read Only)
    _mapping = attrs.field(
        default="mu_s", converter=selector, repr=False
    )  # Or sigma_pi
    _box = attrs.field(default=None, repr=False)
    _box_randoms = attrs.field(default=None, repr=False)
    _centers = attrs.field(default=None, repr=False)
    _centers_randoms = attrs.field(default=None, repr=False)
    _max_rad = attrs.field(default=None, repr=False)
    _weights = attrs.field(default=None, repr=False)
    # Calculated values
    _dd_counts_ = attrs.field(init=False, repr=False)
    _rr_counts_ = attrs.field(init=False, repr=False)
    _dr_counts_ = attrs.field(init=False, repr=False)
    _rd_counts_ = attrs.field(init=False, repr=False)
    # Dummy variables
    _alpha_bins = attrs.field(default=None, repr=False)
    _beta_bins = attrs.field(default=None, repr=False)

    # Plot accessor
    plot: "plot_acc.VGCFPlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: plot_acc.VGCFEstimatorPlotter(self), takes_self=True
        ),
    )

    def __attrs_post_init__(self):
        # Perform counts
        self._dd_counts_ = self._calculate_dd_counts()
        self._rr_counts_ = self._calculate_rr_counts()
        self._dr_counts_ = self._calculate_dr_counts()
        self._rd_counts_ = self._calculate_rd_counts()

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
    def _estimator(self):
        pass

# =============================================================================
# Properties
# =============================================================================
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

    @property
    def mu_s_bins(self):
        return self._mu_s_bins

    @property
    def sigma_pi_bins(self):
        return self._sigma_pi_bins

    @property
    def alpha_bins(self):
        return self._alpha_bins

    @property
    def beta_bins(self):
        return self._beta_bins

    @property
    def mapping(self):
        return self._mapping

    @property
    def box(self):
        return self._box

    @property
    def box_randoms(self):
        return self._box_randoms

    @property
    def centers(self):
        return self._centers

    @property
    def centers_randoms(self):
        return self._centers_randoms

    @property
    def max_rad(self):
        return self._max_rad

    @property
    def weights(self):
        return self._weights

    @property
    def statistics_(self):
        xi, variance, bins = self._estimator()
        return SimpleNamespace(xi=xi, var=variance, bins=[bins[0], bins[1]])

# =============================================================================
# Setters
# =============================================================================
    @mapping.setter
    def mapping(self, mapping_val):
        self._mapping = mapping_val

    @mu_s_bins.setter
    def mu_s_bins(self, mus: list):
        self._mu_s_bins = mus
        self.mapping = "mu_s"
        self._alpha_bins = mus[0]
        self._beta_bins = mus[1]

    @sigma_pi_bins.setter
    def sigma_pi_bins(self, sigmapi: list):
        self._sigma_pi_bins = sigmapi
        self.mapping = "sigma_pi"
        self._alpha_bins = sigmapi[0]
        self._beta_bins = sigmapi[1]


# =============================================================================
# METHODS
# =============================================================================
    def xi_s_multipoles(self, n):
        stats = self.statistics_
        bins = stats.bins
        return xi_s_multipoles(xi=stats.xi, mu_bin=bins[0], s_bin=bins[1], n=n)

    def _perform_mapping(self):
        """
        1. For the dd, dr, rr arrays, map them to mu_s or sigma_pi space based
        on self.mapping value ["mu_s", "sigma_pi"] you will get a list of
        arrays.

        The array describes the vector void center vs tracer in some coordinate

        2. Build a list of 2D histograms, this list should be lenght equal to
        the number of batches.
        """

        # 1. Step
        maps_ = {
            label: MappingContext(
                strategy=self.mapping(normalized_distance_vectors=xy)
            ).alpha_beta
            for label, xy in zip(
                ["dd", "dr", "rr", "rd"],
                [
                    self._dd_counts_,
                    self._dr_counts_,
                    self._rr_counts_,
                    self._rd_counts_,
                ],
            )
            if xy is not None
        }
        # We will have for each kind of count that is not none, a list of 2d
        # arrays in the desired coordinates
        # A xy_counts_ is a list of (N,3) arrays
        return maps_

    # PERFORM ONE OF THIS FORE EACH MAPPED VALUE
    def _perform_histogram2d(self, xy_alpha_beta_counts):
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
        stacked = np.vstack(xy_alpha_beta_counts)
        max_vals = np.max(stacked, axis=0)
        min_vals = np.min(stacked, axis=0)
        hist2d = []
        for xy in xy_alpha_beta_counts:
            h, abin, bbin = np.histogram2d(
                x=xy[:, 0],
                y=xy[:, 1],
                bins=[self.alpha_bins, self.beta_bins],
                range=[(min_vals[0], max_vals[0]), (min_vals[1], max_vals[1])],
            )
            hist2d.append(h)
        return hist2d, abin, bbin


# =============================================================================
# ESTIMATORS
# =============================================================================


@attrs.define
class ClassicPeebles(Estimator):
    def _calculate_dd_counts(self):
        if self.weights is not None:
            normalized_distances = _grispy_counter(
                max_rad=self.max_rad,
                box=self.box,
                centers=self.centers,
                weights=self.weights,
            )
        else:
            normalized_distances = _grispy_counter(
                max_rad=self.max_rad,
                box=self.box,
                centers=self.centers,
                weights=np.ones(len(self.centers)),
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

    def _get_dr(self, alpha_bins, beta_bins):

        n_box = len(self.box)  # Number of box in the box
        box_volume = (self.box.size()) ** 3  # Volume of the box
        factor = len(self.centers) * n_box / box_volume

        if self.mapping.__name__ == "MuS":
            # mu = alpha_bins[:-1] - alpha_bins[1:]
            mu = alpha_bins[1:] - alpha_bins[:-1]  # Mu bins
            rad3 = (beta_bins**3)[1:] - (beta_bins**3)[
                :-1
            ]  # r^3(i+1) - r^3(i)
            dr = 2 * 2 * np.pi * (1 / 3) * np.outer(mu, rad3)

        if self.mapping.__name__ == "SigmaPi":
            sigma = (alpha_bins**2)[1:] - (alpha_bins**2)[:-1]
            pi = beta_bins[1:] - beta_bins[:-1]
            dr = 2 * 2 * np.pi * np.outer(sigma, pi)  # 2 is for z up z down

        return factor * dr

    def _estimator(self):
        maps_ = self._perform_mapping()
        hist2d, abin, bbin = self._perform_histogram2d(maps_["dd"])
        dr = self._get_dr(alpha_bins=abin, beta_bins=bbin)

        # Perorm jackknife over our hist2 list for this case
        counts_mean_jackknife, cov = _block_jackknife(
            var_=hist2d, n_blocks=self.n_batches
        )

        # Build xi estimator:
        xi_ = np.sum(hist2d, axis=0) / dr
        xi_ = xi_ - 1
        return xi_, cov, [abin, bbin]


@attrs.define
class PeeblesHauser(Estimator):
    def _calculate_dd_counts(self):
        normalized_distances = _grispy_counter(
            max_rad=self.max_rad,
            box=self.box,
            centers=self.centers,
            weights=self.weights,
        )
        return normalized_distances

    def _calculate_dr_counts(self):
        normalized_distances = _grispy_counter(
            max_rad=self.max_rad,
            box=self.box_randoms,
            centers=self.centers,
            weights=self.weights,
        )
        return normalized_distances

    def _calculate_rr_counts(self):
        """Dummy implementation"""
        return None

    def _calculate_rd_counts(self):
        """Dummy implementation"""
        return None

    def _estimator(self, dd, dr):
        # PEEBLES HAUSER ESTIMATOR
        # Validators
        if not len(dd) == len(dr):
            raise ValueError("Lists shall be the same size")
        elif not set(list(map(np.shape, dd))) == set(list(map(np.shape, dr))):
            raise ValueError("Array elements shapes are not the same")
        # Here we are computing the lists quotients
        xi_ = [dd_ / dr_ for dd_, dr_ in zip(dd, dr)]
        return xi_

    def get_xi(self):
        # Remember mus = [(dd, abin, bbin), (dr, abin, bbin)] in mus coords
        # Remember spi = [(dd, abin, bbin), (dr, abin, bbin)] in spi coords
        # Bins are the same
        mapping = self._map_and_build_hist2d()
        # Here p_h_ = xi_jack, cov
        xi_ = self._estimator(dd=mapping[0][0], dr=mapping[1][0])
        p_h_ = self._jackknife(xi_=xi_)
        return SimpleNamespace(
            xi=p_h_[0], var=p_h_[1], bins=[mapping[0][1], mapping[0][2]]
        )


# =============================================================================
# UTILS
# =============================================================================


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
