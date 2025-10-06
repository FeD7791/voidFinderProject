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


"""Tests for Void-Galaxy Correlation Function Module."""


# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest


from voidfindertk.core.voids.accessors import vgcf


# =============================================================================
# UTILS
# =============================================================================


def volume_mus(mubin, sbin):
    mu = mubin[1:] - mubin[:-1]  # Mu bins
    rad3 = (sbin**3)[1:] - (sbin**3)[:-1]  # r^3(i+1) - r^3(i)
    dr = 2 * np.pi * (1 / 3) * np.outer(mu, rad3)
    return dr


def volume_sigmapi(sigmabin, pibin):
    sigma = (sigmabin**2)[1:] - (sigmabin**2)[:-1]
    pi = pibin[1:] - pibin[:-1]
    dr = 2 * np.pi * np.outer(sigma, pi)  # 2 is for z up z down
    return dr


# =============================================================================
# TESTS
# =============================================================================


def test_inicialization_classic_peebles(generic_void_builder):
    """
    Purpose: check that properties behave the way they were intented to.
    """
    void = generic_void_builder(rad=10)
    vgcf_ = vgcf.vgcf_statistic(
        centers=void.centers_,
        box=void.box,
        max_rad=20,
        box_randoms=None,
        weights=np.ones(len(void.centers_)),
        estimator="classic",
    )
    # Set bins
    vgcf_.mu_s_bins = [20, 60]
    assert vgcf_.mapping.__name__ == "MuS"
    assert vgcf_.mu_s_bins == [20, 60]
    vgcf_.sigma_pi_bins = [20, 60]
    assert vgcf_.mapping.__name__ == "SigmaPi"
    assert vgcf_.sigma_pi_bins == [20, 60]

    assert vgcf_.n_batches == 1
    assert vgcf_.box == void.box
    assert vgcf_.box_randoms is None
    assert np.all(vgcf_.centers == void.centers)
    assert vgcf_.centers_randoms is None
    assert vgcf_.max_rad == 20
    assert np.all(vgcf_.weights == np.ones(len(void.centers_)))

    # For the classic estimator
    assert vgcf_.dd_counts_ is not None
    assert vgcf_.rr_counts_ is None
    assert vgcf_.dr_counts_ is None
    assert vgcf_.rd_counts_ is None
    assert vgcf_.alpha_bins == 20
    assert vgcf_.beta_bins == 60

    # You are able to change this values
    vgcf_.n_batches = 10
    assert vgcf_.n_batches == 10

    # This are FORBIDDEN to change values
    with pytest.raises(AttributeError):
        vgcf_.dd_counts_ = 5
        vgcf_.rr_counts_ = 5
        vgcf_.dr_counts_ = 5
        vgcf_.rd_counts_ = 5
        vgcf_.alpha_bins = 5
        vgcf_.beta_bins = 5
        vgcf_.mapping = 5
        vgcf_.box = 5
        vgcf_.box_randoms = 5
        vgcf_.centers = 5
        vgcf_.centers_randoms = 5
        vgcf_.max_rad = 5
        vgcf_.statistics_ = 5

    # Is my estimator classicpeebles really?
    assert type(vgcf_).__name__ == "ClassicPeebles"


def test_mus_mapping():
    rng = np.random.default_rng(seed=42)
    cloud = rng.uniform(0, 1000, size=(1000000, 3))

    mus = vgcf.MuS(normalized_distance_vectors=[cloud])
    alpha_beta = mus.alpha_beta_[0]
    alpha = alpha_beta.T[0]
    beta = alpha_beta.T[1]

    # Imagine the center of the void is in (0,0,0)
    assert np.floor(np.min(alpha)) == 0.0
    assert np.ceil(np.max(alpha)) == 1.0
    assert np.all(beta == np.linalg.norm(cloud, axis=1))


def test_sigmapi_mapping():
    rng = np.random.default_rng(seed=42)
    cloud = rng.uniform(0, 1000, size=(1000000, 3))

    sigmapi = vgcf.SigmaPi(normalized_distance_vectors=[cloud])
    alpha_beta = sigmapi.alpha_beta_[0]
    alpha = alpha_beta.T[0]
    beta = alpha_beta.T[1]

    sigma = np.linalg.norm(np.vstack((cloud.T[0], cloud.T[1])).T, axis=1)
    pi = cloud.T[2]

    assert np.all(sigma == alpha)
    assert np.all(pi == beta)


def test_monopole(generic_void_builder):
    voids = generic_void_builder(rad=30)

    # Perform Counts
    vgcf = voids.void_galaxy_corr(max_rad=100)

    vgcf.n_batches = 1
    vgcf.mu_s_bins = [20, 80]
    integration_value, s_mids, integration_error = vgcf.xi_s_multipoles(n=0)

    zeros = np.zeros(len(integration_value))

    # Values of this should go to zero, otherwise there is a normalization
    # problem.
    np.testing.assert_allclose(
        integration_value[-10:], zeros[-10:], rtol=1e-6, atol=0.1
    )
    np.testing.assert_allclose(
        integration_value[-5:], zeros[-5:], rtol=1e-6, atol=0.05
    )


def test_quadrupole(generic_void_builder):
    voids = generic_void_builder(rad=30)
    # Perform Counts
    vgcf = voids.void_galaxy_corr(max_rad=100)

    vgcf.n_batches = 1
    vgcf.mu_s_bins = [20, 40]

    integration_value, s_mids, integration_error = vgcf.xi_s_multipoles(n=2)

    zeros = np.zeros(len(integration_value))

    np.testing.assert_allclose(
        integration_value[-10:], zeros[-10:], rtol=1e-6, atol=0.1
    )


def test_histogram(generic_void_builder):
    void = generic_void_builder(rad=30)
    vgcf_ = vgcf.vgcf_statistic(
        centers=void.centers_,
        box=void.box,
        max_rad=60,
        random_box=None,
        weights=np.ones(len(void.centers_)),
        n_batches=10,
        estimator="classic",
        mapping="mu_s",
        alpha_bins=20,
        beta_bins=20,
    )

    counts = vgcf_.dd_counts_
    stacked_counts = np.concatenate(counts)

    mapping = vgcf_._perform_mapping()
    mapping_concat = np.concatenate(mapping["dd"])
    mu = mapping_concat.T[0]
    s = mapping_concat.T[1]
    musmap2 = vgcf.MappingContext(
        strategy=vgcf.MuS(normalized_distance_vectors=[stacked_counts])
    ).alpha_beta

    assert np.all(musmap2[0].T[0] == mu)
    assert np.all(musmap2[0].T[1] == s)

    hist2d, abin, bbin = np.histogram2d(
        musmap2[0].T[0], musmap2[0].T[1], bins=[20, 20]
    )
    hist2d_2, abin, bbin = vgcf_._perform_histogram2d(
        xy_alpha_beta_counts=musmap2
    )

    assert np.all(hist2d == hist2d_2[0])


def test_vgcf_xi_mus(generic_void_builder):
    void = generic_void_builder(rad=30)
    vgcf_ = vgcf.vgcf_statistic(
        centers=void.centers_,
        box=void.box,
        max_rad=60,
        random_box=None,
        weights=np.ones(len(void.centers_)),
        n_batches=10,
        estimator="classic",
        mapping="mu_s",
        alpha_bins=20,
        beta_bins=20,
    )
    stats = vgcf_.statistics_

    # Option B

    # GET THE COUNTS
    counts = vgcf_.dd_counts_
    # do mapping
    musmap = vgcf.MappingContext(
        strategy=vgcf.MuS(normalized_distance_vectors=counts)
    ).alpha_beta
    # Stack all the arrays
    musmap = np.concatenate(musmap)
    # Do histogram
    h, abin, bbin = np.histogram2d(musmap.T[0], musmap.T[1], bins=[20, 20])
    # Calculate volume using volume utils
    vol = volume_mus(mubin=abin, sbin=bbin)
    # Calculate factor
    n_voids = len(void.centers)
    rho = len(void.box) / (void.box.size() ** 3)
    factor = n_voids * rho
    # get xi
    xi_mat = h[0] / (factor * vol) - 1
    assert np.allclose(stats.xi, xi_mat, atol=0.000001)


def test_vgcf_xi_sigmapi(generic_void_builder):
    void = generic_void_builder(rad=30)
    vgcf_ = vgcf.vgcf_statistic(
        centers=void.centers_,
        box=void.box,
        max_rad=60,
        random_box=None,
        weights=np.ones(len(void.centers_)),
        n_batches=10,
        estimator="classic",
        mapping="sigma_pi",
        alpha_bins=20,
        beta_bins=20,
    )
    stats = vgcf_.statistics_

    # Option B

    # GET THE COUNTS
    counts = vgcf_.dd_counts_
    # do mapping
    musmap = vgcf.MappingContext(
        strategy=vgcf.MuS(normalized_distance_vectors=counts)
    ).alpha_beta
    # Stack all the arrays
    musmap = np.concatenate(musmap)
    # Do histogram
    h, abin, bbin = np.histogram2d(musmap.T[0], musmap.T[1], bins=[20, 20])
    # Calculate volume using volume utils
    vol = volume_sigmapi(sigmabin=abin, pibin=bbin)
    # Calculate factor
    n_voids = len(void.centers)
    rho = len(void.box) / (void.box.size() ** 3)
    factor = n_voids * rho
    # get xi
    xi_mat = h[0] / (factor * vol) - 1
    assert np.allclose(stats.xi, xi_mat, atol=0.000001)


def test_plots(generic_void_builder):
    void = generic_void_builder(rad=30)
    vgcf_ = vgcf.vgcf_statistic(
        centers=void.centers_,
        box=void.box,
        max_rad=60,
        random_box=None,
        weights=np.ones(len(void.centers_)),
        n_batches=10,
        estimator="classic",
        mapping="sigma_pi",
        alpha_bins=20,
        beta_bins=20,
    )
    vgcf_.plot.xi_s_mu()
    vgcf_.plot.xi_s_multipoles(n=0)
    vgcf_.plot.xi_sigma_pi()
