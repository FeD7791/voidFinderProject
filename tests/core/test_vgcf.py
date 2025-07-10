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


from voidfindertk.core import vgcf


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


def test_inicialization(generic_void_builder):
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
    vgcf_.sigma_pi_bins = [20, 60]

    assert vgcf_.n_batches == 1
    assert vgcf_.mu_s_bins == [20, 60]
    assert vgcf_.sigma_pi_bins == [20, 60]
    assert vgcf_.mapping == "mu_s"
    assert vgcf_.box == void.box
    assert vgcf_.box_randoms == None
    assert vgcf_.centers == void.centers
    assert vgcf_.centers_randoms == None
    assert vgcf_.max_rad ==20
    assert vgcf_.weights==np.ones(len(void.centers_))
    import ipdb; ipdb.set_trace()
    # For the classic estimator
    assert vgcf_.dd_counts_
    assert vgcf_.rr_counts_
    assert vgcf_.dr_counts_
    assert vgcf_.rd_counts_
    assert vgcf_.alpha_bins==20
    assert vgcf_.beta_bins==60



def test_mappings(generic_void_builder):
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

    #  Get the counts
    counts = vgcf_.dd_counts_
    # Option a
    musmap = vgcf.MappingContext(
        strategy=vgcf.MuS(normalized_distance_vectors=counts)
    ).alpha_beta

    # Stack all the arrays
    musmap = np.concatenate(musmap)

    # Option b
    stacked_counts = np.concatenate(counts)
    musmap2 = vgcf.MappingContext(
        strategy=vgcf.MuS(normalized_distance_vectors=[stacked_counts])
    ).alpha_beta

    musmap3 = vgcf_._perform_mapping()
    vgcf_.set_mapping(mapping="sigma_pi")
    assert np.all(musmap == musmap2[0])
    assert np.all(musmap == np.concatenate(musmap3[0]))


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
