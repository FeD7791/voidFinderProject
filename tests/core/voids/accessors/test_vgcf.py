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


"""Tests for Void-Galaxy Correlation Function Module."""


# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np


# =============================================================================
# TESTS
# =============================================================================


def test_vgcf_multipoles(load_mock_voids_for_statistics):
    voids = load_mock_voids_for_statistics
    vgcf = voids.void_galaxy_corr(profile_type="fixed_scale")

    monopole_ = vgcf.xi_s_multipoles(
        s_bins=50, mu_bins=10, s_range=[0, 100], n=0, n_batches=10
    )

    quadrupole_ = vgcf.xi_s_multipoles(
        s_bins=50, mu_bins=10, s_range=[0, 100], n=2, n_batches=10
    )

    quadrupole = np.array(
        [
            -0.09172406,
            0.00083363,
            0.03211212,
            0.02202887,
            0.02457201,
            0.0368291,
            0.00906236,
            0.01271238,
            -0.01026739,
            0.01531544,
            0.01655354,
            0.00457363,
            0.01012037,
            -0.00616207,
            0.00232098,
            0.00341965,
            0.00144933,
            0.01036103,
            0.00622386,
            -0.00475139,
            0.01074942,
            0.01687682,
            0.01480894,
            -0.00355785,
            0.00332778,
            0.02692416,
            0.00446447,
            0.0032772,
            0.01314442,
            0.02909042,
            0.00508293,
            0.00570523,
            0.00080644,
            -0.00077301,
            0.00108878,
            0.01321479,
            -0.00545326,
            0.0100525,
            0.01637302,
            -0.00277283,
            -0.0013726,
            -0.00265437,
            0.00175957,
            -0.00944078,
            -0.00069278,
            0.0021469,
            0.00451203,
            0.00711955,
            0.01326722,
            0.00269227,
        ]
    )

    monopole = np.array(
        [
            -7.85262325e-01,
            -8.69623555e-01,
            -8.82741928e-01,
            -8.95533023e-01,
            -9.00551815e-01,
            -8.76997788e-01,
            -8.84388280e-01,
            -8.71347991e-01,
            -8.61335868e-01,
            -8.55388835e-01,
            -8.43406930e-01,
            -8.38067780e-01,
            -8.29446090e-01,
            -8.21869799e-01,
            -6.78659193e-01,
            -4.56007819e-01,
            -2.88270770e-01,
            -1.68154383e-01,
            -9.44217442e-02,
            -3.27629830e-02,
            6.33805554e-03,
            1.21854593e-02,
            1.99686124e-02,
            2.49609345e-02,
            1.93034636e-02,
            2.01828107e-02,
            2.23862482e-02,
            1.94952655e-02,
            2.81876891e-02,
            2.77348396e-02,
            2.46010794e-02,
            1.82096649e-02,
            1.58111826e-02,
            1.16571194e-02,
            1.74708195e-02,
            1.14848718e-02,
            1.08841844e-02,
            1.05306076e-02,
            5.69857181e-03,
            8.62712390e-03,
            6.42739287e-03,
            1.79052568e-03,
            1.34468094e-03,
            -4.31491971e-04,
            1.43444073e-03,
            -3.92109329e-03,
            -3.47832374e-03,
            -9.29717255e-04,
            -6.44648121e-03,
            -2.35420750e-03,
        ]
    )

    assert np.allclose(monopole_.xi_s, monopole, atol=1e-7)
    assert np.allclose(quadrupole_.xi_s, quadrupole, atol=1e-7)


def test_vgcf_xi_sigma_pi(load_mock_voids_for_statistics, load_xi_sigma_pi):

    voids = load_mock_voids_for_statistics
    xi = load_xi_sigma_pi

    vgcf = voids.void_galaxy_corr(profile_type="fixed_scale")

    out = vgcf.xi_sigma_pi(
        sigma_bins=50, pi_bins=50, sigma_range=[0, 100], pi_range=[0, 100]
    )

    matrix_values = 35  # My best mark improve this
    assert np.allclose(
        xi[:matrix_values, :matrix_values],
        out.xi[:matrix_values, :matrix_values],
    )
