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

"""Density profile test suite."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

from voidfindertk.core.voids.accessors import density_profile
from voidfindertk.utils import counters

# =============================================================================
# TESTS
# =============================================================================


def test_integrated_density_profile(load_mock_voids_for_statistics):
    voids = load_mock_voids_for_statistics
    vdp = voids.void_density_profile(profile_type="scaled_radius")
    out = vdp.cum_profile(bins=50,  range=[0,101])

    integrated_profile = np.array(
        [-0.78526233, -0.8590784 , -0.87573051, -0.88717884, -0.89370485,
       -0.88666623, -0.88582279, -0.88104497, -0.8751782 , -0.86981528,
       -0.86324792, -0.8574629 , -0.85148207, -0.84557904, -0.81437121,
       -0.75129015, -0.67429304, -0.59453628, -0.51965399, -0.45021116,
       -0.38804632, -0.33591245, -0.29148216, -0.25355202, -0.22210161,
       -0.19520715, -0.1719145 , -0.15213003, -0.1341123 , -0.11846109,
       -0.10505816, -0.09385918, -0.08418822, -0.07597757, -0.06819438,
       -0.06173718, -0.05600667, -0.05089075, -0.04664838, -0.0426055 ,
       -0.03910452, -0.03625244, -0.03368992, -0.03147344, -0.02932798,
       -0.02770677, -0.02619294, -0.02464666, -0.02355494, -0.02230817]
    )

    np.allclose(integrated_profile, np.mean(out.profile, axis=0))


def test_differential_density_profile(load_mock_voids_for_statistics):
    voids = load_mock_voids_for_statistics
    vdp = voids.void_density_profile(profile_type="scaled_radius")
    out = vdp.diff_profile(bins=50,  range=[0,101])

    diff_profile = np.array(
        [-7.85262325e-01, -8.69623555e-01, -8.82741928e-01, -8.95533023e-01,
       -9.00551815e-01, -8.76997788e-01, -8.84388280e-01, -8.71347991e-01,
       -8.61335868e-01, -8.55388835e-01, -8.43406930e-01, -8.38067780e-01,
       -8.29446090e-01, -8.21869799e-01, -6.78659193e-01, -4.56007819e-01,
       -2.88270770e-01, -1.68154383e-01, -9.44217442e-02, -3.27629830e-02,
        6.33805554e-03,  1.21854593e-02,  1.99686124e-02,  2.49609345e-02,
        1.93034636e-02,  2.01828107e-02,  2.23862482e-02,  1.94952655e-02,
        2.81876891e-02,  2.77348396e-02,  2.46010794e-02,  1.82096649e-02,
        1.58111826e-02,  1.16571194e-02,  1.74708195e-02,  1.14848718e-02,
        1.08841844e-02,  1.05306076e-02,  5.69857181e-03,  8.62712390e-03,
        6.42739287e-03,  1.79052568e-03,  1.34468094e-03, -4.31491971e-04,
        1.43444073e-03, -3.92109329e-03, -3.47832374e-03, -9.29717255e-04,
       -6.44648121e-03, -2.35420750e-03]
    )

    np.allclose(diff_profile, np.mean(out.profile, axis=0))