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


def test_density_profile(generic_void_builder):
    voids = generic_void_builder(rad=30)
    g_counter = counters.GrispyBubbleCounter(
        tracers=voids.box, centers=voids.centers
    )
    counts = g_counter.get_counts(
        max_rad=40, min_image_conv=False, radial=False
    )

    profile = density_profile.interface(
        counts=counts, box=voids.box, r_void=voids.extra_.radius
    )

    profile.cum_profile(bins=30)
    profile.diff_profile(bins=30)
    profile.stacked_profile(bins=30, n_batches=5)


def test_diff_profile(generic_void_builder):
    voids = generic_void_builder(rad=30)
    g_counter = counters.GrispyBubbleCounter(
        tracers=voids.box, centers=voids.centers
    )
    counts = g_counter.get_counts(
        max_rad=40, min_image_conv=False, radial=False
    )
    dist = counts.dist
    matrix, mids = density_profile._diff_profile(
        dist=dist, bins=30, r_void=voids.extra_.radius
    )
    assert np.allclose(mids, mids[0], rtol=0, atol=1e-1)
