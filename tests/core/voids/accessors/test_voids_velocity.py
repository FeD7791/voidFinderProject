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

"""Voids velocity module test suite."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

from voidfindertk.core.voids.accessors import void_velocity

# =============================================================================
# TESTS
# =============================================================================

def test_void_velocity(sparkling_voids):

    counts = sparkling_voids.perform_nn_search(
        max_rad=50,
        search_type="fixed_scale",
        nn_search_method="kdtree_point_bubble", workers=8)
    sparkling_voids = sparkling_voids.copy(counts_=counts)

    velocities = void_velocity.VoidVelocity(
        box=sparkling_voids.box,
        counts=sparkling_voids.counts_,
        radius=sparkling_voids.extra_.radius
    )


    out = velocities.pipeline([2,3])
    n_tracers_per_void = list(map(len, counts.index))

    assert len(out.obs_v_xyz)==len(counts)
    assert len(out.vf_v_xyz)==len(counts)
    assert len(out.obs_rad_v)==len(counts)
    assert len(out.vf_rad_v)==len(counts)
    assert np.all(n_tracers_per_void==velocities._n_tracers_voids)

    for arr in [
        out.obs_v_xyz,
        out.vf_v_xyz,
        out.obs_rad_v,
        out.vf_rad_v,
    ]:
        assert list(map(len, arr))==n_tracers_per_void
