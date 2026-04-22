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

"""Counts ABC - Wrapper test suite."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

from voidfindertk.core.voids.counters.counter_abc import CountsWrapper
from voidfindertk.core.voids.counters import counters

# =============================================================================
# TESTS
# =============================================================================

def test_count_wrapper(sparkling_voids):
    max_rad = 50
    nn_search_method_ = counters.select_counter(
            name="kdtree_point_bubble")
    counter = nn_search_method_(
        tracers=sparkling_voids.box, centers=sparkling_voids.centers)
    
    cw = counter.get_counts(
                max_rad=max_rad,
                min_image_conv=True,
                radial=True, # Always compute void centric xyz coordinates
                filter_unique=True,
                workers=8
            )
    
    n_voids = len(sparkling_voids.tracers)


    mu = cw.mu
    s = cw.s
    sigma = cw.sigma
    pi = cw.pi

    cw_rv = cw.to_rv_dist(radius=sparkling_voids.extra_.radius)

    rv_mu = cw_rv.mu
    rv_s = cw_rv.s
    rv_sigma = cw_rv.sigma
    rv_pi = cw_rv.pi

    #max_rad for rv_dist
    min_rad = sparkling_voids.extra_.radius.min()
    rv_max_rad = np.ceil(max_rad / min_rad)
    
    assert len(mu)==n_voids
    assert len(s)==n_voids
    assert len(sigma)==n_voids
    assert len(pi)==n_voids

    assert len(rv_mu)==n_voids
    assert len(rv_s)==n_voids
    assert len(rv_sigma)==n_voids
    assert len(rv_pi)==n_voids

    assert np.isclose(np.ceil(np.max(np.concatenate(sigma))), max_rad)
    assert np.isclose(np.ceil(np.max(np.concatenate(s))), max_rad)
    assert np.isclose(np.ceil(np.max(np.concatenate(pi))), max_rad)
    assert np.isclose(np.ceil(np.max(np.concatenate(mu))), 1)

    assert np.isclose(np.ceil(np.max(np.concatenate(rv_sigma))), rv_max_rad)
    assert np.isclose(np.ceil(np.max(np.concatenate(rv_s))), rv_max_rad)
    assert np.isclose(np.ceil(np.max(np.concatenate(rv_pi))), rv_max_rad)
    assert np.isclose(np.ceil(np.max(np.concatenate(rv_mu))), 1)

