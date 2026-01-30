#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# IMPORTS
# =============================================================================

import pytest

import numpy as np

# =============================================================================
# TESTS
# =============================================================================

@pytest.mark.parametrize(
    "counters, search_type",
    [
        ("grispy_bubble", "scaled_radius"),
        ("grispy_bubble", "fixed_scale"),
        ("kdtree_point_bubble", "scaled_radius"),
        ("kdtree_point_bubble", "fixed_scale"),
        ("kdtree_tree_bubble", "scaled_radius"),
        ("kdtree_tree_bubble", "fixed_scale"),
    ])
def test_counters(counters, search_type, sparkling_voids):
    voids = sparkling_voids
    idx = voids.filter_by(parameter="radius", min_=7, max_=50)
    voids = voids.filter_by_index(index=idx)

    max_rad_ = {"fixed_scale":20, "scaled_radius":1}

    # We do this since pytest raises asks for specific line of code that will
    # raise the error, and we have many combinations that will not raise it.
    try:
        counts = voids.perform_nn_search(
            max_rad=max_rad_[search_type],
            search_type=search_type,
            nn_search_method=counters
            )
        counts_ = voids.perform_nn_search(
            max_rad=max_rad_[search_type],
            search_type=search_type,
            nn_search_method=counters
            )
        idx = []
        dist = []
        xyz = []
        for n in range(len(counts.index)):


            idx.append(np.all(counts.index[n] == counts_.index[n]))
            dist.append(np.allclose(counts.dist[n] , counts_.dist[n]))
            xyz.append(np.all(counts.xyz[n] == counts_.xyz[n]))

        assert np.all(dist)
        assert np.all(idx)
        assert np.all(xyz)

    except ValueError as err:
        assert "'kdtree_tree_bubble' not available with search_type: \
                'scaled radius' use 'kdtree_point_bubble' or 'grispy_bubble'\
                instead" in str(err)


