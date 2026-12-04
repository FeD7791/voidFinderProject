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

import numpy as np

import pytest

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
    ],
)
def test_counters(counters, search_type, sparkling_box_voids):
    voids = sparkling_box_voids
    radius = np.asarray(voids.properties_.radius)
    voids = voids.filter_by_index(index=(radius >= 7) & (radius <= 50))

    r_max = {"fixed_scale": 20, "scaled_radius": 1}[search_type]

    if counters == "kdtree_tree_bubble" and search_type == "scaled_radius":
        with pytest.raises(ValueError, match="kdtree_tree_bubble"):
            voids.nn_search(
                r_min=0,
                r_max=r_max,
                search_type=search_type,
                nn_search_method=counters,
            )
        return

    # The search is deterministic: two runs give the same counts
    counts = voids.nn_search(
        r_min=0,
        r_max=r_max,
        search_type=search_type,
        nn_search_method=counters,
    )
    counts_ = voids.nn_search(
        r_min=0,
        r_max=r_max,
        search_type=search_type,
        nn_search_method=counters,
    )

    assert len(counts.index) == len(voids)
    for n in range(len(counts.index)):
        assert np.all(counts.index[n] == counts_.index[n])
        assert np.allclose(counts.dist[n], counts_.dist[n])
        assert np.all(counts.xyz[n] == counts_.xyz[n])
