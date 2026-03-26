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

"""Test suite for the void stacking module."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

from voidfindertk.core.voids.accessors import void_stacking

# =============================================================================
# TESTS
# =============================================================================


def test_2d_stacking():
    matrix_a = [
        [[], [3, 5], [1], [], []],
        [[4], [5], [610, 98], [], []],
        [[], [999], [], [87], []]
        ]
    
    matrix_b = matrix_a

    matrix_c = [
        [[34], [67], [1], [554], [64]],
        [[4], [5], [610, 98], [], [674]],
        [[], [999], [46], [87], []]
        ]
    
    result_stacking_a_b = matrix_a

    result_stacking_a_c = [
        [[34], [67, 3, 5], [1], [554], [64]],
        [[4], [5], [610, 98], [], [674]],
        [[], [999], [46], [87], []]
        ]
    
    result_ab = void_stacking.stack_index_matrices(matrix_a, matrix_b)
    result_ac = void_stacking.stack_index_matrices(matrix_a, matrix_c)

    assert result_stacking_a_b==result_ab
    assert result_ac==result_stacking_a_c


def test_2d_index_matrix():

    # This is for a single void
    index_a = [[1, 3, 5] , [4, 5, 610, 98], [87, 999, 23]]
    index_b = [[4,10], [3,5,999], [1,610,98], [87], []]

    out = void_stacking._build_2d_matrix_from_indexes(
        index_a=index_a, index_b=index_b
    )

    result = [
        [[], [3, 5], [1], [], []],
        [[4], [5], [610, 98], [], []],
        [[], [999], [], [87], []]
        ]
    assert out==result



def test_stack_tracers_by_radial_bin_index_axis0():

    index_matrix = [
        [[1, 3, 5] , [4, 5, 610, 98], [87, 999, 23]],
        [[34, 54], [], [32]],
        [[555], [666, 777, 888] , []]
    ]

    result = void_stacking.stack_tracers_by_radial_bin_index_axis0(
        index_matrix=index_matrix
    )

    index_matrix_result = [
        [1, 3, 5, 34, 54, 555],
        [4, 5, 610, 98, 666, 777, 888],
        [87, 999, 23, 32]
    ]

    assert result == index_matrix_result


def test_stack_tracers_by_radial_bin_index_cumsum_axis1():

    index_matrix = [
        [[1, 3, 5] , [4, 5, 610, 98], [87, 999, 23]],
        [[34, 54], [], [32]],
        [[555], [666, 777, 888] , []]
    ]

    result = void_stacking.cumulative_radial_bin_index_matrix_axis1(
        index_matrix=index_matrix
    )

    index_matrix_result = [
        [[1,3,5], [1,3,5,4, 5, 610, 98], [1,3,5,4, 5, 610, 98, 87, 999, 23]],
        [[34, 54], [34, 54], [34, 54,32]],
        [[555], [555, 666, 777, 888], [555, 666, 777, 888]]
    ]

    assert result == index_matrix_result


def test_get_indexes_from_distance_binning():
    dist = [
        np.array([0.2, 0.5, 1.0, 1.1, 1.5, 2.2, 3.0, 56, 78]),
        np.array([191, 123, 23, 356])
    ]
    bins = np.array([0, 1, 2, 3, 4, 5])

    # We do not include the overflow bins, so no indexes of 56 and 78 values
    result = [
        [0, 1], [2, 3, 4], [5], [6], []
    ]

    result_2 = [
        result, [[], [], [], [], []]
    ]

    index = void_stacking._get_index_from_property(
        prop=dist[0], bins=bins, sum_idx=0
    )

    index_2 = void_stacking.get_indexes_from_distance_binning(
        bins=bins, dist=dist
    )

    assert result == index
    assert result_2 == index_2


def test_count_elements():
    row = [
        [0, 1], [2, 3, 4], [5], [6], []
    ]
    matrix = [
        row, row , row
    ]
    matrix_counts = void_stacking.count_elements(index_matrix=matrix)

    result_matrix_counts = [
        [2, 3, 1, 1, 0], [2, 3, 1, 1, 0], [2, 3, 1, 1, 0]
    ]

    assert matrix_counts == result_matrix_counts


def test_compute_property():

    dist = [
        np.array([0.2, 0.5, 1.0, 1.1, 1.5, 2.2, 3.0, 56, 78]),
        np.array([191, 123, 23, 356])
    ]

    bins = np.array([0, 1, 2, 3, 4, 5])
    properties = np.array(
        [
            [1,1,1], [2,2,2], [3,3,3], [4,4,4], [5,5,5], [0,0,0],
            [1,2,3], [6,6,6], [4,3,2]
        ]
    )

    index = void_stacking._get_index_from_dist(
        dist=dist[0], bins=bins, sum_idx=0
    )

    # [0, 1], [2, 3, 4], [5], [6], []

    result = [
        [3,3,3], [12,12,12], [0,0,0], [1,2,3], [0 , 0 ,0] # no empty array in np
    ]
    arr_out = void_stacking.compute_property(
        property_arr=properties, index_row=index, operation=np.sum, axis=0
    )
    assert np.all([np.all(res==arr) for res, arr in zip(result, arr_out)])