# #!/usr/bin/env python3
# # -*- coding: utf-8 -*-
# # Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
# #                            Paz Dante, Ruiz Andres, Correa Carlos
# # License: MIT
# # Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# # All rights reserved.

# # =============================================================================
# # DOCS
# # =============================================================================

# """utils.periodicity module tests."""

# # =============================================================================
# # IMPORTS
# # =============================================================================

# import grispy as gsp

# import numpy as np


# from voidfindertk.utils import periodicity


# def test_find_barycenter():
#     max_length = 1000
#     # Build cubic set of points
#     rng = np.random.default_rng(seed=42)
#     cloud = rng.uniform(0, max_length, size=(100000, 3))

#     # Build a grispy grid using the box
#     grid = gsp.GriSPy(cloud)
#     periodic = {
#         0: (0, max_length),
#         1: (0, max_length),
#         2: (0, max_length),
#     }
#     grid.set_periodicity(periodic, inplace=True)

#     # Generate centers
#     centers0 = np.array(
#         [
#             np.array([max_length - 1, max_length - 1, max_length - 1]),
#             np.array([max_length / 2, max_length / 2, max_length / 2]),
#             np.array([0, 0, 0]),
#         ]
#     )
#     random_centers = rng.uniform(0, max_length, size=(20, 3))
#     centers = np.concatenate((random_centers, centers0))

#     # Search bubble neighbors on centers
#     bubble_dist, bubble_ind = grid.bubble_neighbors(
#         centers, distance_upper_bound=50
#     )

#     barycenter = [
#         periodicity.find_barycenter(
#             arr=cloud[indx],
#             box_length=max_length,
#             ref=None,
#             weights=np.ones(len(cloud[indx])),
#         )
#         for indx in bubble_ind
#     ]
#     barycenter = np.array(barycenter)

#     # Ensure this cases, that can occur, are still correct, since either
#     # [0,0,0] and [999,999,999] are actually close and legit
#     mismatches = ~np.isclose(centers, barycenter, atol=10)
#     rows = np.where(mismatches)[0][0]
#     bar = periodicity.single_mic(
#         np.array(barycenter)[rows], box_length=max_length
#     )

#     bool_index = np.all(np.logical_not(mismatches))
#     np.testing.assert_allclose(
#         centers[bool_index], barycenter[bool_index], atol=10
#     )
#     assert np.allclose(centers[rows], bar, atol=10)

#     np.allclose(centers[bool_index], barycenter[bool_index], atol=10)
