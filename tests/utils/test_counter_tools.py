# #!/usr/bin/env python3
# # -*- coding: utf-8 -*-
# # Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
# #                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
# #                            Schachner
# # License: MIT
# # Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# # All rights reserved.

# # =============================================================================
# # DOCS
# # =============================================================================

# """Tests for voidfindertk.utils.counter_tools.py"""

# # =============================================================================
# # IMPORTS
# # =============================================================================

# import numpy as np

# from voidfindertk.utils import counter_tools, counters

# # =============================================================================
# # TESTS
# # =============================================================================


# def test_get_unitary_xyz(generic_void_builder):

#     rad = 30

#     voids = generic_void_builder(rad=rad)

#     counter_ = counters.GrispyBubbleCounter(
#         tracers=voids.box, centers=voids.centers
#     )
#     counts = counter_.get_counts(max_rad=30, min_image_conv=True, radial=True)
#     xyz_ = counter_tools.get_unitary_xyz(xyz=counts.xyz, dist=counts.dist)

#     norm = [np.linalg.norm(arr, axis=1) for arr in xyz_]

#     for n in norm:
#         assert np.allclose(n, 1.0, rtol=1e-4, atol=1e-6)
