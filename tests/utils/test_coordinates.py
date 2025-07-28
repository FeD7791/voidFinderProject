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

"""Tests for voidfindertk.utils.coordinates module."""

# =============================================================================
# IMPORTS
# =============================================================================

from voidfindertk.utils import coordinates, counters

# =============================================================================
# TESTS
# =============================================================================

def test_dot_product(generic_void_builder):

    voids = generic_void_builder(rad=30.)
    # counter_ = counters.GrispyBubbleCounter(
    #     tracers=voids.box,
    #     centers=voids.centers
    # )
    # counts = counter_.get_counts(max_rad=30, min_image_conv=True, radial=True)
    
    dot_product = coordinates.dot_product(arr1=voids.centers, arr2=voids.centers)
    import ipdb; ipdb.set_trace()