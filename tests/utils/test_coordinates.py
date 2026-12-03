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

import numpy as np

from voidfindertk.core.voids.counters import coordinates

# =============================================================================
# TESTS
# =============================================================================


def test_dot_product(generic_void_builder):

    voids = generic_void_builder(rad=30.0)

    dot_product = coordinates.single_2d_dot_product(
        arr1=voids.centers, arr2=voids.centers
    )

    dot_product_ = np.array(
        [np.sum(a * b) for a, b in zip(voids.centers, voids.centers)]
    )
    assert np.allclose(dot_product, dot_product_)