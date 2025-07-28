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

"""Module for testing voidfindertk.utils.counters.py. """

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.utils import counters


# =============================================================================
# TESTS
# =============================================================================

@pytest.mark.parametrize('min_image_conv', [True, False])
@pytest.mark.parametrize('radial', [True, False])
def test_counters(generic_void_builder, min_image_conv, radial):

    rad = 30

    voids = generic_void_builder(rad=rad)

    counter_ = counters.GrispyBubbleCounter(
        tracers=voids.box,
        centers=voids.centers
    )
    
    tracers_ = counter_.get_counts(
        max_rad=rad, min_image_conv=min_image_conv, radial=radial
        )
    

    assert len(tracers_.xyz) == 25
    assert len(tracers_.dist) == 25
    assert len(tracers_.index) == 25

# TODO : Perform a more robust test asuring counts are performed correctly.

