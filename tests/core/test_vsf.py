#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================

"""Tests for the voidfindertk.core.vsf."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core import vsf

# =============================================================================
# TESTS
# =============================================================================

rng = np.random.default_rng(seed=50)



def test_simple_vsf(generic_void_builder):
    voids = generic_void_builder(rad=30)

    radius = rng.normal(loc=30, scale=15, size=(1000, 1))
    bins=20

    mids, counts = vsf.simple_vsf(
        radius=radius,
        boxsize=voids.box.size(),
        bins=bins
        )
    
    mids2, counts2 = vsf.simple_vsf(
        radius=radius,
        boxsize=voids.box.size(),
        bins=np.arange(5,50,1)
        )


    assert len(counts) == bins
    assert len(mids2) == len(np.arange(5,50,1)) -1
    assert np.all(10**mids > 0)
    assert np.all(np.where(counts!=None, counts, -1) <= -1)


