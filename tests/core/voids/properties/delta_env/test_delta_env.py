#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# LOG
# =============================================================================

# Last updated: 26-oct-2026 - status: stable

# =============================================================================
# DOCS
# =============================================================================

"""Delta environment property calculator test."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

from voidfindertk.datasets import sparkling_voids
from voidfindertk.core.voids.properties.delta_env import (
    DeltaEnvCalculator, DeltaEnv
    )
from voidfindertk.core.voids.accessors import BinArray

# =============================================================================
# TESTS
# =============================================================================


def test_delta_env_filter():
    denv = DeltaEnv(denv=np.random.uniform(-1, 1, size=1000))
    
    index = denv.filter_by_range(-0.2, 0.2)
    denv_ = denv.filter_by_index(index)

    assert denv_.denv.shape[0] < denv.denv.shape[0]



def test_delta_env():
    """Test the delta environment property calculator."""
    voids = sparkling_voids()
    idx = voids.filter_by(parameter=voids.extra_.radius, min_=10, max_=100)
    voids = voids.filter_by_index(idx)
    voids = voids.perform_nn_search(r_min=0, r_max=50, search_type="fixed_scale")

    vdp = voids.vdp()
    integrated = vdp.integrated(bins=np.linspace(0, 50, 100))

    denv_calculator = DeltaEnvCalculator(
        integrated_delta=integrated.single,
        dist= integrated.radius
    )

    denv = denv_calculator.entropy_pipeline(threshold_radius=voids.extra_.radius)

    assert isinstance(denv.extra.kmax, float)
    assert isinstance(denv.extra.entropymax, float)
    assert np.all(denv.extra.k_bins==np.arange(1, 2.5, 0.01))
    assert len(denv.extra.k_bins)==len(denv.extra.entropy)
    assert len(denv.extra.threshold_radius)==len(denv.denv)
    assert denv.denv.min() > -1
    assert denv.denv.max() < 1


def test_delta_env_distribution():
    voids = sparkling_voids()
    idx = voids.filter_by(parameter=voids.extra_.radius, min_=10, max_=100)
    voids = voids.filter_by_index(idx)
    voids = voids.perform_nn_search(r_min=0, r_max=50, search_type="fixed_scale")

    vdp = voids.vdp()
    integrated = vdp.integrated(bins=np.linspace(0, 50, 100))

    denv_calculator = DeltaEnvCalculator(
        integrated_delta=integrated.single,
        dist= integrated.radius
    )

    denv = denv_calculator.entropy_pipeline(threshold_radius=voids.extra_.radius)

    dist = denv.distribution(
        bins=BinArray(np.linspace(-1, 1, 50)),
        catalogue_volume=voids.box.size**3
        )



