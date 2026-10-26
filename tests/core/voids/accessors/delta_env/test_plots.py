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

"""Delta environment property plots test."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import matplotlib.pyplot as plt

from voidfindertk.datasets import sparkling_voids
from voidfindertk.core.voids.accessors.delta_env import DeltaEnvCalculator
from voidfindertk.core.voids.accessors import BinArray

# =============================================================================
# TESTS
# =============================================================================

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

    ax1 = denv.plot.entropy()
    ax2 = denv.plot.normalized_delta_profiles()
    
    assert np.all(ax1.lines[0].get_xdata()==denv.extra.k_bins)
    assert np.all(ax1.lines[0].get_ydata()==denv.extra.entropy)

    for i, line in enumerate(ax2.lines):
        radius = denv.extra.dist / denv.extra.threshold_radius[i]
        assert np.all(line.get_xdata()==radius)
        assert np.all(line.get_ydata()==denv.extra.norm_profiles[i](radius))


def test_plot_distribution():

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

    denv.plot.distribution(
        bins=BinArray(np.linspace(-1, 1, 50)),
        catalogue_volume=voids.box.size**3
    )

