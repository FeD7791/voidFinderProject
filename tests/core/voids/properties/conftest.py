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

"""Shared fixtures for the void properties tests."""

# =============================================================================
# IMPORTS
# =============================================================================

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402

import numpy as np  # noqa: E402

import pytest  # noqa: E402


# =============================================================================
# HELPERS
# =============================================================================


def void_distances(void_radius, n_tracers=400, mean_dens=1.0):
    """Sorted tracer distances around an empty sphere of radius void_radius.

    Tracers are placed so that the cumulative count inside r is exactly
    ``mean_dens * 4/3 pi (r^3 - void_radius^3)``: empty inside the void and
    at mean density outside of it. Hence the integrated density contrast is
    ``delta(r) = -(void_radius / r)^3`` for ``r > void_radius``.
    """
    k = np.arange(1, n_tracers + 1)
    return (void_radius**3 + 3 * k / (4 * np.pi * mean_dens)) ** (1 / 3)


# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture
def make_void_distances():
    return void_distances


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")
