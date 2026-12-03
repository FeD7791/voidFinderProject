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

"""Tests for voidfindertk.core.voids.properties.denv.distribution."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.binning import BinArray
from voidfindertk.core.voids.properties.denv import distribution
from voidfindertk.core.voids.properties.denv.denv import DeltaEnv
from voidfindertk.utils.format_outputs import Namespace

# =============================================================================
# HELPERS
# =============================================================================

VOLUME = 1000.0


def expected_vef(counts, edges, volume):
    counts = np.asarray(counts, dtype=float)
    value = counts / (volume * np.diff(edges))
    err = value / np.sqrt(counts)
    return (
        value,
        np.log10(value + err) - np.log10(value),
        (np.log10(value) - np.log10(value - err)),
    )


# =============================================================================
# _vef
# =============================================================================


def test_vef_from_counts_matches_formula():
    counts = np.array([4, 9, 16])
    edges = np.array([-1.0, -0.5, 0.0, 1.0])
    out = distribution._vef(counts, VOLUME, edges)
    value, pos, neg = expected_vef(counts, edges, VOLUME)
    assert isinstance(out, Namespace)
    np.testing.assert_allclose(out.vef, np.log10(value))
    np.testing.assert_allclose(out.err_pos, pos)
    np.testing.assert_allclose(out.err_neg, neg)
    np.testing.assert_allclose(out.bins, [-0.75, -0.25, 0.5])
    np.testing.assert_array_equal(out.counts, counts)
    np.testing.assert_array_equal(out.edges, edges)
    assert out.mask.all()


def test_vef_drops_empty_and_single_count_bins():
    counts = np.array([0, 1, 5, 3])
    edges = np.linspace(0.0, 4.0, 5)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = distribution._vef(counts, VOLUME, BinArray(edges))
    # 0 -> vef = 0, 1 -> err_neg = inf
    np.testing.assert_array_equal(out.mask, [False, False, True, True])
    np.testing.assert_array_equal(out.counts, [5, 3])
    np.testing.assert_allclose(out.bins, [2.5, 3.5])
    assert out.vef.shape == out.err_pos.shape == out.err_neg.shape == (2,)
    assert len(out.edges) == 5


# =============================================================================
# vef
# =============================================================================


def test_vef_histograms_denv():
    rng = np.random.default_rng(11)
    denv = rng.uniform(-1.0, 1.0, size=500)
    bins = np.linspace(-1.0, 1.0, 6)
    out = distribution.vef(denv, bins, VOLUME)
    counts, _ = np.histogram(denv, bins=bins)
    np.testing.assert_array_equal(out.counts, counts)
    value, _, _ = expected_vef(counts, bins, VOLUME)
    np.testing.assert_allclose(out.vef, np.log10(value))


def test_vef_accepts_the_property_and_any_iterable():
    denv = DeltaEnv(denv=[-0.8, -0.7, -0.75, 0.1, 0.2, 0.15])
    a = distribution.vef(denv, (-1.0, 0.0, 1.0), 2)
    b = distribution.vef(np.asarray(denv), BinArray([-1.0, 0.0, 1.0]), 2.0)
    np.testing.assert_array_equal(a.vef, b.vef)
    np.testing.assert_array_equal(a.counts, [3, 3])


def test_vef_scales_with_volume():
    denv = np.repeat([-0.5, 0.5], 10)
    a = distribution.vef(denv, [-1, 0, 1], 1.0)
    b = distribution.vef(denv, [-1, 0, 1], 10.0)
    np.testing.assert_allclose(a.vef - b.vef, 1.0)


@pytest.mark.parametrize(
    "volume, error", [(0.0, ValueError), (-1, ValueError), ("v", TypeError)]
)
def test_vef_validates_volume(volume, error):
    with pytest.raises(error):
        distribution.vef([0.1, 0.2], [0.0, 1.0], volume)


def test_vef_needs_two_edges():
    with pytest.raises(Exception):
        distribution.vef([0.1], [0.0], VOLUME)
