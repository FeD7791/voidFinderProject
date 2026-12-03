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

"""Tests for voidfindertk.core.voids.counters.coordinates."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.voids.counters import coordinates, mapping_abc

# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture
def xyz():
    rng = np.random.default_rng(10)
    return [rng.normal(size=(n, 3)) for n in (5, 8, 3)]


# =============================================================================
# MuS
# =============================================================================


def test_mus_known_values():
    xyz = [np.array([[0.0, 0.0, 2.0], [3.0, 0.0, -4.0], [1.0, 1.0, 0.0]])]
    mus = coordinates.MuS(xyz=xyz)
    np.testing.assert_allclose(mus.s[0], [2.0, 5.0, np.sqrt(2.0)])
    np.testing.assert_allclose(mus.mu[0], [1.0, -0.8, 0.0])
    assert repr(mus) == "<MuS>"
    assert isinstance(mus, mapping_abc.Mapping)


def test_mus_random(xyz):
    mus = coordinates.MuS(xyz=xyz)
    assert len(mus.mu) == len(mus.s) == 3
    for mu, s, x in zip(mus.mu, mus.s, xyz):
        assert mu.shape == s.shape == (len(x),)
        np.testing.assert_allclose(s, np.linalg.norm(x, axis=1))
        assert np.all(np.abs(mu) <= 1.0)


def test_dot_product(xyz):
    # mu is the dot product of the unit separation vector with the z axis
    mus = coordinates.MuS(xyz=xyz)
    z_axis = np.array([0.0, 0.0, 1.0])
    for mu, x in zip(mus.mu, xyz):
        unit = x / np.linalg.norm(x, axis=1)[:, None]
        expected = np.einsum("ij,ij->i", unit, np.tile(z_axis, (len(x), 1)))
        np.testing.assert_allclose(mu, expected)


# =============================================================================
# SurveyMuS
# =============================================================================


def test_survey_mus_per_void_los(xyz):
    los = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    smus = coordinates.SurveyMuS(xyz=xyz, los=los)
    np.testing.assert_allclose(smus.mu[0], coordinates.MuS(xyz=xyz).mu[0])
    np.testing.assert_allclose(
        smus.mu[1], xyz[1][:, 0] / np.linalg.norm(xyz[1], axis=1)
    )
    np.testing.assert_allclose(smus._pi[2], xyz[2][:, 1])
    assert repr(smus) == "<MuS>"


def test_survey_mus_single_los_is_broadcast(xyz):
    los = np.array([[0.0, 0.0, 1.0]])
    smus = coordinates.SurveyMuS(xyz=xyz, los=los)
    assert len(smus._los) == len(xyz)
    for mu_s, mu in zip(smus.mu, coordinates.MuS(xyz=xyz).mu):
        np.testing.assert_allclose(mu_s, mu)


def test_survey_mus_list_los(xyz):
    los = [np.array([1.0, 0.0, 0.0])] * 3
    smus = coordinates.SurveyMuS(xyz=xyz, los=los)
    for mu, x in zip(smus.mu, xyz):
        np.testing.assert_allclose(mu, x[:, 0] / np.linalg.norm(x, axis=1))


def test_survey_mus_bad_los(xyz):
    with pytest.raises(ValueError, match="'los' parameter"):
        coordinates.SurveyMuS(xyz=xyz, los=np.ones((3, 2)))


# =============================================================================
# SigmaPi
# =============================================================================


def test_sigma_pi_known_values():
    xyz = [np.array([[3.0, 4.0, -2.0], [0.0, 0.0, 5.0]]), np.ones((1, 3))]
    sp = coordinates.SigmaPi(xyz=xyz)
    np.testing.assert_allclose(sp.sigma[0], [5.0, 0.0])
    np.testing.assert_allclose(sp.pi[0], [2.0, 5.0])
    np.testing.assert_allclose(sp.sigma[1], [np.sqrt(2.0)])
    np.testing.assert_allclose(sp.pi[1], [1.0])
    assert repr(sp) == "<SigmaPi>"


def test_sigma_pi_consistent_with_mus(xyz):
    sp = coordinates.SigmaPi(xyz=xyz)
    mus = coordinates.MuS(xyz=xyz)
    for sigma, pi, s, mu in zip(sp.sigma, sp.pi, mus.s, mus.mu):
        np.testing.assert_allclose(sigma**2 + pi**2, s**2)
        np.testing.assert_allclose(pi, np.abs(mu) * s)
