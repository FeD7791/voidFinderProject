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

"""Tests for voidfindertk.pylians._pylians_vf_postprocess."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.pylians import _pylians_vf_postprocess as postprocess

# =============================================================================
# TESTS
# =============================================================================


def test_load_radius(tmp_path):
    radius = np.array([30.5, 20.0, 10.25])
    np.savetxt(tmp_path / "r.txt", radius)
    out = postprocess.load_radius(tmp_path / "r.txt")
    assert out.ndim == 1
    np.testing.assert_allclose(out, radius)


def test_load_radius_single_value(tmp_path):
    np.savetxt(tmp_path / "r.txt", [7.0])
    out = postprocess.load_radius(tmp_path / "r.txt")
    assert out.shape == (1,)
    assert out[0] == 7.0


@pytest.mark.filterwarnings("ignore:loadtxt")
def test_load_radius_empty(tmp_path):
    (tmp_path / "r.txt").write_text("")
    out = postprocess.load_radius(tmp_path / "r.txt")
    assert out.shape == (0,)


def test_load_positions(tmp_path):
    rng = np.random.default_rng(0)
    xyz = rng.uniform(0, 100, (5, 3))
    np.savetxt(tmp_path / "p.txt", xyz)
    out = postprocess.load_positions(tmp_path / "p.txt")
    assert out.shape == (5, 3)
    np.testing.assert_allclose(out, xyz)


def test_load_positions_single_void(tmp_path):
    # np.savetxt of a single centre writes one line: still (1, 3)
    np.savetxt(tmp_path / "p.txt", [[1.0, 2.0, 3.0]])
    out = postprocess.load_positions(str(tmp_path / "p.txt"))
    assert out.shape == (1, 3)
    np.testing.assert_array_equal(out, [[1.0, 2.0, 3.0]])
