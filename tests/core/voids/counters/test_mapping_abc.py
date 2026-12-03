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

"""Tests for voidfindertk.core.voids.counters.mapping_abc."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.voids.counters import mapping_abc

# =============================================================================
# TESTS
# =============================================================================


def test_mapping_is_abstract():
    with pytest.raises(TypeError):
        mapping_abc.Mapping(xyz=[])


def test_mapping_requires_both_mappings():
    class OnlyAlpha(mapping_abc.Mapping):
        def _alpha_mapping(self):
            return 1

    with pytest.raises(TypeError):
        OnlyAlpha(xyz=[])


def test_mapping_concrete_subclass():
    class Norms(mapping_abc.Mapping):
        def _alpha_mapping(self):
            return [np.linalg.norm(x, axis=1) for x in self._xyz]

        def _beta_mapping(self):
            return [x[:, 0] for x in self._xyz]

    xyz = [np.array([[3.0, 4.0, 0.0]]), np.array([[1.0, 0.0, 0.0]])]
    m = Norms(xyz=xyz)
    assert m._xyz is xyz
    np.testing.assert_allclose(m._alpha_mapping()[0], [5.0])
    np.testing.assert_allclose(m._beta_mapping()[1], [1.0])
    with pytest.raises(TypeError):
        Norms()
