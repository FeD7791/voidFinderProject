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

"""Format Outputs Module Tests."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

from voidfindertk.utils.format_outputs import Namespace

# =============================================================================
# TESTS
# =============================================================================


def test_save_to_txt(tmp_path):
    rng = np.random.default_rng(0)
    out = Namespace(
        radius=np.linspace(0, 100, 30),
        stacked=rng.normal(size=30),
        single=rng.normal(size=(5, 30)),
    )
    path = tmp_path / "namespace.txt"

    # Only the 1D attributes (radius, stacked) are saved; single is 2D
    out.save_to_txt(filename=path, fmt="%.6f")
    arr = np.loadtxt(path, delimiter=",")
    assert arr.shape == (30, 2)
    assert np.allclose(arr[:, 0], out.radius)
    assert np.allclose(arr[:, 1], out.stacked, atol=1e-5)
