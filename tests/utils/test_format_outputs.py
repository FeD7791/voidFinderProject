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

import pathlib
import tempfile

import numpy as np

# =============================================================================
# TESTS
# =============================================================================


def test_save_to_txt(generic_void_builder):
    voids = generic_void_builder(rad=30)
    vdp = voids.void_density_profile(profile_type="fixed_scale")
    out = vdp.stacked_profile(bins=30, n_batches=10, range=[0, 100])
    with tempfile.TemporaryDirectory() as tempdir:
        path = pathlib.Path(tempdir)

        out.save_to_txt(filename=path / "namespace.txt", fmt="%.6f")
        arr = np.loadtxt(path / "namespace.txt", delimiter=",")
        assert np.allclose(arr[:, 0], out.radius)
        assert np.allclose(arr[:, 1], out.profile, atol=1e-1)
        assert np.allclose(arr[:, 2], out.std, atol=1e-1)
