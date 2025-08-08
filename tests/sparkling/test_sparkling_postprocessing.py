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

"""Test suite for sparkling._sparkling_postprocessing.py module."""

# =============================================================================
# IMPORTS
# =============================================================================
import os
import pathlib

import numpy as np

from voidfindertk.core import box
from voidfindertk.environments import Host
from voidfindertk.sparkling import _sparkling_postprocessing

# =============================================================================
# TESTS
# =============================================================================

FILE_PATH = pathlib.Path(
    os.path.abspath(__file__)
    ).parent.parent / "mock_data/sparkling"


# def test_build_profiles():
#     path = pathlib.Path("/home/fede/vftk_local/voidFinderProject/sparkling_workdir/BoxSparkling_20250807T125455_aoqyx9")
#     profiles = _sparkling_postprocessing.build_profiles(path=path, n_voids=1101)
#     import ipdb; ipdb.set_trace()



def test_find_tracers_in_voids():
    file_path = FILE_PATH / "voids.dat"
    df = _sparkling_postprocessing.read_output(path=file_path)
    box = _sparkling_postprocessing.read_sparkling_tracers(path=FILE_PATH / "tracers.dat")



    centers = df[['x','y','z']].to_numpy()
    radius = df.radius.to_numpy()


    out1, rho = _sparkling_postprocessing.find_tracers_in_voids(box=box, centers=centers, radius=radius)
    rho_ = rho/box.rho_med_
    rho_ = rho_-1

    # Check the delta integrated valu es are the same
    np.testing.assert_allclose(rho_, df.delta.to_numpy(), rtol=1e-5, atol=1e-8)

def test_read_sparkling_tracers():
    box = _sparkling_postprocessing.read_sparkling_tracers(path=FILE_PATH / "tracers.dat")
    assert len(box) == 429982

def test_read_output():
    file_path = FILE_PATH / "voids.dat"
    df = _sparkling_postprocessing.read_output(path=file_path)
    assert df.shape == (1101, 11)
