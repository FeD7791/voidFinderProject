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
from voidfindertk.sparkling import _sparkling_postprocessing, BoxSparkling

# =============================================================================
# TESTS
# =============================================================================

FILE_PATH = pathlib.Path(
    os.path.abspath(__file__)
    ).parent.parent / "mock_data/sparkling"






def test_build_from_existing_files():

    host = Host(prefix="/home/fede/vftk_local/Sparkling/build")

    model = BoxSparkling(
    workdir=pathlib.Path(FILE_PATH),
    run_work_dir=".",
    omp_cores = 2,
    boxsize=None,
    deltathreshold=-0.8,
    maxradiussearch=40.0,
    env=host
    )
    voids = model.build_from_existing_files()
    assert len(voids.tracers) == 1101
    assert len(voids.centers) == 1101

