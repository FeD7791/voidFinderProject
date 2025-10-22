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
import tempfile

import pytest

import numpy as np

from voidfindertk.datasets import spherical_cloud
from voidfindertk.io import load_from_pickle
from voidfindertk.sparkling import BoxSparkling

# =============================================================================
# GLOBAL VARIABLES
# =============================================================================

MOCK_DATA_PATH = (
    pathlib.Path(os.path.abspath(__file__)).parent.parent
    / "mock_data"
)

# =============================================================================
# UTILS
# =============================================================================

def _calculate_delta(tracers, radius):
    volumes = 4 / 3 * np.pi * radius**3
    n_tracers_per_void = np.array(list(map(len, tracers)))
    return n_tracers_per_void / volumes

# =============================================================================
# TESTS
# =============================================================================

@pytest.mark.parametrize("writeprofiles", [0, 1])
def test_sparkling_search(build_box_with_eq_voids, writeprofiles):
    cloud = spherical_cloud.build_cloud(n_points=100**3)
    box, threshold, centers, cloud_with_voids = build_box_with_eq_voids(
        cloud=cloud,
        delta=-0.8,
        )

    with tempfile.TemporaryDirectory() as temp_dir:
        model = BoxSparkling(
        workdir=temp_dir,
        run_work_dir="sparkling",
        omp_cores=4,
        boxsize=box.size(),
        deltathreshold=-0.8,
        maxradiussearch=150.0,
        writeprofiles=writeprofiles
    )

        voids = model.find(box=box)
        assert voids.box == box
        assert np.allclose(
            voids.box.xyz_,
            cloud_with_voids,
            rtol=1e-5,
            atol=1e-8
            )




def test_sparkling_void_properties():

    voids = load_from_pickle(
        filename=MOCK_DATA_PATH / "sparkling" / "BoxSparkling.pkl"
        )

    delta = _calculate_delta(
        tracers=voids.tracers, radius=voids.extra_.radius
        ) / voids.box.mean_density_ - 1
    
    delta_ =  voids.extra_.properties.delta

    np.testing.assert_allclose(delta, delta_, rtol=1e-5, atol=1e-8)



def test_build_from_existing_files():

    model = BoxSparkling(
        workdir=pathlib.Path(MOCK_DATA_PATH),
        run_work_dir="sparkling",
        omp_cores=2,
        boxsize=None,
        deltathreshold=-0.8,
        maxradiussearch=40.0,
        writeprofiles=0
    )
    voids = model.build_from_existing_files()
    assert len(voids.tracers) == 650
    assert len(voids.centers) == 650
