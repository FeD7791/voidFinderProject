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

"""Test for voidfindertk.svf_popcorn.SVFPopCorn."""

# =============================================================================
# IMPORTS
# =============================================================================
import os
import pathlib
import shutil
import tempfile
from unittest import mock


import pytest


from voidfindertk.datasets import spherical_cloud
from voidfindertk.io import load_from_pickle
from voidfindertk.svf_popcorn import SVFPopCorn

# =============================================================================
# GLOBAL VARIABLES
# =============================================================================

MOCK_DATA_PATH = (
    pathlib.Path(os.path.abspath(__file__)).parent.parent
    / "mock_data"
)

# =============================================================================
# TESTS
# =============================================================================


def test_svf_popcorn_initialization(generic_void_builder):
    voids = generic_void_builder(rad=30)
    with tempfile.TemporaryDirectory() as tempdir:
        svf = SVFPopCorn(
            boxsize=voids.box.size(), workdir=tempdir, densth=-0.8
        )
        shutil.rmtree(svf._run_work_dir)
        shutil.rmtree(svf._workdir)
    assert svf._run_work_dir.parent == svf._workdir


def test_svf_popcorn_run(dataset_box):
    box = dataset_box("cosmicv")
    with tempfile.TemporaryDirectory() as tempdir:
        svf = SVFPopCorn(
            boxsize=box.size(),
            workdir=tempdir,
            densth=-0.8,
            minradius=1,
            maxradius=5,
            omp_threads=4,
            num_procs=4,
        )
        svf.find(box=box)


@pytest.mark.skip(reason="Requires POPCORN Installed")
@pytest.mark.parametrize("cores", [8])
def test_svf_popcorn_working_example(cores, build_box_with_eq_voids):
    """
    Tests svfpopcorn works with a real run
    """
    delta = -0.9
    cloud = spherical_cloud.build_cloud(lmin=0, lmax=1000)
    box, threshold, centers, cloud_with_voids = build_box_with_eq_voids(
        cloud=cloud, delta=delta, rad=30
    )
    model = SVFPopCorn(
        workdir_clean=True,
        boxsize=1000,
        densth=delta,
        minradius=5,
        maxradius=100,
        cores=cores,
    )

    model.find(box=box)


def test_build_from_existing_files():
    model = SVFPopCorn(
        workdir= MOCK_DATA_PATH,
        run_work_dir= "svf_apptainer_files",
    )
    voids = model.build_from_existing_files()
    voids_ = load_from_pickle(MOCK_DATA_PATH / "svf_apptainer_files" / "svf.pkl")
    # voids.to_pickle(filename=MOCK_DATA_PATH / "svf_apptainer_files" / "svf.pkl")
    voids_2 = model.build_from_existing_files(
        params={"box":voids_.box}, to_pickle=False
        )

    assert voids.box == voids_.box
    assert voids_2.box == voids_.box

