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

import numpy as np

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.datasets import spherical_cloud
from voidfindertk.environments import Apptainer, FileImages
from voidfindertk.io import load_from_pickle
from voidfindertk.svf_popcorn import SVFPopCorn

# =============================================================================
# GLOBAL VARIABLES
# =============================================================================

MOCK_DATA_PATH = (
    pathlib.Path(os.path.abspath(__file__)).parent.parent / "mock_data"
)

# =============================================================================
# TESTS
# =============================================================================


def test_svf_popcorn_initialization(generic_void_builder):
    voids = generic_void_builder(rad=30)
    with tempfile.TemporaryDirectory() as tempdir:
        svf = SVFPopCorn(boxsize=voids.box.size, workdir=tempdir, densth=-0.8)
        shutil.rmtree(svf._run_work_dir)
        shutil.rmtree(svf._workdir)
    assert svf._run_work_dir.parent == svf._workdir


def test_svf_popcorn_run(dataset_box):
    box = dataset_box("cosmicv")
    with tempfile.TemporaryDirectory() as tempdir:
        svf = SVFPopCorn(
            boxsize=box.size,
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
        workdir=MOCK_DATA_PATH,
        run_work_dir="svf_apptainer_files",
    )
    voids = model.build_from_existing_files()
    voids_ = load_from_pickle(
        MOCK_DATA_PATH / "svf_apptainer_files" / "svf.pkl"
    )
    # voids.to_pickle(filename=MOCK_DATA_PATH / "svf_apptainer_files" / "svf.pkl")  # noqa: E501
    voids_2 = model.build_from_existing_files(
        params={"box": voids_.box}, to_pickle=False
    )

    assert voids.box == voids_.box
    assert voids_2.box == voids_.box


def _single_void_box():
    """Box of size 200 with an empty sphere of radius 25 at its centre."""
    rng = np.random.default_rng(0)
    xyz = rng.uniform(0, 200, (100_000, 3))
    centre = np.array([100.0, 100.0, 100.0])
    xyz = xyz[np.linalg.norm(xyz - centre, axis=1) > 25]
    box = Box(
        size=200.0,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )
    return box, centre


@pytest.mark.skipif(
    shutil.which("apptainer") is None, reason="Apptainer not available"
)
def test_svf_popcorn_apptainer(tmp_path):
    box, centre = _single_void_box()
    model = SVFPopCorn(
        workdir=tmp_path, densth=-0.9, minradius=5, maxradius=50
    )
    assert isinstance(model.env, Apptainer)
    assert model.env.image is FileImages.popcorn_001

    voids = model.find(box=box)

    biggest = np.argmax(voids.extra_["radius"])
    np.testing.assert_allclose(voids.centers_[biggest], centre, atol=5)
    np.testing.assert_allclose(voids.extra_["radius"][biggest], 25, atol=5)


# Fails with popcorn v0.0.1 (vftk-popcorn-void-finder): pvf.svf returns
# spherical voids with a radius above MaxRadius. Reported to the author,
# skipped until a popcorn version that fixes it.
@pytest.mark.skip(
    reason="popcorn v0.0.1: pvf.svf returns radius above maxradius"
)
def test_svf_popcorn_radius_below_maxradius(tmp_path):
    """Spherical voids should not have a radius above maxradius.

    Same tracers and parameters of mock_data/svf_apptainer_files: 200
    tracers in a box of size 100, densth=-0.8, minradius=15, maxradius=20.
    """
    xyz = np.loadtxt(
        MOCK_DATA_PATH / "svf_apptainer_files" / "trsfile.dat",
        usecols=[1, 2, 3],
    )
    box = Box(
        size=100.0,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )
    maxradius = 20

    model = SVFPopCorn(
        workdir=tmp_path, densth=-0.8, minradius=15, maxradius=maxradius
    )
    voids = model.find(box=box)

    radius = voids.extra_["radius"]
    assert len(radius) > 0
    assert np.all(
        radius <= maxradius
    ), f"radius above maxradius={maxradius}: {radius[radius > maxradius]}"


# =============================================================================
# OUTPUT TYPE
# =============================================================================


def _empty_sphere_box():
    """200 Mpc box with an empty sphere of radius 25 at the centre."""
    import numpy as np

    from voidfindertk.core.catalogue import Box

    rng = np.random.default_rng(0)
    xyz = rng.uniform(0, 200, (30_000, 3))
    xyz = xyz[np.linalg.norm(xyz - 100.0, axis=1) > 25]
    return Box(
        size=200.0,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )


def test_find_returns_voids_single(tmp_path):
    """The search returns a VoidsSingle, the toolkit voids class."""
    import shutil

    import pytest

    from voidfindertk.core.voids.periodic import VoidsSingle
    from voidfindertk.environments import FileImages
    from voidfindertk.svf_popcorn import SVFPopCorn

    if shutil.which("apptainer") is None:
        pytest.skip("Apptainer not available")
    if not FileImages.popcorn_001.filepath.is_file():
        pytest.skip("popcorn_001 image not available")

    voids = SVFPopCorn(workdir=tmp_path).find(_empty_sphere_box())

    assert isinstance(voids, VoidsSingle)
    assert len(voids) > 0
    assert len(voids.properties_.tracers.tracers) == len(voids)
