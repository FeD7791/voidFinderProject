#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

"""Test suite for the VERSUS void finder."""

import json
import shutil

import numpy as np

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.environments import Apptainer, FileImages, Host
from voidfindertk.versus import VersusVoidFinder
from voidfindertk.versus import _postprocess as postprocess


apptainer = pytest.mark.skipif(
    shutil.which("apptainer") is None, reason="Apptainer not available"
)


def empty_sphere_box(n=200_000, size=200.0, radius=25.0, seed=0):
    """Uniform box with an empty sphere of ``radius`` at the centre."""
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, size, (n, 3))
    centre = np.full(3, size / 2)
    xyz = xyz[np.linalg.norm(xyz - centre, axis=1) > radius]
    box = Box(size=size, x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2],
              vx=None, vy=None, vz=None, mass=None)
    return box, centre


def test_tracers_in_voids():
    # 4^3 mesh in a box of 4: cell i centred at i (NGP), periodic
    membership = np.zeros((4, 4, 4), dtype=np.int64)
    membership[1, 1, 1] = 7
    membership[0, 0, 0] = 3
    xyz = np.array([
        [1.2, 0.9, 1.4],  # cell (1, 1, 1)
        [3.7, 3.9, 0.2],  # cell (0, 0, 0) through periodicity
        [2.0, 2.0, 2.0],  # no void
        [0.1, 0.4, 0.3],  # cell (0, 0, 0)
    ])
    tracers = postprocess.tracers_in_voids(
        xyz, membership, [7, 3, 9], boxsize=4.0, origin=0.0
    )
    np.testing.assert_array_equal(tracers[0], [0])
    np.testing.assert_array_equal(tracers[1], [1, 3])
    assert len(tracers[2]) == 0


def test_preprocess_and_params(tmp_path):
    box, _ = empty_sphere_box(n=1000)
    f = VersusVoidFinder(
        workdir=tmp_path, environment=Host(), radii=[30.0, 20.0]
    )
    f.preprocess(box)
    assert f.boxsize == 200.0
    assert f.boxcenter == 100.0
    np.testing.assert_array_equal(
        np.load(f.full_run_workdir / "positions.npy"), box.xyz_
    )


@apptainer
def test_default_environment(tmp_path):
    f = VersusVoidFinder(workdir=tmp_path)
    assert isinstance(f.env, Apptainer)
    assert f.env.image is FileImages.versus_001


@apptainer
def test_find_apptainer(tmp_path):
    """Find a single empty sphere of radius 25 centred in a 200 Mpc box."""
    box, centre = empty_sphere_box()

    f = VersusVoidFinder(
        workdir=tmp_path, radii=np.arange(40, 9, -2), cellsize=2.0
    )
    voids = f.find(box)

    params = json.loads((f.full_run_workdir / "params.json").read_text())
    assert params["boxsize"] == 200.0

    biggest = np.argmax(voids.extra_["radius"])
    np.testing.assert_allclose(voids.centers_[biggest], centre, atol=5)
    np.testing.assert_allclose(voids.extra_["radius"][biggest], 25, atol=5)
    # the tracers of the biggest void lie around the empty sphere
    dist = np.linalg.norm(box.xyz_[voids.tracers_in_voids_[biggest]] - centre,
                          axis=1)
    assert len(dist) == 0 or dist.min() > 20

    recovered = f.build_from_existing_files()
    np.testing.assert_array_equal(recovered.centers_, voids.centers_)
