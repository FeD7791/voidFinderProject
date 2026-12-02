#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

"""Test suite for the Pylians void finder."""

import shutil

import numpy as np

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.environments import Apptainer, FileImages
from voidfindertk.pylians import PyliansVoidFinder


@pytest.mark.skipif(
    shutil.which("apptainer") is None, reason="Apptainer not available"
)
def test_default_environment(tmp_path):
    f = PyliansVoidFinder(workdir=tmp_path, radius=np.array([10.0]))
    assert isinstance(f.env, Apptainer)
    assert f.env.image is FileImages.pylians_001


@pytest.mark.skipif(
    shutil.which("apptainer") is None, reason="Apptainer not available"
)
def test_find_apptainer(tmp_path):
    """Find a single empty sphere of radius 25 centred in a 200 Mpc box."""
    rng = np.random.default_rng(0)
    xyz = rng.uniform(0, 200, (300_000, 3))
    centre = np.array([100.0, 100.0, 100.0])
    xyz = xyz[np.linalg.norm(xyz - centre, axis=1) > 25]
    box = Box(size=200.0, x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2],
              vx=None, vy=None, vz=None, mass=None)

    f = PyliansVoidFinder(
        workdir=tmp_path, radius=np.linspace(40, 10, 16), grid_voxels=128
    )
    voids = f.find(box)

    biggest = np.argmax(voids.extra_["radius"])
    np.testing.assert_allclose(voids.centers_[biggest], centre, atol=5)
    np.testing.assert_allclose(voids.extra_["radius"][biggest], 25, atol=5)
