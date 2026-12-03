#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# IMPORTS
# =============================================================================

import shutil
import tempfile

import numpy as np

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.core.voids.periodic import VoidsSingle
from voidfindertk.environments import Apptainer, FileImages, Host
from voidfindertk.epaillasvf import EpaillasVF

# =============================================================================
# TEST
# =============================================================================


def test_epaillasvf(get_catalogue):

    catalogue = get_catalogue()
    box = catalogue.to_box(
        size="infer", xyz=["x", "y", "z"], v_xyz=["vx", "vy", "vz"]
    )

    with tempfile.TemporaryDirectory() as tempdir:

        model = EpaillasVF(
            workdir=tempdir,
            run_work_dir="working_dir",
            environment=Host(python_env="/u/jobus/conda-envs/epailasvf/bin"),
            seeds_method="uniform",
            rvoid_max=30.0,
            nshifts=5,
            nthreads=1,
            nseeds=10,
        )
        try:
            voids = model.find(box=box)  # noqa: F841
        except FileNotFoundError:
            import ipdb

            ipdb.set_trace()
            import os
            import shutil
            import pathlib

            os.listdir(pathlib.Path(tempdir) / "working_dir")
            shutil.copy(
                str(pathlib.Path(tempdir) / "working_dir" / "log.txt"), "./"
            )

        import ipdb

        ipdb.set_trace()


@pytest.mark.skipif(
    shutil.which("apptainer") is None, reason="Apptainer not available"
)
def test_default_environment(tmp_path):
    f = EpaillasVF(workdir=tmp_path)
    assert isinstance(f.env, Apptainer)
    assert f.env.image is FileImages.epaillasvf_001


@pytest.mark.skipif(
    shutil.which("apptainer") is None, reason="Apptainer not available"
)
def test_find_apptainer(tmp_path):
    """Find a single empty sphere of radius 25 centred in a 200 Mpc box."""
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

    f = EpaillasVF(
        workdir=tmp_path,
        seeds_method="uniform",
        nseeds=2000,
        rvoid_max=50.0,
        nthreads=4,
    )
    voids = f.find(box)
    assert isinstance(voids, VoidsSingle)

    biggest = np.argmax(voids.extra_.radius)
    # seeds and recentring shifts are random inside EpaillasVF
    np.testing.assert_allclose(voids.centers_[biggest], centre, atol=8)
    np.testing.assert_allclose(voids.extra_.radius[biggest], 25, atol=5)
