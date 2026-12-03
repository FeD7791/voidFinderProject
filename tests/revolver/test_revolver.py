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
import pathlib
import tempfile

import pytest

from voidfindertk.environments import Host
from voidfindertk.revolver import RevolverVoxelVoidFinder

# =============================================================================
# TESTS
# =============================================================================


def test_revolver_run(get_catalogue):

    _req_files = [
        "barycentres",
        "rawVoxelInfo",
        "box.txt",
        "params.py",
        "RevolverVoxelVoidFinder.pkl",
        "voxel-voids_cat.txt",
    ]

    catalogue = get_catalogue()
    box = catalogue.to_box(
        size="infer", xyz=["x", "y", "z"], v_xyz=["vx", "vy", "vz"]
    )

    with tempfile.TemporaryDirectory() as temp_dir:
        # model = RevolverVoxelVoidFinder(
        #     environment=Host(
        #         prefix="/u/jobus/conda-envs/revolver_env/bin"),
        #         workdir=temp_dir,
        #         revolver_dir="/u/jobus/vftk/finders/Revolver",
        #         run_work_dir="working_dir"
        # )
        model = RevolverVoxelVoidFinder(
            environment=Host(
                prefix="/u/jobus/vftk/finders/Revolver",
                python_env="/u/jobus/conda-envs/revolver_env/bin",
            ),
            workdir=temp_dir,
            run_work_dir="working_dir",
        )
        model.find(box=box)
        files_ = list(
            map(
                lambda a: a.name,
                (pathlib.Path(temp_dir) / "working_dir").iterdir(),
            )
        )

    assert all(f in files_ for f in _req_files)


def test_revolver_run_apptainer(get_catalogue):

    _req_files = [
        "barycentres",
        "rawVoxelInfo",
        "box.txt",
        "params.py",
        "RevolverVoxelVoidFinder.pkl",
        "voxel-voids_cat.txt",
    ]

    catalogue = get_catalogue()
    box = catalogue.to_box(
        size="infer", xyz=["x", "y", "z"], v_xyz=["vx", "vy", "vz"]
    )

    with tempfile.TemporaryDirectory() as temp_dir:
        model = RevolverVoxelVoidFinder(
            environment=None,
            workdir=temp_dir,
            run_work_dir="working_dir",
        )
        try:
            model.find(box=box)
        except FileNotFoundError:
            import ipdb

            ipdb.set_trace()
        files_ = list(
            map(
                lambda a: a.name,
                (pathlib.Path(temp_dir) / "working_dir").iterdir(),
            )
        )

    assert all(f in files_ for f in _req_files)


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
    from voidfindertk.revolver import RevolverVoxelVoidFinder

    if shutil.which("apptainer") is None:
        pytest.skip("Apptainer not available")
    if not FileImages.revolver_001.filepath.is_file():
        pytest.skip("revolver_001 image not available")

    voids = RevolverVoxelVoidFinder(workdir=tmp_path).find(_empty_sphere_box())

    assert isinstance(voids, VoidsSingle)
    assert len(voids) > 0
    assert len(voids.properties_.tracers.tracers) == len(voids)


@pytest.mark.xfail(
    reason="Revolver ZOBOV tessellation aborts on this small test box",
    strict=True,
)
def test_zobov_find_returns_voids_single(tmp_path):
    """RevolverZobovVoidFinder returns a VoidsSingle."""
    import shutil

    from voidfindertk.core.voids.periodic import VoidsSingle
    from voidfindertk.environments import FileImages
    from voidfindertk.revolver import RevolverZobovVoidFinder

    if shutil.which("apptainer") is None:
        pytest.skip("Apptainer not available")
    if not FileImages.revolver_001.filepath.is_file():
        pytest.skip("revolver_001 image not available")

    voids = RevolverZobovVoidFinder(workdir=tmp_path).find(_empty_sphere_box())

    assert isinstance(voids, VoidsSingle)
