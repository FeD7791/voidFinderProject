#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved

# =============================================================================
# IMPORTS
# =============================================================================
import pathlib
import tempfile

from voidfindertk.revolver import RevolverVoxelVoidFinder, RevolverZobovVoidFinder
from voidfindertk.environments import Host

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
        "voxel-voids_cat.txt"
    ]

    catalogue = get_catalogue()
    box = catalogue.to_box(
        size="infer", xyz=["x","y","z"], v_xyz=["vx","vy","vz"])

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
                python_env="/u/jobus/conda-envs/revolver_env/bin"
                ),
            workdir=temp_dir,
            run_work_dir="working_dir",

        )
        model.find(box=box)
        files_ = list(map(
            lambda a: a.name,
            (pathlib.Path(temp_dir) / "working_dir").iterdir()
            ))

    assert all(f in files_ for f in _req_files)



def test_revolver_run_apptainer(get_catalogue):

    _req_files = [
        "barycentres",
        "rawVoxelInfo",
        "box.txt",
        "params.py",
        "RevolverVoxelVoidFinder.pkl",
        "voxel-voids_cat.txt"
    ]

    catalogue = get_catalogue()
    box = catalogue.to_box(
        size="infer", xyz=["x","y","z"], v_xyz=["vx","vy","vz"])


    with tempfile.TemporaryDirectory() as temp_dir:
        model = RevolverVoxelVoidFinder(
                environment=None,
                workdir=temp_dir,
                run_work_dir="working_dir",
            )
        try:
            model.find(box=box)
        except FileNotFoundError:
            import ipdb; ipdb.set_trace()
        files_ = list(map(
            lambda a: a.name,
            (pathlib.Path(temp_dir) / "working_dir").iterdir()
            ))

    assert all(f in files_ for f in _req_files)


