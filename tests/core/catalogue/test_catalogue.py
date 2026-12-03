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

from astropy.cosmology import FlatLambdaCDM

import numpy as np

import pandas as pd

from voidfindertk.core.catalogue import Catalogue
from voidfindertk.environments import Host
from voidfindertk.io import read_table
from voidfindertk.popcorn import PopCorn
from voidfindertk.pylians import PyliansVoidFinder
from voidfindertk.revolver import (
    RevolverVoxelVoidFinder,
    RevolverZobovVoidFinder,
)
from voidfindertk.sparkling import BoxSparkling
from voidfindertk.svf_popcorn import SVFPopCorn
from voidfindertk.zobov import ZobovVF

# =============================================================================
# TEST
# =============================================================================

PATH = (
    pathlib.Path(
        "/home/jorgefederico/updates/vftk_3_0/voidFinderProject/datasets"
    )
    / "fiducial_tracers.csv"
)


def test_catalogue_creation():
    df = pd.read_csv(PATH)

    import ipdb

    ipdb.set_trace()
    catalog = read_table(path_or_buffer=df)
    catalog = read_table(
        df, redshift=0.0, signature_cosmo=FlatLambdaCDM(H0=70, Om0=0.3)
    )
    catalog = Catalogue(data=df)

    box = catalog.to_box(size="infer", xyz=["x", "y", "z"])  # noqa: F841
    import ipdb

    ipdb.set_trace()


def test_catalogue_search():

    df = pd.read_csv(PATH)

    catalog = Catalogue(data=df)

    box = catalog.to_box(
        size="infer", xyz=["x", "y", "z"], v_xyz=["vx", "vy", "vz"]
    )

    with tempfile.TemporaryDirectory() as temp:
        workdir_ = temp

        models = {
            "revolver_zobov": RevolverZobovVoidFinder(
                min_dens_cut=1.0,
                workdir=workdir_,
                run_work_dir="REVOLVER_ZOBOV",
                environment=Host(
                    prefix="/home/jorgefederico/miniconda3/envs/revolver2/bin"
                ),
                revolver_dir="/home/jorgefederico/revolver/revolver2/Revolver",
                zobov_buffer=0.1,
            ),
            "zobov": ZobovVF(
                environment=Host(
                    "/home/jorgefederico/updates/vftk_1109/vftk_updated/voidFinderProject/voidfindertk/zobov/src/src"  # noqa: E501
                ),
                buffer_size=0.8,
                density_threshold=0.2,
                workdir=workdir_,
                run_work_dir="ZOBOV",
            ),
            "svf": SVFPopCorn(
                environment=Host(
                    prefix="/home/jorgefederico/updates/vftk_3_0/voidFinderProject/popcornvf/popcorn_void_finder/Source"  # noqa: E501
                ),
                minradius=5,
                maxradius=30,
                num_procs=None,
                run_work_dir="SVF",
                omp_threads=None,
                workdir=workdir_,
                densth=-0.8,
            ),
            "pylians": PyliansVoidFinder(
                environment=Host(
                    prefix="/home/jorgefederico/miniconda3/envs/pylians_env2/bin"  # noqa: E501
                ),
                radius=np.arange(5, 30, 2, dtype=np.float32),
                grid_voxels=512,
                mass_assigment_scheme="CIC",
                threshold=-0.8,
                threads1=4,
                threads2=4,
                void_field=True,
                workdir=workdir_,
                run_work_dir="PYLIANS",
            ),
            "revolver_voxel": RevolverVoxelVoidFinder(
                min_dens_cut=1.0,
                workdir=workdir_,
                run_work_dir="REVOLVER_VOXEL",
                environment=Host(
                    prefix="/home/jorgefederico/miniconda3/envs/revolver2/bin"
                ),
                revolver_dir="/home/jorgefederico/revolver/revolver2/Revolver",
            ),
            "popcorn": PopCorn(
                minradius=5,
                environment=Host(
                    prefix="/home/jorgefederico/updates/vftk_3_0/voidFinderProject/popcornvf/popcorn_void_finder/Source"  # noqa: E501
                ),
                shot_noise_threshold=14,  # Best fit
                maxradius=30,
                num_procs=None,
                run_work_dir="POPCORN",
                omp_threads=None,
                workdir=workdir_,
                densth=-0.8,
            ),
            "sparkling": BoxSparkling(
                environment=Host(
                    "/home/jorgefederico/updates/vftk_3_0/voidFinderProject/sparklingvf/Sparkling/build"  # noqa: E501
                ),
                omp_cores=8,
                maxradiussearch=30,
                deltathreshold=-0.8,
                workdir=workdir_,
                run_work_dir="SPARKLING",
                writeprofiles=0,
                proxygridsize=8.0,
                numranstop=50,
            ),
        }
        model = models["svf"]
        voids = model.find(box=box)  # noqa: F841
        import ipdb

        ipdb.set_trace()
        # voids = voids.perform_nn_search(search_type="fixed_scale", max_rad=10)  # noqa: E501
        # rep = voids.void_representation()
        # voids = voids.voids_velocity()
        # voids = voids.grid(30, 30)
