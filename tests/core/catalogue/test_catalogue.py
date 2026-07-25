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

import pandas as pd

import numpy as np

from astropy.cosmology import FlatLambdaCDM

from voidfindertk.core.catalogue import Catalogue
from voidfindertk.sparkling import BoxSparkling
from voidfindertk.revolver import RevolverVoxelVoidFinder, RevolverZobovVoidFinder
from voidfindertk.svf_popcorn import SVFPopCorn
from voidfindertk.popcorn import PopCorn
from voidfindertk.pylians import PyliansVoidFinder
from voidfindertk.zobov import ZobovVF
from voidfindertk.popcorn import PopCorn
from voidfindertk.environments import Host
from voidfindertk.io import read_table

# =============================================================================
# TEST
# =============================================================================

PATH = pathlib.Path(
    "/home/jorgefederico/updates/vftk_3_0/voidFinderProject/datasets"
    ) / "fiducial_tracers.csv"

def test_catalogue_creation():
    df = pd.read_csv(PATH)

    import ipdb;ipdb.set_trace()
    catalog = read_table(path_or_buffer=df)
    catalog =  read_table(
        df,
        redshift=0.,
        signature_cosmo=FlatLambdaCDM(H0=70, Om0=0.3))
    catalog = Catalogue(data=df)

    box = catalog.to_box(
        size="infer",
        xyz=["x","y","z"]
    )
    import ipdb; ipdb.set_trace()


def test_catalogue_search():

    df = pd.read_csv(PATH)

    catalog = Catalogue(data=df)

    box = catalog.to_box(
        size="infer",
        xyz=["x","y","z"],
        v_xyz=["vx","vy","vz"]
    )

    with tempfile.TemporaryDirectory() as temp:
        WORKDIR = temp




        MODELS = {
        "revolver_zobov": RevolverZobovVoidFinder(
            min_dens_cut=1.0,
            workdir=WORKDIR,
            run_work_dir=f"REVOLVER_ZOBOV",
            environment=Host(prefix="/home/jorgefederico/miniconda3/envs/revolver2/bin"),
            revolver_dir="/home/jorgefederico/revolver/revolver2/Revolver",
            zobov_buffer = 0.1
            ) ,
        "zobov" : ZobovVF(
            environment=Host("/home/jorgefederico/updates/vftk_1109/vftk_updated/voidFinderProject/voidfindertk/zobov/src/src"),
            buffer_size=0.8,
            density_threshold=0.2,
            workdir=WORKDIR,
            run_work_dir=f"ZOBOV",
            ),

        "svf": SVFPopCorn(
            environment=Host(prefix="/home/jorgefederico/updates/vftk_3_0/voidFinderProject/popcornvf/popcorn_void_finder/Source"),
                minradius=5,
                maxradius=30,
                num_procs=None,
                run_work_dir=f"SVF",
                omp_threads=None,
                workdir=WORKDIR,
                densth=-0.8,
                ),
        "pylians" : PyliansVoidFinder(
            environment=Host(prefix="/home/jorgefederico/miniconda3/envs/pylians_env2/bin"),
            radius=np.arange(5, 30, 2, dtype=np.float32),
            grid_voxels=512,
            mass_assigment_scheme='CIC',
            threshold=-0.8,
            threads1=4,
            threads2=4,
            void_field=True,
            workdir=WORKDIR,
            run_work_dir=f"PYLIANS"
        ),

        "revolver_voxel" : RevolverVoxelVoidFinder(
            min_dens_cut=1.0,
            workdir=WORKDIR,
            run_work_dir=f"REVOLVER_VOXEL",
            environment=Host(prefix="/home/jorgefederico/miniconda3/envs/revolver2/bin"),
            revolver_dir="/home/jorgefederico/revolver/revolver2/Revolver"
            ),

        "popcorn" : PopCorn(
            minradius=5,
            environment=Host(prefix="/home/jorgefederico/updates/vftk_3_0/voidFinderProject/popcornvf/popcorn_void_finder/Source"),
            shot_noise_threshold=14,  # Best fit
            maxradius=30,
            num_procs=None,
            run_work_dir=f"POPCORN",
            omp_threads=None,
            workdir=WORKDIR,
            densth=-0.8,
            ),

        "sparkling": BoxSparkling(
            environment=Host("/home/jorgefederico/updates/vftk_3_0/voidFinderProject/sparklingvf/Sparkling/build"),
            omp_cores=8,
            maxradiussearch=30,
            deltathreshold=-0.8,
            workdir=WORKDIR,
            run_work_dir=f"SPARKLING",
            writeprofiles=0,
            proxygridsize = 8.0,
            numranstop=50
            ),
        }
        model = MODELS["svf"]
        voids = model.find(box=box)
        import ipdb; ipdb.set_trace()
        # voids = voids.perform_nn_search(search_type="fixed_scale", max_rad=10)
        # rep = voids.void_representation()
        # voids = voids.voids_velocity()
        # voids = voids.grid(30, 30)