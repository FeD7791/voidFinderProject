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

from voidfindertk.core.catalogue import Catalogue
from voidfindertk.sparkling import BoxSparkling
from voidfindertk.revolver import RevolverVoxelVoidFinder, RevolverZobovVoidFinder
from voidfindertk.svf_popcorn import SVFPopCorn
from voidfindertk.popcorn import PopCorn
from voidfindertk.pylians import PyliansVoidFinder
from voidfindertk.zobov import ZobovVF
from voidfindertk.popcorn import PopCorn
from voidfindertk.environments import Host

# =============================================================================
# TEST
# =============================================================================

PATH = pathlib.Path(
    "/home/jorgefederico/updates/vftk_3_0/voidFinderProject/datasets"
    ) / "fiducial_tracers.csv"

def test_catalogue_creation():
    df = pd.read_csv(PATH)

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
        xyz=["x","y","z"]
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
        model = MODELS["revolver_zobov"]
        model.find(box=box)