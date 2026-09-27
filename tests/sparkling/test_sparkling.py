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

"""Test suite for sparkling._sparkling_postprocessing.py module."""

# =============================================================================
# IMPORTS
# =============================================================================
import os
import pathlib
import tempfile

import pytest

import numpy as np

import pandas as pd

from astropy.cosmology import FlatLambdaCDM

from voidfindertk.datasets import spherical_cloud
from voidfindertk.io import load_from_pickle, read_table
from voidfindertk.sparkling import BoxSparkling, SurveySparkling


# =============================================================================
# TESTS
# =============================================================================

def test_box_sparkling_apptainer(get_catalogue):
    catalogue = get_catalogue()
    box = catalogue.to_box(
        size="infer", xyz=["x","y","z"], v_xyz=["vx","vy","vz"])
    
    with tempfile.TemporaryDirectory() as tempdir:
        model = BoxSparkling(
            workdir=tempdir,
            run_work_dir="sparkling",
            omp_cores=4
        )
        voids = model.find(box=box)


def test_survey_sparkling_apptainer():
    # PATH_BOSS = pathlib.Path("/ptmp/jobus/datasets/boss")

    # cosmo = FlatLambdaCDM(
    #     H0=100.0,       # km/s/Mpc
    #     Om0=0.318584094,
    # )

    # cat_north_name = "cmasslowztot_dr12v5_S_form.dat"
    # ran_north_name = "cmasslowztot_dr12v5_S_form_40x.ran"
    # cat_colnames = [
    # "RA",
    # "DEC",
    # "Redshift",
    # "Nz",
    # "Completness",
    # "W1",
    # "W2"
    # ]
    # cat_colnames = list(map(lambda x: x.lower(), cat_colnames))

    # cat_df = pd.read_table(PATH_BOSS / cat_north_name, names=cat_colnames, skiprows=1, sep=r"\s+")

    # ran_df = pd.read_table(PATH_BOSS / ran_north_name, names=cat_colnames, skiprows=1, sep=r"\s+")

    # cat = read_table(cat_df, name="boss_cmass_lowz_north", signature_cosmo=cosmo)

    # ran = read_table(ran_df, name="boss_cmass_lowz_north_randoms", signature_cosmo=cosmo)



    # with tempfile.TemporaryDirectory() as tempdir:
    tempdir = pathlib.Path("/u/jobus/voidFinderProject/survey_sparkling")
    model = SurveySparkling(
            workdir=tempdir,
            run_work_dir="sparkling",
            deltathreshold=-0.8,
            ompcores=8,
            maxradiussearch=100,

        )
    try:
        voids = model.find(
            catalogue=cat, randoms=ran
        )
        # model.model_find()
    except FileNotFoundError:
        import ipdb; ipdb.set_trace()

    
    import ipdb; ipdb.set_trace()