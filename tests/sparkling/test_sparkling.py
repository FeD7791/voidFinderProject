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
import pathlib
import tempfile

import pytest

from voidfindertk.sparkling import BoxSparkling, SurveySparkling

# =============================================================================
# TESTS
# =============================================================================


def test_box_sparkling_apptainer(get_catalogue):
    catalogue = get_catalogue()
    box = catalogue.to_box(
        size="infer", xyz=["x", "y", "z"], v_xyz=["vx", "vy", "vz"]
    )

    with tempfile.TemporaryDirectory() as tempdir:
        model = BoxSparkling(
            workdir=tempdir, run_work_dir="sparkling", omp_cores=4
        )
        voids = model.find(box=box)  # noqa: F841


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

    # cat_df = pd.read_table(PATH_BOSS / cat_north_name, names=cat_colnames, skiprows=1, sep=r"\s+")  # noqa: E501

    # ran_df = pd.read_table(PATH_BOSS / ran_north_name, names=cat_colnames, skiprows=1, sep=r"\s+")  # noqa: E501

    # cat = read_table(cat_df, name="boss_cmass_lowz_north", signature_cosmo=cosmo)  # noqa: E501

    # ran = read_table(ran_df, name="boss_cmass_lowz_north_randoms", signature_cosmo=cosmo)  # noqa: E501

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
        model.find(catalogue=cat, randoms=ran)  # noqa: F821
        # model.model_find()
    except FileNotFoundError:
        import ipdb

        ipdb.set_trace()

    import ipdb

    ipdb.set_trace()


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


@pytest.mark.xfail(
    reason="sparkling_0.0.1 image aborts: 'SeedingMethod' not defined in "
    "the paramfile written by the toolkit",
    strict=True,
)
def test_find_returns_voids_single(tmp_path):
    """The search returns a VoidsSingle, the toolkit voids class."""
    import shutil

    import pytest

    from voidfindertk.core.voids.periodic import VoidsSingle
    from voidfindertk.environments import FileImages
    from voidfindertk.sparkling import BoxSparkling

    if shutil.which("apptainer") is None:
        pytest.skip("Apptainer not available")
    if not FileImages.sparkling_001.filepath.is_file():
        pytest.skip("sparkling_001 image not available")

    voids = BoxSparkling(workdir=tmp_path).find(_empty_sphere_box())

    assert isinstance(voids, VoidsSingle)
    assert len(voids) > 0
    assert len(voids.properties_.tracers.tracers) == len(voids)
