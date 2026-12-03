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

"""Test suite for sparkling wrapper."""

# =============================================================================
# IMPORTS
# =============================================================================
import pathlib
import tempfile

from voidfindertk.sparkling import _sparkling_wrapper

# =============================================================================
# TESTS
# =============================================================================


def test_build_parameter_file():

    expected_lines = [
        "OMPcores             8",
        "BoxSize              1000",
        "MaxRadiusSearch      40",
        "ProxyGridSize        5.0",
        "DeltaThreshold       -0.9",
        "DeltaSeed            -0.7",
        "OverlapTol           0.0",
        "SeedingMethod        VORONOI",
        "FormatTracers        ASCII",
        "NumFiles             32",
        "FileTracers          data/galaxies.dat",
        "FileVoids            data/test.dat",
        "ScalePos             1.0",
        "ScaleVel             1.0",
        "NumRanStop           50",
        "RadIncrement         0.0",
        "RandomSeed           1234",
        "RSDist               0",
        "Redshift             0.99",
        "OmegaMatter          0.25",
        "OmegaLambda          0.75",
        "Hubble               0.73",
        "GDist                0",
        "FidOmegaMatter       0.2",
        "FidOmegaLambda       0.8",
        "FidHubble            0.7",
        "WriteProfiles        0",
        "MaxProfileDist       3.0",
        "NumProfileBins       30",
        "PathProfiles         thispath",
        "InnerShell           0.8",
        "OuterShell           1.2",
    ]

    global_params = _sparkling_wrapper.global_parameter_box_params(
        omp_cores=8,
        boxsize=1000,
        maxradiussearch=40,
        minradius=0.0,
        proxygridsize=5.0,
        deltathreshold=-0.9,
        deltaseed=-0.7,
        overlaptol=0.0,
        seedingmethod="VORONOI",
        formattracers="ASCII",
        numfiles=32,
        filetracers="data/galaxies.dat",
        filevoids="data/test.dat",
        scalepos=1.0,
        scalevel=1.0,
    )
    centering_params = _sparkling_wrapper.centering_box_params(
        numranstop=50, radincrement=0.0, randomseed=1234
    )
    redshift_params = _sparkling_wrapper.redshift_box_params(
        rsdist=0,
        redshift=0.99,
        omegamatter=0.25,
        omegalambda=0.75,
        hubble=0.73,
    )
    geometrical_params = _sparkling_wrapper.geometrical_dist_box_params(
        gdist=0, fidomegamatter=0.2, fidomegalambda=0.8, fidhubble=0.7
    )
    profile_params = _sparkling_wrapper.void_profiles_box_params(
        writeprofiles=0,
        maxprofiledist=3.0,
        numprofilebins=30,
        pathprofiles="thispath",
    )
    shell_params = _sparkling_wrapper.outher_shell_box_params(
        innershell=0.8,
        outershell=1.2,
    )

    with tempfile.TemporaryDirectory() as tempdir:

        path = pathlib.Path(tempdir)

        _sparkling_wrapper.build_parameter_file(
            path=path / "vf.param",
            global_params=global_params,
            centering_params=centering_params,
            redshift_params=redshift_params,
            geometrical_params=geometrical_params,
            void_profiles_params=profile_params,
            outher_shell_params=shell_params,
        )
        file_text = (path / "vf.param").read_text()

        for line in expected_lines:
            assert line in file_text, f"Missing line in parameter file: {line}"
