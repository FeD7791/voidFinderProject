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
import tempfile

import pytest

from voidfindertk.sparkling import BoxSparkling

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

    from voidfindertk.core.voids.periodic import VoidsSingle
    from voidfindertk.environments import FileImages

    if shutil.which("apptainer") is None:
        pytest.skip("Apptainer not available")
    if not FileImages.sparkling_001.filepath.is_file():
        pytest.skip("sparkling_001 image not available")

    voids = BoxSparkling(workdir=tmp_path).find(_empty_sphere_box())

    assert isinstance(voids, VoidsSingle)
    assert len(voids) > 0
    assert len(voids.properties_.tracers.tracers) == len(voids)
