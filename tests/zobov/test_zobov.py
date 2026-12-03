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

"""Tests for voidfindertk.zobov.ZobovVF."""

# =============================================================================
# IMPORTS
# =============================================================================
import os
import pathlib
import shutil
import tempfile

import numpy as np

import pandas as pd

import pytest

from voidfindertk.datasets import spherical_cloud
from voidfindertk.zobov import ZobovVF

# =============================================================================
# APPTAINER TESTS
# =============================================================================


# =============================================================================
# Tests
# =============================================================================


def test_zobov_apptainer(build_box_with_eq_voids):
    cloud = spherical_cloud.build_cloud(lmin=0, lmax=1000, n_points=100**2)
    box, threshold, centers, cloud_with_voids = build_box_with_eq_voids(
        rad=30, cloud=cloud
    )

    with tempfile.TemporaryDirectory() as tempdir:
        workdir = pathlib.Path(tempdir)

        model = ZobovVF(
            buffer_size=0.8,
            number_of_divisions=2,
            density_threshold=0.2,
            workdir=workdir,
            run_work_dir="zobov_apptainer_files",
        )
        voids = model.find(box=box)

    assert voids.box == box
    assert isinstance(voids.extra_.properties, pd.DataFrame)
    assert len(voids.centers_) > 0


@pytest.mark.skipif(
    not shutil.which("apptainer"),
    reason="Zobov SIF image not found, skipping test.",
)
def test_zobov_build_from_existing_files(build_box_with_eq_voids):
    workdir = pathlib.Path(os.path.abspath(__file__))
    cloud = spherical_cloud.build_cloud(lmin=0, lmax=1000, n_points=100**2)
    box, threshold, centers, cloud_with_voids = build_box_with_eq_voids(
        rad=30, cloud=cloud
    )

    zobov_model = ZobovVF(
        buffer_size=0.8,
        number_of_divisions=2,
        density_threshold=0.2,
        workdir=workdir.parent.parent / "mock_data",
        run_work_dir="zobov_apptainer_files",
    )

    voids = zobov_model.build_from_existing_files()

    assert isinstance(voids.extra_.properties, pd.DataFrame)
    assert len(voids.centers_) > 0
    assert np.allclose(voids.box.xyz_, box.xyz_, rtol=1e-5, atol=1e-8)


def test_zobov_initialization(mkbox):
    box = mkbox(seed=50)  # noqa: F841

    with tempfile.TemporaryDirectory() as tempdir:
        zobov = ZobovVF(workdir=tempdir)
        # If run_work_dir effectively created, then rmtree should remove it
        shutil.rmtree(zobov._run_work_dir)
        shutil.rmtree(zobov._workdir)
    assert zobov._run_work_dir.parent == zobov._workdir


# def test_zobovvf(zobov_paths_and_names, mkbox):
#     zpn = zobov_paths_and_names()
#     params = {
#         "buffer_size": 0.08,
#         "box_size": 500,
#         "number_of_divisions": 2,
#         "density_threshold": 0.2,
#         "zobov_path": pathlib.Path("."),
#         "workdir": pathlib.Path("."),
#         "workdir_clean": False,
#         "dtype": np.float32,
#     }
#     run_workdir = pathlib.Path("run_workdir")

#     box_ = mkbox(seed=42)
#     mock_df = mock.MagicMock()
#     mock_tinv = mock.MagicMock()
#     properties = {"CoreParticle": [0, 1, 2]}
#     extra_ = {
#         "zobov_path": params["zobov_path"],
#         "properties": properties,
#     }

#     with mock.patch("tempfile.mkdtemp") as mock_mkdetemp:
#         mock_mkdetemp.return_value = pathlib.Path("run_workdir")
#         with mock.patch("pandas.read_csv") as mock_pd_read_csv:
#             mock_pd_read_csv.return_value = mock_df
#             with mock.patch.multiple(
#                 "voidfindertk.zobov._zb_wrapper",
#                 # if don't use mock.DEFAULT dict is empty
#                 write_input=mock.DEFAULT,
#                 run_vozinit=mock.DEFAULT,
#                 run_voz_step=mock.DEFAULT,
#                 run_jozov=mock.DEFAULT,
#             ) as mocks:
#                 ZobovVF(**params).model_find(box=box_)
#                 with mock.patch.multiple(
#                     "voidfindertk.zobov._zb_postprocessing",
#                     parse_tracers_in_zones_output=mock.DEFAULT,
#                     parse_zones_in_void_output=mock.DEFAULT,
#                     get_tracers_in_voids=mock.DEFAULT,
#                     # get_center_method=mock.DEFAULT,
#                 ) as mocks2:
#                     mocks2["get_tracers_in_voids"].return_value = (
#                         # properties, tinv
#                         properties,
#                         mock_tinv,
#                     )
#                     tinv, centers, extra = ZobovVF(**params).build_voids(
#                         model_find_parameters={
#                             "box": box_,
#                             # "center_method": "barycentre",
#                         }
#                     )

#     mocks["write_input"].assert_called_once_with(
#         box=box_,
#         path_executable=zpn.CURRENT_FILE_PATH / zpn.ZOBOV_LOADER_BIN,
#         raw_file_path=run_workdir / zpn.TRACERS_RAW,
#         txt_file_path=run_workdir / zpn.TRACERS_TXT,
#     )
#     mocks["run_vozinit"].assert_called_once_with(
#         vozinit_dir_path=params["zobov_path"] / "src",
#         input_file_path=run_workdir / zpn.TRACERS_RAW,
#         buffer_size=params["buffer_size"],
#         box_size=params["box_size"],
#         number_of_divisions=params["number_of_divisions"],
#         executable_name=zpn.OUTPUT_VOZINIT,
#         work_dir_path=run_workdir,
#     )
#     mocks["run_voz_step"].assert_called_once_with(
#         preprocess_dir_path=run_workdir,
#         executable_name=zpn.OUTPUT_VOZINIT,
#         work_dir_path=run_workdir,
#         voz_executables_path=params["zobov_path"] / "src",
#     )
#     mocks["run_jozov"].assert_called_once_with(
#         jozov_dir_path=params["zobov_path"] / "src",
#         executable_name="output_vozinit",
#         output_name_particles_in_zones=zpn.PARTICLES_IN_ZONES,
#         output_name_zones_in_void=zpn.ZONES_IN_VOID,
#         output_name_text_file=zpn.OUTPUT_JOZOV_VOIDS,
#         density_threshold=params["density_threshold"],
#         work_dir_path=run_workdir,
#     )

#     mocks2["parse_tracers_in_zones_output"].assert_called_once_with(
#         executable_path=zpn.CURRENT_FILE_PATH / zpn.TRACERS_IN_ZONES_BIN,
#         input_file_path=run_workdir / zpn.PARTICLES_VS_ZONES_RAW,
#         output_file_path=run_workdir / zpn.PARTICLES_VS_ZONES_ASCII,
#     )

#     mocks2["parse_zones_in_void_output"].assert_called_once_with(
#         executable_path=zpn.CURRENT_FILE_PATH / zpn.ZONES_IN_VOIDS_BIN,
#         input_file_path=run_workdir / zpn.ZONES_VS_VOID_RAW,
#         output_file_path=run_workdir / zpn.ZONES_VS_VOID_ASCII,
#     )

#     mocks2["get_tracers_in_voids"].assert_called_once_with(
#         properties_dataframe=mock_df,
#         tracers_in_zones_path=(run_workdir / zpn.PARTICLES_VS_ZONES_ASCII),
#         zones_in_void_path=run_workdir / zpn.ZONES_VS_VOID_ASCII,
#     )

#     assert tinv == tuple(mock_tinv)
#     # assert np.all(
#     #     mocks2["get_center_method"]("core_particle").return_value == centers  # noqa: E501
#     # )
#     assert extra == extra_


@pytest.mark.skipif(
    not shutil.which("apptainer"),
    reason="Zobov SIF image not found, skipping test.",
)
def test_zobov_working_example(build_box_with_eq_voids):
    delta = -0.8
    cloud = spherical_cloud.build_cloud(lmin=0, lmax=1000)
    box, threshold, centers, cloud_with_voids = build_box_with_eq_voids(
        cloud=cloud, delta=delta, rad=30
    )
    model = ZobovVF(
        workdir_clean=True,
    )
    model.find(box=box)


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
    from voidfindertk.zobov import ZobovVF

    if shutil.which("apptainer") is None:
        pytest.skip("Apptainer not available")
    if not FileImages.zobov_001.filepath.is_file():
        pytest.skip("zobov_001 image not available")

    voids = ZobovVF(workdir=tmp_path).find(_empty_sphere_box())

    assert isinstance(voids, VoidsSingle)
    assert len(voids) > 0
    assert len(voids.properties_.tracers.tracers) == len(voids)
