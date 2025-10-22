#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================

"""
Test ZOBOV posprocessing modules

"""

# =============================================================================
# IMPORTS
# =============================================================================

import ctypes
import os
import pathlib
import tempfile
from types import SimpleNamespace
from unittest import mock


import numpy as np

import pandas as pd

import pytest

from voidfindertk.io import load_from_pickle
from voidfindertk.zobov import _zb_postprocessing, _zb_wrapper

# =============================================================================
# GLOBAL VARIABLES
# =============================================================================

_THIS_FILE_PATH = pathlib.Path(os.path.abspath(__file__))
_ZOBOV_DIR_PATH = _THIS_FILE_PATH.parent.parent / "mock_data" / "zobov"
_ZOBOV_APPTAINER_FILES_PATH = _THIS_FILE_PATH.parent.parent / "mock_data" / "zobov_apptainer_files"

class _Paths:
    part_vs_zone = _ZOBOV_DIR_PATH / "part_vs_zone_ascii.txt"
    output = _ZOBOV_DIR_PATH / "output_txt.dat"
    zones_vs_voids = _ZOBOV_DIR_PATH / "zones_vs_voids_ascii.txt"
    volumes = _ZOBOV_DIR_PATH / "voloutput_vozinit.dat"


with tempfile.TemporaryDirectory():

    properties = pd.read_csv(
        _Paths.output,
        header=1,
        sep=r"\s+",
    )
    # Tracers that are in each zone
    tracers_in_zones = _zb_postprocessing._get_tracers_in_zones(
        tracers_in_zones_path=_Paths.part_vs_zone
    )
    _, tracers_in_voids = _zb_postprocessing.get_tracers_in_voids(
        tracers_in_zones_path=_Paths.part_vs_zone,
        zones_in_void_path=_Paths.zones_vs_voids,
        jozov_output_path=_Paths.output
    )

    zones = _zb_postprocessing._get_zones_in_void(
        zones_in_void_file_path=_Paths.zones_vs_voids
    )
    volumes = _zb_postprocessing._read_volume_file(
        filename=_Paths.volumes
    )

    zobov_parameters = SimpleNamespace(
        tracers_in_zones=tracers_in_zones,
        tracers_in_voids=tracers_in_voids,
        zones=zones,
        properties=properties,
        volumes=volumes,
    )

# =============================================================================
# TESTS
# =============================================================================


def test_parse_zones_in_void_output():
    parameters = {
        "executable_path": "executable_path",
        "input_file_path": "input_file_path",
        "output_file_path": "output_file_path",
    }
    clibrary = mock.MagicMock()

    with mock.patch("ctypes.CDLL") as mock_cdll:
        mock_cdll.return_value = clibrary
        _zb_postprocessing.parse_zones_in_void_output(**parameters)
    mock_cdll.assert_called_once_with(
        str(parameters["executable_path"]), mode=ctypes.RTLD_GLOBAL
    )
    clibrary.process_files.assert_called_once_with(
        str(parameters["input_file_path"]).encode(),
        str(parameters["output_file_path"]).encode(),
    )


def test_parse_tracers_in_zones_output():
    parameters = {
        "executable_path": "executable_path",
        "input_file_path": "input_file_path",
        "output_file_path": "output_file_path",
    }
    clibrary = mock.MagicMock()

    with mock.patch("ctypes.CDLL") as mock_cdll:
        mock_cdll.return_value = clibrary
        _zb_postprocessing.parse_tracers_in_zones_output(**parameters)
    mock_cdll.assert_called_once_with(
        str(parameters["executable_path"]), mode=ctypes.RTLD_GLOBAL
    )
    clibrary.get_tracers_in_zones.assert_called_once_with(
        str(parameters["input_file_path"]).encode(),
        str(parameters["output_file_path"]).encode(),
    )


def test_get_tracers_in_zones():

    tracers = zobov_parameters.tracers_in_zones
    out = zobov_parameters.properties

    # This have the same order:
    core_particle = np.array([t[0] for t in tracers])
    out_core_particle = np.array(out["CoreParticle"])

    indx = np.argsort(out_core_particle)

    # the number of tracers in tracers should be the same as out['Zone#Part']
    # when they are in the right order
    number_of_tracers = np.array(list(map(len, tracers)))

    assert np.all(core_particle == out_core_particle[indx])
    assert np.all(number_of_tracers == np.array(out["Zone#Part"][indx]))


def test_get_zones_in_void():

    zones = zobov_parameters.zones
    out = zobov_parameters.properties

    void_number = np.array(out["Void#"])

    zone_number = np.array([z[0] for z in zones]) + 1
    number_of_zones = np.array(out["Void#Zones"])
    # You can think of 'two' columns 1: #Zone 2: then #Zone + other zones
    number_of_zones_from_module = np.array(list(map(len, zones))) - 1

    assert np.all(void_number == zone_number)
    assert np.all(
        np.sort(number_of_zones) == np.sort(number_of_zones_from_module)
    )


def test_get_tracers_in_voids():

    tracers_in_void = zobov_parameters.tracers_in_voids
    properties_df = zobov_parameters.properties
    number_tracers_in_void = np.array(list(map(len, tracers_in_void)))
    df_n_tracers_in_void = np.array(properties_df["Void#Part"])

    assert np.all(number_tracers_in_void == df_n_tracers_in_void)



def test_read_volume_file():
    # The volumes are from the voronoi cells, there were 700070 tracers
    # then volumes should have 700070 elements.
    volumes = zobov_parameters.volumes

    # Check that volumes add up

    # This volumes are obtained adding up tracers on voids voronoi cell
    void_volumes = np.sort([np.sum(zobov_parameters.volumes[tracers]) for tracers in zobov_parameters.tracers_in_voids])
    # This are the volumes reported by the zobov output
    output_volumes = np.sort(zobov_parameters.properties.VoidVol.to_numpy())


    assert volumes.shape == (700070,)
    assert np.allclose(void_volumes, output_volumes, atol=1e-5)

def test_recover_box_from_ascii():

    zobov = load_from_pickle(filename=_ZOBOV_APPTAINER_FILES_PATH / "ZobovVF.pkl")
    box = zobov.box
    box_ = _zb_postprocessing.recover_box_from_ascii(
        path_ascii_tracers_file=_ZOBOV_APPTAINER_FILES_PATH / "tracers_zobov.txt"
        )
    with open(_ZOBOV_APPTAINER_FILES_PATH / "tracers_zobov.txt", "r") as f:
        first_line = next(f).strip()

    assert np.allclose(box.arr_.x , box_.arr_.x)
    assert np.allclose(box.arr_.y , box_.arr_.y)
    assert np.allclose(box.arr_.z , box_.arr_.z)
    assert int(first_line) == len(box)
    assert int(first_line) == len(box_)




# def test_centers_barycentre_method():

#     # Set the seed
#     seed = 42
#     rng = np.random.default_rng(seed)
#     n = 50

#     # We perform this calculation for only 1 void
#     xyz_tracers = rng.random((n, 3))  # Tracers in 1 void
#     volume = rng.random(n)  # Volume of each voronoi cell in the void
#     idx = [np.arange(0, n, 1)]
#     with mock.patch(
#         "voidfindertk.zobov._zb_postprocessing._read_volume_file"
#     ) as rvf:
#         rvf.return_value = volume
#         with mock.patch(
#             "voidfindertk.utils.periodicity.find_barycenter"
#         ) as gt_xyz:
#             gt_xyz.return_value = xyz_tracers
#             xyz_ = _zb_postprocessing._centers_barycentre_method(
#                 tracers_volumes_file_path="tracers_path",
#                 tracers_in_voids=idx,
#                 box="box",
#             )

#     xyz = np.average(xyz_tracers, axis=0, weights=volume)

#     assert np.allclose(xyz_[0], xyz, atol=0.1)
