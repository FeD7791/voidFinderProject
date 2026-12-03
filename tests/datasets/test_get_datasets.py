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

"""Tests for voidfindertk.datasets._get_datasets."""

# =============================================================================
# IMPORTS
# =============================================================================

import shutil
from unittest import mock

import attrs

import pytest

from voidfindertk.core.catalogue.cosmology import VFTKCosmology
from voidfindertk.datasets import _get_datasets as gd

# =============================================================================
# FileIDs / _filenames / file_kwargs
# =============================================================================

_ALL_IDS = [
    gd.FileIDs.fiducial_tracers_r,
    gd.FileIDs.tracers_sparkling_s,
    gd.FileIDs.voids_sparkling_s,
]


def test_file_ids():
    assert attrs.has(gd.FileIDs)
    assert len(set(_ALL_IDS)) == 3
    assert all(isinstance(i, str) and i for i in _ALL_IDS)


@pytest.mark.parametrize(
    "file_id, expected",
    [
        (gd.FileIDs.fiducial_tracers_r, "tracers.csv"),
        (gd.FileIDs.tracers_sparkling_s, "tracers.dat"),
        (gd.FileIDs.voids_sparkling_s, "voids.dat"),
    ],
)
def test_filenames(file_id, expected):
    assert gd._filenames(file_id) == expected


def test_filenames_unknown():
    with pytest.raises(KeyError):
        gd._filenames("not-an-id")


def test_file_kwargs_fiducial():
    kwargs = gd.file_kwargs(gd.FileIDs.fiducial_tracers_r)
    assert kwargs["skiprows"] == 1
    assert kwargs["usecols"] == [1, 2, 3, 4, 5, 6]
    assert kwargs["sep"] == ","
    assert kwargs["names"] == ["x", "y", "z", "vx", "vy", "vz"]
    assert kwargs["name"] == "fiducial_tracers"
    assert isinstance(kwargs["cosmo"], VFTKCosmology)


def test_file_kwargs_sparkling_tracers():
    assert gd.file_kwargs(gd.FileIDs.tracers_sparkling_s) == {
        "skiprows": 1,
        "usecols": [1, 2, 3, 4, 5, 6],
        "sep": ",",
        "names": ["x", "y", "z", "vx", "vy", "vz"],
    }


def test_file_kwargs_sparkling_voids():
    assert gd.file_kwargs(gd.FileIDs.voids_sparkling_s) == {
        "omp_cores": 4,
        "maxradiussearch": 200,
        "deltathreshold": -0.8,
        "workdir": None,
        "writeprofiles": 0,
        "run_work_dir": "sparkling_s",
    }


def test_file_kwargs_returns_new_dict():
    first = gd.file_kwargs(gd.FileIDs.tracers_sparkling_s)
    first["sep"] = "changed"
    assert gd.file_kwargs(gd.FileIDs.tracers_sparkling_s)["sep"] == ","


def test_file_kwargs_unknown():
    with pytest.raises(KeyError):
        gd.file_kwargs("not-an-id")


# =============================================================================
# google_download / extract
# =============================================================================


@pytest.mark.parametrize("file_id", _ALL_IDS)
def test_google_download(tmp_path, file_id):
    with mock.patch.object(gd.gdown, "download") as download:
        gd.google_download(output_filepath=tmp_path, file_id=file_id)
    download.assert_called_once_with(
        id=file_id,
        output=str(tmp_path / gd._filenames(file_id)),
        quiet=False,
    )


@pytest.mark.filterwarnings("ignore:Python 3.14:DeprecationWarning")
@pytest.mark.parametrize("fmt", ["zip", "gztar"])
def test_extract(tmp_path, fmt):
    src = tmp_path / "src"
    src.mkdir()
    (src / "a.txt").write_text("alpha")
    (src / "sub").mkdir()
    (src / "sub" / "b.txt").write_text("beta")
    archive = shutil.make_archive(str(tmp_path / "data"), fmt, root_dir=src)

    out = tmp_path / "out"
    gd.extract(input_filepath=archive, output_filepath=out)
    assert (out / "a.txt").read_text() == "alpha"
    assert (out / "sub" / "b.txt").read_text() == "beta"


def test_extract_unknown_format(tmp_path):
    bad = tmp_path / "data.unknown"
    bad.write_text("x")
    with pytest.raises(shutil.ReadError):
        gd.extract(input_filepath=bad, output_filepath=tmp_path / "out")
