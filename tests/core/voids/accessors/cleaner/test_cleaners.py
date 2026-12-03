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

"""Tests for voidfindertk.core.voids.accessors.cleaner.cleaners."""

# =============================================================================
# IMPORTS
# =============================================================================

import ctypes
import pathlib
from types import SimpleNamespace
from unittest import mock

import numpy as np

import pandas as pd

import pytest

from voidfindertk.core.voids.accessors.cleaner import cleaners
from voidfindertk.datasets import spherical_cloud

# =============================================================================
# CONSTANTS
# =============================================================================

_MODULE = "voidfindertk.core.voids.accessors.cleaner.cleaners"

_PANDAS_3 = int(pd.__version__.split(".")[0]) >= 3

_CBL_AVAILABLE = cleaners._CLEANER_LIB_PATH.is_file()

# =============================================================================
# UTILS
# =============================================================================


def _fake_box(xyz):
    return SimpleNamespace(
        arr_=SimpleNamespace(x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2])
    )


# =============================================================================
# GET CLEANER
# =============================================================================


def test_get_cleaner():
    assert (
        cleaners.get_cleaner(cleaner_method="overlap")
        is cleaners._overlap_cleaner
    )
    assert cleaners.get_cleaner(cleaner_method="cbl") is cleaners._cbl_cleaner


def test_get_cleaner_invalid():
    cleaner_method = "<fake_method>"
    with pytest.raises(
        ValueError, match=f"{cleaner_method} in not a valid cleaner method"
    ):
        cleaners.get_cleaner(cleaner_method=cleaner_method)


def test_get_cleaner_keyword_only():
    with pytest.raises(TypeError):
        cleaners.get_cleaner("overlap")


# =============================================================================
# OVERLAP CLEANER
# =============================================================================


def test_overlap_cleaner():

    radius1 = np.array([30.0, 20.0, 40.0, 30.0, 20.0, 40.0, 5, 10, 2])
    centers1 = np.array(
        [
            [50.0, 50.0, 50.0],
            [60.0, 60.0, 60.0],
            [55.0, 55.0, 55.0],
            [150.0, 150.0, 150.0],
            [160.0, 160.0, 160.0],
            [155.0, 155.0, 155.0],
            [1500.0, 1500.0, 1500.0],
            [1501.0, 1501.0, 1501.0],
            [1502.0, 1502.0, 1502.0],
        ]
    )
    index = cleaners._overlap_cleaner(
        center=centers1, radius=radius1, boxsize=1510
    )
    np.testing.assert_array_equal(index, [2, 5, 7])
    np.testing.assert_array_equal(
        centers1[index],
        [
            [55.0, 55.0, 55.0],
            [155.0, 155.0, 155.0],
            [1501.0, 1501.0, 1501.0],
        ],
    )
    np.testing.assert_array_equal(radius1[index], [40.0, 40.0, 10.0])


def test_overlap_cleaner_no_overlap():
    radius2 = np.array([30.0, 30.0, 30.0])
    centers2 = np.array(
        [
            [500.0, 500.0, 500.0],
            [600.0, 600.0, 600.0],
            [700.0, 700.0, 700.0],
        ]
    )
    index2 = cleaners._overlap_cleaner(
        center=centers2, radius=radius2, boxsize=800
    )
    np.testing.assert_array_equal(index2, [0, 1, 2])


def test_overlap_cleaner_periodic_boundary():
    # Two voids close only through the periodic boundary
    centers = np.array([[2.0, 50.0, 50.0], [98.0, 50.0, 50.0]])
    radius = np.array([5.0, 3.0])
    index = cleaners._overlap_cleaner(
        center=centers, radius=radius, boxsize=100.0
    )
    np.testing.assert_array_equal(index, [0])

    # Without the periodic image they do not overlap
    index_big = cleaners._overlap_cleaner(
        center=centers, radius=radius, boxsize=1000.0
    )
    np.testing.assert_array_equal(index_big, [0, 1])


def test_overlap_cleaner_result_has_no_overlaps():
    rng = np.random.default_rng(7)
    boxsize = 100.0
    centers = rng.uniform(0, boxsize, size=(60, 3))
    radius = rng.uniform(2.0, 10.0, size=60)
    index = cleaners._overlap_cleaner(
        center=centers, radius=radius, boxsize=boxsize
    )
    assert np.all(np.diff(index) > 0)
    # The biggest void is always kept
    assert np.argmax(radius) in index
    c, r = centers[index], radius[index]
    delta = c[:, None, :] - c[None, :, :]
    delta -= boxsize * np.round(delta / boxsize)
    dist = np.linalg.norm(delta, axis=-1)
    sum_r = r[:, None] + r[None, :]
    np.fill_diagonal(dist, np.inf)
    assert np.all(dist >= sum_r)


# =============================================================================
# CBL CLEANER (MOCKED)
# =============================================================================


def test_cbl_cleaner_mock_version(tmp_path):
    parameters = {
        "center": [1, 5, 9],
        "radius": [5, 6, 8],
        "box": "BOX",
        # temp directory
        "temporal_dir_path": tmp_path,
        "clean_directory": True,
        # cbl parameters
        "ratio": 1.5,
        "initial_radius": True,
        "delta_r_min": 10.0,
        "delta_r_max": 100.0,
        "threshold": 0.2,
        "ol_crit": "density_contrast",
        "rescale": True,
        "checkoverlap": True,
    }
    directory_path = pathlib.Path("tempdir_path")
    cleaned_catalogue_path = directory_path / "cleaned_catalogue.txt"
    input_centers_path = directory_path / "input_xyz_rad.txt"
    input_tracers_path = directory_path / "input_tracers.txt"

    with mock.patch("tempfile.mkdtemp", return_value=directory_path):
        with mock.patch("shutil.rmtree") as rmtree:
            with mock.patch("numpy.linalg.norm"):
                with mock.patch(
                    f"{_MODULE}._read_cleaned_catalogue",
                    new=mock.Mock(
                        return_value=[mock.MagicMock(), mock.MagicMock()]
                    ),
                ) as rcc_mock:
                    with mock.patch.multiple(
                        _MODULE,
                        _save_xyz_tracers=mock.DEFAULT,
                        _save_r_eff_center=mock.DEFAULT,
                        _cbl_cleaner_interface=mock.DEFAULT,
                    ) as mocks:
                        cleaners._cbl_cleaner(**parameters)

    mocks["_save_xyz_tracers"].assert_called_once_with(
        box=parameters["box"], path=input_tracers_path
    )
    mocks["_save_r_eff_center"].assert_called_once_with(
        centers=parameters["center"],
        r_eff=parameters["radius"],
        path=input_centers_path,
    )
    mocks["_cbl_cleaner_interface"].assert_called_once_with(
        file_voids=input_centers_path,
        file_tracers=input_tracers_path,
        ratio=parameters["ratio"],
        initial_radius=parameters["initial_radius"],
        delta_r_min=parameters["delta_r_min"],
        delta_r_max=parameters["delta_r_max"],
        threshold=parameters["threshold"],
        output_path=cleaned_catalogue_path,
        # ol_crit = "density_contrast" => True inside function.
        ol_crit=True,
        rescale=parameters["rescale"],
        checkoverlap=parameters["checkoverlap"],
    )
    rcc_mock.assert_called_once_with(
        cleaned_catalogue_path=cleaned_catalogue_path
    )
    rmtree.assert_called_once_with(directory_path)


@pytest.mark.parametrize(
    "ol_crit, expected",
    [("density_contrast", True), ("central_density", False)],
)
@pytest.mark.parametrize("clean_directory", [True, False])
def test_cbl_cleaner_sorts_and_cleans(
    tmp_path, ol_crit, expected, clean_directory
):
    rng = np.random.default_rng(3)
    centers_in = rng.uniform(0, 100, size=(4, 3))
    radius_in = np.array([5.0, 6.0, 7.0, 8.0])
    box = _fake_box(rng.uniform(0, 100, size=(20, 3)))

    cleaned_centers = np.array(
        [[50.0, 50.0, 50.0], [1.0, 1.0, 1.0], [10.0, 0.0, 0.0]]
    )
    cleaned_radius = np.array([3.0, 1.0, 2.0])

    with mock.patch(f"{_MODULE}._cbl_cleaner_interface") as iface:
        with mock.patch(
            f"{_MODULE}._read_cleaned_catalogue",
            return_value=(cleaned_centers, cleaned_radius),
        ):
            centers, radius = cleaners._cbl_cleaner(
                centers_in,
                radius_in,
                box,
                temporal_dir_path=tmp_path,
                clean_directory=clean_directory,
                ol_crit=ol_crit,
            )

    np.testing.assert_allclose(
        centers,
        [[1.0, 1.0, 1.0], [10.0, 0.0, 0.0], [50.0, 50.0, 50.0]],
    )
    np.testing.assert_allclose(radius, [1.0, 2.0, 3.0])

    kwargs = iface.call_args.kwargs
    assert kwargs["ol_crit"] is expected
    assert kwargs["ratio"] == 1.5
    assert kwargs["threshold"] == 0.2
    assert kwargs["delta_r_min"] == 10.0
    assert kwargs["delta_r_max"] == 100.0
    assert kwargs["initial_radius"] is True
    assert kwargs["rescale"] is False
    assert kwargs["checkoverlap"] is True

    workdirs = list(tmp_path.iterdir())
    if clean_directory:
        assert workdirs == []
    else:
        assert len(workdirs) == 1
        assert workdirs[0].name.endswith(cleaners._TEMP_DIR_SUFFIX)
        files = sorted(p.name for p in workdirs[0].iterdir())
        assert files == sorted(
            [
                cleaners._INPUT_TRACERS_FILENAME,
                cleaners._INPUT_CENTERS_FILENAME,
            ]
        )
        saved = np.loadtxt(workdirs[0] / cleaners._INPUT_CENTERS_FILENAME)
        np.testing.assert_allclose(saved[:, :3], centers_in)
        np.testing.assert_allclose(saved[:, 3], radius_in)


def test_cbl_cleaner_invalid_ol_crit(tmp_path):
    with pytest.raises(ValueError, match="Not a valid overlap Criterion"):
        cleaners._cbl_cleaner(
            np.zeros((1, 3)),
            np.ones(1),
            _fake_box(np.zeros((1, 3))),
            temporal_dir_path=tmp_path,
            ol_crit="nope",
        )


def test_cbl_cleaner_interface_mock_version():
    with mock.patch("ctypes.CDLL") as mock_cdll:
        mock_clibrary = mock.Mock()
        mock_cdll.return_value = mock_clibrary
        mock_clibrary.process_catalogues = mock.Mock()

        parameters = {
            "file_voids": "voids_file.txt",
            "file_tracers": "tracers_file.txt",
            "ratio": 0.5,
            "initial_radius": True,
            "delta_r_min": 10.0,
            "delta_r_max": 100.0,
            "threshold": 0.2,
            "output_path": "output_catalogue.txt",
            "ol_crit": True,
            "rescale": True,
            "checkoverlap": True,
        }
        cleaners._cbl_cleaner_interface(**parameters)

    mock_cdll.assert_called_once_with(
        str(cleaners._CLEANER_LIB_PATH), mode=cleaners._CLEANER_LIB_MODE
    )
    assert mock_clibrary.process_catalogues.argtypes == cleaners._CBL_ARGTYPES
    assert mock_clibrary.process_catalogues.restype is None

    mock_clibrary.process_catalogues.assert_called_once_with(
        parameters["file_voids"].encode("utf-8"),
        parameters["file_tracers"].encode("utf-8"),
        parameters["ratio"],
        parameters["initial_radius"],
        mock.ANY,
        mock.ANY,
        parameters["threshold"],
        parameters["output_path"].encode("utf-8"),
        parameters["ol_crit"],
        parameters["rescale"],
        parameters["checkoverlap"],
    )
    args = mock_clibrary.process_catalogues.call_args.args
    assert isinstance(args[4], ctypes.Array)
    assert args[4][0] == 10.0
    assert args[5][0] == 100.0


# =============================================================================
# FILE HELPERS
# =============================================================================


def test_save_xyz_tracers(tmp_path):
    rng = np.random.default_rng(11)
    xyz = rng.uniform(0, 100, size=(12, 3))
    path = tmp_path / "tracers.txt"
    cleaners._save_xyz_tracers(box=_fake_box(xyz), path=path)
    loaded = np.loadtxt(path, delimiter="\t")
    assert loaded.shape == (12, 3)
    np.testing.assert_allclose(loaded, xyz)


def test_save_r_eff_center(tmp_path):
    centers = np.ones((15, 3))
    r_eff = 30.0 * np.ones((15,))
    path = tmp_path / "file.txt"
    cleaners._save_r_eff_center(centers=centers, path=path, r_eff=r_eff)
    centers_r_eff = pd.read_csv(path, sep=r"\s+", names=["x", "y", "z", "r"])

    assert centers_r_eff.shape == (15, 4)
    np.testing.assert_array_equal(centers_r_eff[["x", "y", "z"]], centers)
    np.testing.assert_array_equal(centers_r_eff["r"], r_eff)


@pytest.mark.xfail(
    condition=_PANDAS_3,
    reason=(
        "_read_cleaned_catalogue uses pd.read_csv(delim_whitespace=True), "
        "removed in pandas 3"
    ),
    strict=True,
)
def test_read_cleaned_catalogue(tmp_path):
    path = tmp_path / "cleaned.txt"
    path.write_text("1.0 2.0 3.0 10.0 0.5\n4.0 5.0 6.0 20.0 0.7\n")
    center, radius = cleaners._read_cleaned_catalogue(
        cleaned_catalogue_path=path
    )
    np.testing.assert_allclose(center, [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
    np.testing.assert_allclose(radius, [10.0, 20.0])


# =============================================================================
# REAL CBL (needs libcleaner.so)
# =============================================================================


@pytest.mark.skipif(not _CBL_AVAILABLE, reason="libcleaner.so not built")
def test_cbl_cleaner_real(build_box_with_eq_voids, tmp_path):
    rad = 30.0
    cloud = spherical_cloud.build_cloud()
    box, threshold, centers, cloud_with_voids = build_box_with_eq_voids(
        cloud=cloud, rad=rad
    )
    cbl_centers, cbl_radius = cleaners._cbl_cleaner(
        centers,
        rad * np.ones(len(centers)),
        box,
        temporal_dir_path=tmp_path,
        ol_crit="density_contrast",
        rescale=True,
    )
    assert len(cbl_centers) == len(cbl_radius)
    assert np.allclose(cbl_radius, rad, rtol=1.0)
