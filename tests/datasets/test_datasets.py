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

"""Tests for voidfindertk.datasets.datasets (sparkling_voids, get_dataset)."""

# =============================================================================
# IMPORTS
# =============================================================================

import contextlib
import pathlib
from unittest.mock import MagicMock, patch

import numpy as np

import pandas as pd

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.core.catalogue.cosmology import VFTKCosmology
from voidfindertk.core.voids.periodic import VoidsSingle
from voidfindertk.datasets import datasets as datasets_mod
from voidfindertk.datasets._get_datasets import (
    FileIDs,
    _filenames,
    file_kwargs,
)
from voidfindertk.datasets.datasets import get_dataset, sparkling_voids

# =============================================================================
# CONSTANTS — paths used to patch names where they are imported, not defined
# =============================================================================

_MOD = "voidfindertk.datasets.datasets"
_PATCH_DOWNLOAD = f"{_MOD}.google_download"
_PATCH_READ_TABLE = f"{_MOD}.read_table"


# =============================================================================
# file_kwargs — pure-function tests (no I/O, no mocking needed)
# =============================================================================


class TestFileKwargs:
    """Validate the keyword-argument dicts produced by file_kwargs.

    These tests are intentionally isolated from any network or file system
    access; they assert only that the helper returns the right structure so
    that get_dataset and sparkling_voids can call read_table / BoxSparkling
    with the expected arguments.
    """

    # ------------------------------------------------------------------
    # fiducial_tracers_r
    # ------------------------------------------------------------------

    def test_fiducial_tracers_has_cosmo_key(self):
        """read_table expects 'cosmo', not 'signature_cosmo'."""
        kwargs = file_kwargs(FileIDs.fiducial_tracers_r)
        assert "cosmo" in kwargs

    def test_fiducial_tracers_no_legacy_signature_cosmo_key(self):
        """The old 'signature_cosmo' key must not appear in the dict."""
        kwargs = file_kwargs(FileIDs.fiducial_tracers_r)
        assert "signature_cosmo" not in kwargs

    def test_fiducial_tracers_cosmo_is_vftk_cosmology(self):
        """The cosmo value must be a VFTKCosmology instance so that
        read_table's isinstance validator doesn't reject it."""
        kwargs = file_kwargs(FileIDs.fiducial_tracers_r)
        assert isinstance(kwargs["cosmo"], VFTKCosmology)

    def test_fiducial_tracers_name(self):
        kwargs = file_kwargs(FileIDs.fiducial_tracers_r)
        assert kwargs["name"] == "fiducial_tracers"

    @pytest.mark.parametrize("key", ["skiprows", "usecols", "sep", "names"])
    def test_fiducial_tracers_has_read_table_keys(self, key):
        """All keys needed by pd.read_table must be present."""
        kwargs = file_kwargs(FileIDs.fiducial_tracers_r)
        assert key in kwargs

    def test_fiducial_tracers_usecols(self):
        kwargs = file_kwargs(FileIDs.fiducial_tracers_r)
        assert kwargs["usecols"] == [1, 2, 3, 4, 5, 6]

    def test_fiducial_tracers_names(self):
        kwargs = file_kwargs(FileIDs.fiducial_tracers_r)
        assert kwargs["names"] == ["x", "y", "z", "vx", "vy", "vz"]

    # ------------------------------------------------------------------
    # voids_sparkling_s
    # ------------------------------------------------------------------

    def test_voids_sparkling_has_run_work_dir(self):
        kwargs = file_kwargs(FileIDs.voids_sparkling_s)
        assert "run_work_dir" in kwargs

    def test_voids_sparkling_run_work_dir_value(self):
        kwargs = file_kwargs(FileIDs.voids_sparkling_s)
        assert kwargs["run_work_dir"] == "sparkling_s"

    def test_voids_sparkling_workdir_is_none_by_default(self):
        """workdir starts as None; sparkling_voids overwrites it at runtime."""
        kwargs = file_kwargs(FileIDs.voids_sparkling_s)
        assert kwargs["workdir"] is None

    @pytest.mark.parametrize(
        "key",
        ["omp_cores", "maxradiussearch", "deltathreshold", "writeprofiles"],
    )
    def test_voids_sparkling_has_box_sparkling_keys(self, key):
        """All BoxSparkling constructor keys must be present."""
        kwargs = file_kwargs(FileIDs.voids_sparkling_s)
        assert key in kwargs


# =============================================================================
# get_dataset
# =============================================================================


class TestGetDataset:
    """Unit tests for datasets.get_dataset.

    google_download and read_table are mocked throughout so that tests
    run without a network connection and without touching the filesystem
    beyond the internal TemporaryDirectory.
    """

    def test_calls_google_download_exactly_once(self):
        """get_dataset fetches a single file; no extra downloads allowed."""
        with (
            patch(_PATCH_DOWNLOAD) as mock_dl,
            patch(_PATCH_READ_TABLE) as mock_rt,
        ):
            mock_rt.return_value = MagicMock()
            get_dataset()
            assert mock_dl.call_count == 1

    def test_default_file_id_is_fiducial_tracers(self):
        """Without arguments get_dataset uses FileIDs.fiducial_tracers_r."""
        with (
            patch(_PATCH_DOWNLOAD) as mock_dl,
            patch(_PATCH_READ_TABLE) as mock_rt,
        ):
            mock_rt.return_value = MagicMock()
            get_dataset()
            assert (
                mock_dl.call_args.kwargs["file_id"]
                == FileIDs.fiducial_tracers_r
            )

    @pytest.mark.parametrize("file_id", [FileIDs.fiducial_tracers_r])
    def test_explicit_file_id_forwarded_to_download(self, file_id):
        """The file_id passed by the caller must reach google_download."""
        with (
            patch(_PATCH_DOWNLOAD) as mock_dl,
            patch(_PATCH_READ_TABLE) as mock_rt,
        ):
            mock_rt.return_value = MagicMock()
            get_dataset(file_id=file_id)
            assert mock_dl.call_args.kwargs["file_id"] == file_id

    def test_output_filepath_passed_to_download_is_path(self):
        """google_download must receive a pathlib.Path, not a plain string."""
        with (
            patch(_PATCH_DOWNLOAD) as mock_dl,
            patch(_PATCH_READ_TABLE) as mock_rt,
        ):
            mock_rt.return_value = MagicMock()
            get_dataset()
            assert isinstance(
                mock_dl.call_args.kwargs["output_filepath"], pathlib.Path
            )

    def test_read_table_called_exactly_once(self):
        with patch(_PATCH_DOWNLOAD), patch(_PATCH_READ_TABLE) as mock_rt:
            mock_rt.return_value = MagicMock()
            get_dataset()
            assert mock_rt.call_count == 1

    def test_returns_read_table_result(self):
        """get_dataset must propagate whatever read_table returns."""
        sentinel = MagicMock(name="catalogue_sentinel")
        with patch(_PATCH_DOWNLOAD), patch(_PATCH_READ_TABLE) as mock_rt:
            mock_rt.return_value = sentinel
            result = get_dataset()
        assert result is sentinel

    def test_tempdir_does_not_persist_after_return(self):
        """The TemporaryDirectory context manager must clean up on exit."""
        captured = {}

        def _capture(**kwargs):
            captured["path"] = kwargs["output_filepath"]

        with (
            patch(_PATCH_DOWNLOAD, side_effect=_capture),
            patch(_PATCH_READ_TABLE) as mock_rt,
        ):
            mock_rt.return_value = MagicMock()
            get_dataset()

        assert not captured["path"].exists()

    def test_read_table_receives_path_inside_tempdir(self):
        """The first positional arg to read_table must be a Path that was
        inside the temporary directory (now deleted after the call)."""
        captured_path = {}

        def _capture_rt(path, **_):
            captured_path["p"] = path
            return MagicMock()

        with (
            patch(_PATCH_DOWNLOAD),
            patch(_PATCH_READ_TABLE, side_effect=_capture_rt),
        ):
            get_dataset()

        # Path was inside a temp dir; that dir no longer exists
        assert isinstance(captured_path["p"], pathlib.Path)
        assert not captured_path["p"].exists()


# =============================================================================
# sparkling_voids
# =============================================================================


class TestSparklingVoids:
    """Unit tests for datasets.sparkling_voids.

    google_download and the sparkling postprocessing readers are mocked to
    avoid any network access.
    """

    @staticmethod
    def _box():
        rng = np.random.default_rng(0)
        xyz = rng.uniform(0, 100, (50, 3))
        return Box(
            size=100.0,
            x=xyz[:, 0],
            y=xyz[:, 1],
            z=xyz[:, 2],
            vx=None,
            vy=None,
            vz=None,
            mass=None,
        )

    @staticmethod
    def _table():
        return pd.DataFrame(
            {
                "x": [10.0, 50.0],
                "y": [20.0, 60.0],
                "z": [30.0, 70.0],
                "radius": [5.0, 8.0],
            }
        )

    @contextlib.contextmanager
    def _mocked(self, download_side_effect=None):
        with (
            patch(_PATCH_DOWNLOAD, side_effect=download_side_effect) as dl,
            patch.object(
                datasets_mod.postprocess,
                "tracers_to_box",
                return_value=self._box(),
            ) as to_box,
            patch.object(
                datasets_mod.postprocess,
                "read_output",
                return_value=self._table(),
            ) as read_output,
        ):
            yield dl, to_box, read_output

    # ------------------------------------------------------------------
    # download behaviour
    # ------------------------------------------------------------------

    def test_calls_google_download_twice(self):
        """sparkling_voids must download tracers file and voids file."""
        with self._mocked() as (dl, _, _):
            sparkling_voids()
        assert dl.call_count == 2

    def test_first_download_uses_tracers_dataset_id(self):
        with self._mocked() as (dl, _, _):
            sparkling_voids()
        assert dl.call_args_list[0].kwargs["file_id"] == (
            FileIDs.tracers_sparkling_s
        )

    def test_second_download_uses_voids_void_id(self):
        with self._mocked() as (dl, _, _):
            sparkling_voids()
        assert dl.call_args_list[1].kwargs["file_id"] == (
            FileIDs.voids_sparkling_s
        )

    def test_both_downloads_use_the_same_workdir(self):
        """Tracers and voids must land in the same directory."""
        with self._mocked() as (dl, _, _):
            sparkling_voids()
        path_0 = dl.call_args_list[0].kwargs["output_filepath"]
        path_1 = dl.call_args_list[1].kwargs["output_filepath"]
        assert path_0 == path_1

    def test_download_output_filepath_is_pathlib_path(self):
        with self._mocked() as (dl, _, _):
            sparkling_voids()
        for c in dl.call_args_list:
            assert isinstance(c.kwargs["output_filepath"], pathlib.Path)

    def test_workdir_exists_at_download_time(self):
        """The directory must exist when gdown writes into it."""
        dirs_at_call_time = []

        def _check(**kwargs):
            dirs_at_call_time.append(kwargs["output_filepath"].exists())

        with self._mocked(download_side_effect=_check):
            sparkling_voids()

        assert dirs_at_call_time and all(dirs_at_call_time)

    # ------------------------------------------------------------------
    # reading the downloaded files
    # ------------------------------------------------------------------

    def test_reads_the_downloaded_files(self):
        with self._mocked() as (dl, to_box, read_output):
            sparkling_voids()
        workdir = dl.call_args_list[0].kwargs["output_filepath"]
        to_box.assert_called_once_with(
            workdir / _filenames(FileIDs.tracers_sparkling_s)
        )
        read_output.assert_called_once_with(
            workdir / _filenames(FileIDs.voids_sparkling_s)
        )

    def test_returns_voids_single_with_centers_and_radius(self):
        with self._mocked():
            voids = sparkling_voids()
        assert isinstance(voids, VoidsSingle)
        assert voids.method == "BoxSparkling"
        assert len(voids) == 2
        np.testing.assert_allclose(
            np.asarray(voids.centers_), self._table()[["x", "y", "z"]]
        )
        np.testing.assert_allclose(voids.extra_.radius, [5.0, 8.0])
        np.testing.assert_allclose(
            np.asarray(voids.properties_.radius), [5.0, 8.0]
        )

    # ------------------------------------------------------------------
    # tempdir lifecycle
    # ------------------------------------------------------------------

    def test_tempdir_does_not_persist_after_return(self):
        """The temporary directory is deleted once the function exits."""
        captured = {}

        def _capture(**kwargs):
            captured["workdir"] = kwargs["output_filepath"]

        with self._mocked(download_side_effect=_capture):
            sparkling_voids()

        assert not captured["workdir"].exists()

    # ------------------------------------------------------------------
    # Custom ids propagation
    # ------------------------------------------------------------------

    @pytest.mark.parametrize(
        "dataset_id, void_id",
        [
            (FileIDs.tracers_sparkling_s, FileIDs.voids_sparkling_s),
        ],
    )
    def test_custom_ids_propagated_to_downloads(self, dataset_id, void_id):
        """Explicit dataset_id/void_id must reach google_download in order."""
        with self._mocked() as (dl, _, _):
            sparkling_voids(dataset_id=dataset_id, void_id=void_id)
        assert dl.call_args_list[0].kwargs["file_id"] == dataset_id
        assert dl.call_args_list[1].kwargs["file_id"] == void_id
