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

import pathlib
from unittest.mock import MagicMock, patch

import pytest

from voidfindertk.core.catalogue.cosmology import VFTKCosmology
from voidfindertk.datasets._get_datasets import FileIDs, file_kwargs
from voidfindertk.datasets.datasets import get_dataset, sparkling_voids

# =============================================================================
# CONSTANTS — paths used to patch names where they are imported, not defined
# =============================================================================

_MOD = "voidfindertk.datasets.datasets"
_PATCH_DOWNLOAD = f"{_MOD}.google_download"
_PATCH_READ_TABLE = f"{_MOD}.read_table"
_PATCH_BOX_SPARKLING = f"{_MOD}.BoxSparkling"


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

    google_download and BoxSparkling are mocked to avoid any network
    access or execution of the sparkling binary.
    """

    # ------------------------------------------------------------------
    # download behaviour
    # ------------------------------------------------------------------

    def test_calls_google_download_twice(self):
        """sparkling_voids must download tracers file and voids file."""
        with (
            patch(_PATCH_DOWNLOAD) as mock_dl,
            patch(_PATCH_BOX_SPARKLING) as mock_sp,
        ):
            mock_sp.return_value.build_from_existing_files.return_value = (
                MagicMock()
            )
            sparkling_voids()
            assert mock_dl.call_count == 2

    def test_first_download_uses_tracers_dataset_id(self):
        """The first call to google_download must use the tracers file ID."""
        with (
            patch(_PATCH_DOWNLOAD) as mock_dl,
            patch(_PATCH_BOX_SPARKLING) as mock_sp,
        ):
            mock_sp.return_value.build_from_existing_files.return_value = (
                MagicMock()
            )
            sparkling_voids()
            first = mock_dl.call_args_list[0].kwargs
            assert first["file_id"] == FileIDs.tracers_sparkling_s

    def test_second_download_uses_voids_void_id(self):
        """The second call to google_download must use the voids file ID."""
        with (
            patch(_PATCH_DOWNLOAD) as mock_dl,
            patch(_PATCH_BOX_SPARKLING) as mock_sp,
        ):
            mock_sp.return_value.build_from_existing_files.return_value = (
                MagicMock()
            )
            sparkling_voids()
            second = mock_dl.call_args_list[1].kwargs
            assert second["file_id"] == FileIDs.voids_sparkling_s

    def test_both_downloads_use_the_same_workdir(self):
        """Tracers and voids must land in the same directory so that
        BoxSparkling can find both files."""
        with (
            patch(_PATCH_DOWNLOAD) as mock_dl,
            patch(_PATCH_BOX_SPARKLING) as mock_sp,
        ):
            mock_sp.return_value.build_from_existing_files.return_value = (
                MagicMock()
            )
            sparkling_voids()
            path_0 = mock_dl.call_args_list[0].kwargs["output_filepath"]
            path_1 = mock_dl.call_args_list[1].kwargs["output_filepath"]
            assert path_0 == path_1

    def test_download_output_filepath_is_pathlib_path(self):
        """output_filepath must be a pathlib.Path for both downloads."""
        with (
            patch(_PATCH_DOWNLOAD) as mock_dl,
            patch(_PATCH_BOX_SPARKLING) as mock_sp,
        ):
            mock_sp.return_value.build_from_existing_files.return_value = (
                MagicMock()
            )
            sparkling_voids()
            for c in mock_dl.call_args_list:
                assert isinstance(c.kwargs["output_filepath"], pathlib.Path)

    def test_workdir_name_matches_run_work_dir(self):
        """The directory name used for downloads must equal run_work_dir
        from file_kwargs (i.e. 'sparkling_s')."""
        expected_name = file_kwargs(FileIDs.voids_sparkling_s)["run_work_dir"]
        with (
            patch(_PATCH_DOWNLOAD) as mock_dl,
            patch(_PATCH_BOX_SPARKLING) as mock_sp,
        ):
            mock_sp.return_value.build_from_existing_files.return_value = (
                MagicMock()
            )
            sparkling_voids()
            path = mock_dl.call_args_list[0].kwargs["output_filepath"]
            assert path.name == expected_name

    def test_workdir_exists_at_download_time(self):
        """mkdir must be called before google_download so the directory
        exists when gdown tries to write into it."""
        dirs_at_call_time = []

        def _check(**kwargs):
            dirs_at_call_time.append(kwargs["output_filepath"].exists())

        with (
            patch(_PATCH_DOWNLOAD, side_effect=_check),
            patch(_PATCH_BOX_SPARKLING) as mock_sp,
        ):
            mock_sp.return_value.build_from_existing_files.return_value = (
                MagicMock()
            )
            sparkling_voids()

        assert all(
            dirs_at_call_time
        ), "workdir must exist before google_download is called"

    # ------------------------------------------------------------------
    # BoxSparkling usage
    # ------------------------------------------------------------------

    def test_box_sparkling_instantiated_once(self):
        with patch(_PATCH_DOWNLOAD), patch(_PATCH_BOX_SPARKLING) as mock_sp:
            mock_sp.return_value.build_from_existing_files.return_value = (
                MagicMock()
            )
            sparkling_voids()
            assert mock_sp.call_count == 1

    def test_box_sparkling_receives_non_none_workdir(self):
        """workdir in file_kwargs is None by default; sparkling_voids must
        overwrite it with the actual tempdir path before instantiating."""
        with patch(_PATCH_DOWNLOAD), patch(_PATCH_BOX_SPARKLING) as mock_sp:
            mock_sp.return_value.build_from_existing_files.return_value = (
                MagicMock()
            )
            sparkling_voids()
            init_kwargs = mock_sp.call_args.kwargs
            assert init_kwargs.get("workdir") is not None

    def test_box_sparkling_has_run_work_dir_kwarg(self):
        with patch(_PATCH_DOWNLOAD), patch(_PATCH_BOX_SPARKLING) as mock_sp:
            mock_sp.return_value.build_from_existing_files.return_value = (
                MagicMock()
            )
            sparkling_voids()
            init_kwargs = mock_sp.call_args.kwargs
            assert "run_work_dir" in init_kwargs
            assert init_kwargs["run_work_dir"] == "sparkling_s"

    # ------------------------------------------------------------------
    # build_from_existing_files
    # ------------------------------------------------------------------

    def test_build_from_existing_files_called_with_to_pickle_false(self):
        """to_pickle=False is mandatory: returning a Voids object without
        writing it to disk is the expected contract of sparkling_voids."""
        with patch(_PATCH_DOWNLOAD), patch(_PATCH_BOX_SPARKLING) as mock_sp:
            mock_instance = mock_sp.return_value
            mock_instance.build_from_existing_files.return_value = MagicMock()
            sparkling_voids()
            mock_instance.build_from_existing_files.assert_called_once_with(
                to_pickle=False
            )

    def test_returns_build_from_existing_files_result(self):
        """sparkling_voids must propagate the Voids object produced by
        build_from_existing_files without modification."""
        sentinel = MagicMock(name="voids_sentinel")
        with patch(_PATCH_DOWNLOAD), patch(_PATCH_BOX_SPARKLING) as mock_sp:
            mock_sp.return_value.build_from_existing_files.return_value = (
                sentinel
            )
            result = sparkling_voids()
        assert result is sentinel

    # ------------------------------------------------------------------
    # tempdir lifecycle
    # ------------------------------------------------------------------

    def test_tempdir_does_not_persist_after_return(self):
        """The TemporaryDirectory context manager must delete everything
        (including the sparkling_s subdirectory) once the function exits."""
        captured = {}

        def _capture(**kwargs):
            # workdir = tempdir/sparkling_s; .parent = tempdir
            captured["tempdir"] = kwargs["output_filepath"].parent

        with (
            patch(_PATCH_DOWNLOAD, side_effect=_capture),
            patch(_PATCH_BOX_SPARKLING) as mock_sp,
        ):
            mock_sp.return_value.build_from_existing_files.return_value = (
                MagicMock()
            )
            sparkling_voids()

        assert not captured["tempdir"].exists()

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
        with (
            patch(_PATCH_DOWNLOAD) as mock_dl,
            patch(_PATCH_BOX_SPARKLING) as mock_sp,
        ):
            mock_sp.return_value.build_from_existing_files.return_value = (
                MagicMock()
            )
            sparkling_voids(dataset_id=dataset_id, void_id=void_id)
            assert mock_dl.call_args_list[0].kwargs["file_id"] == dataset_id
            assert mock_dl.call_args_list[1].kwargs["file_id"] == void_id
