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

"""Tests for voidfindertk.environments.images."""

# =============================================================================
# IMPORTS
# =============================================================================

import hashlib
import pathlib
from unittest import mock

import attrs

import pytest

from voidfindertk.environments import images
from voidfindertk.environments.images import (
    FileImages,
    SingleImage,
    google_download,
    sha256sum,
)

# =============================================================================
# FIXTURES
# =============================================================================

_CONTENT = b"fake apptainer image\n" * 10_000
_SHA = hashlib.sha256(_CONTENT).hexdigest()


@pytest.fixture
def make_image(tmp_path):
    def _maker(sha256=_SHA, **kwargs):
        return SingleImage(
            name="demo",
            version="1.2.3",
            id="DRIVE_ID",
            sha256=sha256,
            download_dir=tmp_path,
            **kwargs,
        )

    return _maker


@pytest.fixture
def fake_download():
    """Patch gdown.download to write _CONTENT to the output path."""

    def _download(*, id, output, quiet):  # noqa: A002
        pathlib.Path(output).write_bytes(_CONTENT)

    with mock.patch.object(
        images.gdown, "download", side_effect=_download
    ) as patched:
        yield patched


# =============================================================================
# UTILS
# =============================================================================


@pytest.mark.parametrize("buffer_size", [7, 65536])
def test_sha256sum(tmp_path, buffer_size):
    path = tmp_path / "file.bin"
    path.write_bytes(_CONTENT)
    assert sha256sum(path, buffer_size=buffer_size) == _SHA


def test_sha256sum_empty_file(tmp_path):
    path = tmp_path / "empty"
    path.write_bytes(b"")
    assert sha256sum(path) == hashlib.sha256(b"").hexdigest()


def test_google_download_calls_gdown(tmp_path):
    with mock.patch.object(images.gdown, "download") as download:
        google_download(output_filepath=tmp_path / "x.sif", file_id="ABC")
    download.assert_called_once_with(
        id="ABC", output=str(tmp_path / "x.sif"), quiet=False
    )


# =============================================================================
# SingleImage
# =============================================================================


def test_single_image_properties(make_image, tmp_path):
    image = make_image(container_exe_path="/opt/x", container_python_path="/p")
    assert image.name == "demo"
    assert image.version == "1.2.3"
    assert image.id == "DRIVE_ID"
    assert image.sha256 == _SHA
    assert image.download_dir == tmp_path
    assert image.filepath == tmp_path / "demo_1.2.3.sif"
    assert image.container_exe_path == "/opt/x"
    assert image.container_python_path == "/p"


def test_single_image_optional_paths_default_none(make_image):
    image = make_image()
    assert image.container_exe_path is None
    assert image.container_python_path is None


def test_single_image_default_download_dir():
    image = SingleImage(name="n", version="v", id="i", sha256="s")
    assert image.download_dir.name == "voidfindertk"
    assert image.filepath == image.download_dir / "n_v.sif"


@pytest.mark.xfail(
    reason="download_dir is typed str | Path but a str is not converted, "
    "so building filepath fails with TypeError",
    strict=True,
)
def test_single_image_str_download_dir(tmp_path):
    image = SingleImage(
        name="n", version="v", id="i", sha256="s", download_dir=str(tmp_path)
    )
    assert image.filepath == tmp_path / "n_v.sif"


def test_sig_check(make_image):
    image = make_image()
    image.filepath.write_bytes(_CONTENT)
    assert image._sig_check() is True

    image.filepath.write_bytes(b"other content")
    assert image._sig_check(raise_on_failure=False) is False
    with pytest.raises(RuntimeError, match="sha256 check failure"):
        image._sig_check()


def test_get_image_existing_valid(make_image, capsys):
    image = make_image()
    image.filepath.write_bytes(_CONTENT)
    with mock.patch.object(images.gdown, "download") as download:
        image.get_image()
    download.assert_not_called()
    assert "Found demo_1.2.3.sif existing image" in capsys.readouterr().out


def test_get_image_existing_wrong_sum_warns(make_image):
    image = make_image()
    image.filepath.write_bytes(b"older image")
    with mock.patch.object(images.gdown, "download") as download:
        with pytest.warns(UserWarning, match="older version"):
            image.get_image()
    download.assert_not_called()
    # the existing file is left untouched
    assert image.filepath.read_bytes() == b"older image"


def test_get_image_downloads_missing(make_image, fake_download, capsys):
    image = make_image()
    image.get_image()
    fake_download.assert_called_once_with(
        id="DRIVE_ID", output=str(image.filepath), quiet=False
    )
    assert image.filepath.read_bytes() == _CONTENT
    assert "attempting to download" in capsys.readouterr().out


def test_get_image_download_with_bad_sum(make_image, fake_download):
    image = make_image(sha256="0" * 64)
    with pytest.raises(RuntimeError, match="sha256 check failure"):
        image.get_image()


# =============================================================================
# FileImages
# =============================================================================

_IMAGES = [
    "revolver_001",
    "sparkling_001",
    "zobov_001",
    "avism_001",
    "pylians_001",
    "epaillasvf_001",
    "versus_001",
    "popcorn_001",
]


def test_file_images_is_attrs():
    assert attrs.has(FileImages)


@pytest.mark.parametrize("attr", _IMAGES)
def test_file_images_catalogue(attr):
    image = getattr(FileImages, attr)
    assert isinstance(image, SingleImage)
    assert image.version == "0.0.1"
    assert attr == f"{image.name}_001"
    assert image.filepath.name == f"{image.name}_0.0.1.sif"
    assert len(image.sha256) == 64
    int(image.sha256, 16)  # valid hex digest
    # every image provides at least an executable or a python path
    assert image.container_exe_path or image.container_python_path


def test_file_images_unique():
    all_images = [getattr(FileImages, a) for a in _IMAGES]
    assert len({i.name for i in all_images}) == len(_IMAGES)
    assert len({i.sha256 for i in all_images}) == len(_IMAGES)
    assert len({i.id for i in all_images}) == len(_IMAGES)
