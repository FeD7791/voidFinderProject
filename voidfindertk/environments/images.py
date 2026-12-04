#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

"""Container images used by the Apptainer environment."""

# =============================================================================
# IMPORTS
# =============================================================================

import hashlib
import pathlib
import warnings
from types import SimpleNamespace

import attrs

import gdown

from platformdirs import user_cache_dir

# =============================================================================
# UTILS
# =============================================================================


def google_download(output_filepath, file_id):
    """Downloads File to output_filepath."""
    output_filepath = str(output_filepath)
    gdown.download(id=file_id, output=output_filepath, quiet=False)


def sha256sum(filepath, buffer_size=65536):
    """Sha256 hex digest of a file."""
    hash_ = hashlib.sha256()
    with open(filepath, "rb") as f:
        for data in iter(lambda: f.read(buffer_size), b""):
            hash_.update(data)
    return hash_.hexdigest()


# =============================================================================
# MANAGE IMAGES
# =============================================================================


@attrs.define
class SingleImage:
    """An Apptainer image file that can be downloaded and verified.

    The image is stored as ``<download_dir>/<name>_<version>.sif``.

    Parameters
    ----------
    name : str
        Image name.
    version : str
        Image version.
    id : str
        Google Drive file id used to download the image.
    sha256 : str
        Expected sha256 hex digest of the image file.
    container_exe_path : str, optional
        Directory of the executables inside the container.
    container_python_path : str, optional
        Directory of the python interpreter inside the container.
    download_dir : str or pathlib.Path, optional
        Directory where the image is stored. Defaults to the user cache
        directory of ``voidfindertk``.
    """

    _name: str = attrs.field()
    _version: str = attrs.field()
    _id: str = attrs.field()
    _sha256: str = attrs.field()

    _filepath: pathlib.Path = attrs.field(init=False)

    _container_exe_path: str | SimpleNamespace = attrs.field(default=None)
    _container_python_path: str = attrs.field(default=None)
    _download_dir: str | pathlib.Path = attrs.field(
        default=pathlib.Path(user_cache_dir("voidfindertk"))
    )

    @property
    def name(self):
        """Return the ``name`` attribute."""
        return self._name

    @property
    def version(self):
        """Return the ``version`` attribute."""
        return self._version

    @property
    def id(self):  # noqa: A003
        """Return the ``id`` attribute."""
        return self._id

    @property
    def sha256(self):
        """Return the ``sha256`` attribute."""
        return self._sha256

    @property
    def download_dir(self):
        """Return the ``download_dir`` attribute."""
        return self._download_dir

    @property
    def filepath(self):
        """Return the ``filepath`` attribute."""
        return self._filepath

    @property
    def container_exe_path(self):
        """Return the ``container_exe_path`` attribute."""
        return self._container_exe_path

    @property
    def container_python_path(self):
        """Return the ``container_python_path`` attribute."""
        return self._container_python_path

    def __attrs_post_init__(self):
        """Finish the initialization after the attrs ``__init__``."""
        self._filepath = (
            self._download_dir / f"{self._name}_{self._version}.sif"
        )

    def _sig_check(self, raise_on_failure=True):
        """Check the sha256 of the image file."""
        file_sum = sha256sum(self._filepath)
        if file_sum != self._sha256 and raise_on_failure:
            raise RuntimeError(
                f"sha256 check failure for '{self._filepath}'\n"
                f"\texpected sum: '{self._sha256}'\n"
                f"\tcomputed sum: '{file_sum}'"
            )
        return file_sum == self._sha256

    def _fetch_image(self):
        google_download(output_filepath=self._filepath, file_id=self._id)

    def get_image(self):
        """Make sure the image file is available locally.

        If the file exists, its sha256 is checked and a warning is issued
        on mismatch. Otherwise the image is downloaded and its sha256 is
        checked.

        Raises
        ------
        RuntimeError
            If a downloaded image fails the sha256 check.
        """
        if self._filepath.is_file():
            print(f"Found {self._filepath.name} existing image")

            if not self._sig_check(raise_on_failure=False):
                warnings.warn(
                    "File available is an older version or different one!"
                )
        elif not self._filepath.is_file():
            print("File not found, attempting to download ...")
            self._fetch_image()
            self._sig_check()


@attrs.define
class FileImages:
    """Catalogue of the available void finder images."""

    revolver_001 = SingleImage(
        name="revolver",
        version="0.0.1",
        id="15YZqggL0pGRGgjVG7P0GVWh9lMN10yK-",
        sha256="9ed754377e25a1eac8fc67aa8f561737f480b79e39ff18d42056fb7f35a5b7e2",  # noqa: E501
        container_exe_path="/opt/Revolver",
        container_python_path="/opt/python/bin/",
    )

    sparkling_001 = SingleImage(
        name="sparkling",
        version="0.0.1",
        id="1iIb34MtQaMnRvR-GkaIveGEGnO4waaKv",
        sha256="6edec28ece4c15974e777a0fb4e3c98db0df58c8fef80eca644517c051361965",  # noqa: E501
        container_exe_path="/opt/Sparkling/build",
    )

    zobov_001 = SingleImage(
        name="zobov",
        version="0.0.1",
        id="12uJI6oJgPPg7jviUxc_sWFUlTLV1NpqP",
        sha256="4cc33f3ffb8400167a126ac1f83c0765b413381136fefaff0e3882cceac54524",  # noqa: E501
        container_exe_path="/opt/zobov/bin",
    )

    avism_001 = SingleImage(
        name="avism",
        version="0.0.1",
        id="1i4EaNqtt-79nBXqOjimHzPx53ilP0MfO",
        sha256="b7599ff61b2269fdb15090a0df07750bab2a07853ddd0f03093b024a0be242f0",  # noqa: E501
        container_exe_path="/opt/avism/build",
    )

    pylians_001 = SingleImage(
        name="pylians",
        version="0.0.1",
        id="14pw2KJelY9HzFRjQ4N9V2mEdslicpjkv",
        sha256="5a824718a7a5c3a0e7d23269219a4fad298fd5be430cb50bdc4572f5d8cf9b00",  # noqa: E501
        container_exe_path="/opt/python/bin",
    )

    epaillasvf_001 = SingleImage(
        name="epaillasvf",
        version="0.0.1",
        id="1kiSxIp8rhIqezycN1hF-Z8FhWm-0v7Yq",
        sha256="f3c9390374a4c4f9ceefd2b18cb1ffc0f00cd6645bf2c6303a8d9b2b595cbdec",  # noqa: E501
        container_python_path="/opt/python/bin/",
    )

    versus_001 = SingleImage(
        name="versus",
        version="0.0.1",
        id="1zKO01y1xXmCBzLHxRFY3xer1Gkd8RNJ3",
        sha256="63369c5e88bdddfde1d6946abf30de1c9d0df1dd8a42b93f9eba872f9acd038f",  # noqa: E501
        container_python_path="/opt/python/bin/",
    )

    popcorn_001 = SingleImage(
        name="popcorn",
        version="0.0.1",
        id="1BDn0Q0sB9tMelR6xxgjJrIhLGwNO2sFn",
        sha256="b159d41d35e900f2d68b03723499539a356c7d56ff28080d30bc6254a856ecb5",  # noqa: E501
        container_exe_path="/opt/popcorn",
    )
