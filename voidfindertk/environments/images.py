#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved

# =============================================================================
# IMPORTS
# =============================================================================

import pathlib
from types import SimpleNamespace
import warnings


import attrs

import gdown

from platformdirs import user_cache_dir


from .images_manager import _sig_check


# =============================================================================
# UTILS
# =============================================================================

def google_download(output_filepath, file_id):
    """Downloads File to output_filepath"""
    output_filepath = str(output_filepath)
    gdown.download(
        id=file_id, output=output_filepath, quiet=False)


# =============================================================================
# MANAGE IMAGES
# =============================================================================


@attrs.define
class SingleImage:
    _name:str = attrs.field()
    _version:str = attrs.field()
    _id:str = attrs.field()
    _sha256:str = attrs.field()



    _filepath:pathlib.Path = attrs.field(init=False)

    _container_exe_path:str | SimpleNamespace = attrs.field(default=None)
    _container_python_path:str = attrs.field(default=None)
    _download_dir:str | pathlib.Path = attrs.field(
        default=pathlib.Path(user_cache_dir("voidfindertk"))
    )

    @property
    def name(self):
        return self._name
    @property
    def version(self):
        return self._version
    @property
    def id(self):
        return self._id
    @property
    def sha256(self):
        return self._sha256
    @property
    def download_dir(self):
        return self._download_dir
    @property
    def filepath(self):
        return self._filepath
    @property
    def container_exe_path(self):
        return self._container_exe_path
    @property
    def container_python_path(self):
        return self._container_python_path

    def __attrs_post_init__(self):
        self._filepath = self._download_dir / f"{self._name}_{self._version}.sif"


    def _sig_check(self, raise_on_failure=True):
        _sig_check(
            filename=self._filepath,
            sig=self._sha256,
            raise_on_failure=raise_on_failure
        )

    def _fetch_image(self):
        google_download(
            output_filepath=self._filepath,
            file_id=self._id
        )

    def get_image(self):
        if self._filepath.is_file():
            print(f"Found {self._filepath.name} existing image")

            if self._sig_check(raise_on_failure=False):
                warnings.warn(
                    "File available is an older version or different one!"
                )
        elif not self._filepath.is_file():
            print("File not found, attempting to download ...")
            self._fetch_image()
            self._sig_check()


@attrs.define
class FileImages:
    revolver_001 = SingleImage(
        name="revolver",
        version="0.0.1",
        id="15YZqggL0pGRGgjVG7P0GVWh9lMN10yK-",
        sha256="9ed754377e25a1eac8fc67aa8f561737f480b79e39ff18d42056fb7f35a5b7e2",
        container_exe_path="/opt/Revolver",
        container_python_path="/opt/python/bin/"
    )

    sparkling_001 = SingleImage(
        name="sparkling",
        version="0.0.1",
        id="1iIb34MtQaMnRvR-GkaIveGEGnO4waaKv",
        sha256="4b1c62bd6689be60cfbfd7162b8a26157b673673c29882edef54afd1f9746c79",
        container_exe_path="/opt/Sparkling/build"
    )


