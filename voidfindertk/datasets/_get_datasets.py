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

# =============================================================================
# IMPORTS
# =============================================================================

import shutil

from astropy.cosmology import Planck15

import attrs

import gdown

from ..core.catalogue.cosmology import VFTKCosmology

# =============================================================================
# UTILS
# =============================================================================


@attrs.define
class FileIDs:
    """Google Drive file IDs of the available datasets."""

    fiducial_tracers_r = "1s0WNZfMtpQh8MfgPpoTRKdKERKb2MnQO"
    tracers_sparkling_s = "1YAmgBWU4Yyb2S8iU2P17RPQOKsYRkG3B"
    voids_sparkling_s = "1TQv_hwDH6Hi5Qi3a4tCMGEvBzyEC6jdT"


def _filenames(file_id):
    filenames = {
        FileIDs.fiducial_tracers_r: "tracers.csv",
        FileIDs.tracers_sparkling_s: "tracers.dat",
        FileIDs.voids_sparkling_s: "voids.dat",
    }
    return filenames[file_id]


def file_kwargs(file_id):
    """Reading options of a dataset.

    Parameters
    ----------
    file_id : str
        One of the :class:`FileIDs`.

    Returns
    -------
    dict
        Keyword arguments to read the file (e.g. with ``read_table``) or, for
        the Sparkling void table, Sparkling options.

    Raises
    ------
    KeyError
        If ``file_id`` is unknown.
    """
    files_kwargs = {
        # fiducial_tracers.csv
        FileIDs.fiducial_tracers_r: {
            "skiprows": 1,
            "usecols": [1, 2, 3, 4, 5, 6],
            "sep": ",",
            "names": ["x", "y", "z", "vx", "vy", "vz"],
            "name": "fiducial_tracers",
            "cosmo": VFTKCosmology.from_astropy(Planck15),
        },
        # sparkling: tracers.dat
        FileIDs.tracers_sparkling_s: {
            "skiprows": 1,
            "usecols": [1, 2, 3, 4, 5, 6],
            "sep": ",",
            "names": ["x", "y", "z", "vx", "vy", "vz"],
        },
        # sparkling: voids.dat
        FileIDs.voids_sparkling_s: {
            "omp_cores": 4,
            "maxradiussearch": 200,
            "deltathreshold": -0.8,
            "workdir": None,
            "writeprofiles": 0,
            "run_work_dir": "sparkling_s",
        },
    }

    return files_kwargs[file_id]


def google_download(output_filepath, file_id):
    """Downloads File to output_filepath.

    output_filepath : pathlib.Path
        Directory to save the file
    """
    gdown.download(
        id=file_id,
        output=str(output_filepath / _filenames(file_id=file_id)),
        quiet=False,
    )


def extract(input_filepath, output_filepath):
    """Extracts compressed data."""
    shutil.unpack_archive(str(input_filepath), str(output_filepath))
