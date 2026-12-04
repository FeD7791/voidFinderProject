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

"""Example datasets downloaded from Google Drive."""

# =============================================================================
# IMPORTS
# =============================================================================

import pathlib
import tempfile

from ._get_datasets import FileIDs, _filenames, file_kwargs, google_download
from ..core.voids.periodic import VoidsSingle
from ..io import read_table
from ..sparkling import _sparkling_postprocessing as postprocess


def sparkling_voids(
    dataset_id=FileIDs.tracers_sparkling_s, void_id=FileIDs.voids_sparkling_s
):
    """Sparkling voids of a real simulation, as a ``VoidsSingle``.

    Downloads the tracers and the Sparkling void table and keeps only the
    centers and the radius (``extra_.radius``, copied to
    ``properties_.radius`` on construction).
    """
    with tempfile.TemporaryDirectory() as tempdir:
        workdir = pathlib.Path(tempdir)
        google_download(output_filepath=workdir, file_id=dataset_id)
        google_download(output_filepath=workdir, file_id=void_id)
        box = postprocess.tracers_to_box(workdir / _filenames(dataset_id))
        table = postprocess.read_output(workdir / _filenames(void_id))

    return VoidsSingle(
        method="BoxSparkling",
        box=box,
        centers_=table[["x", "y", "z"]].to_numpy(),
        extra_={"radius": table["radius"].to_numpy()},
    )


def get_dataset(file_id=FileIDs.fiducial_tracers_r, extract=False):
    """Download a dataset and read it as a ``Catalogue``.

    Parameters
    ----------
    file_id : str, default FileIDs.fiducial_tracers_r
        Google Drive ID of the dataset (see :class:`FileIDs`).
    extract : bool, default False
        Not used.

    Returns
    -------
    Catalogue
    """
    with tempfile.TemporaryDirectory() as tempdir:
        output = pathlib.Path(tempdir)
        google_download(output_filepath=output, file_id=file_id)
        return read_table(
            output / _filenames(file_id=file_id), **file_kwargs(file_id)
        )
