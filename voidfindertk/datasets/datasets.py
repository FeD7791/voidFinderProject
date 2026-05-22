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

import pathlib
import tempfile

from ._get_datasets import google_download, FileIDs, file_kwargs

from voidfindertk.io import read_table
from voidfindertk.sparkling import BoxSparkling

def sparkling_voids(
        dataset_id=FileIDs.tracers_sparkling_s,
        void_id=FileIDs.voids_sparkling_s
        ):
    with tempfile.TemporaryDirectory() as tempdir:

        void_catalog_kwargs = file_kwargs(
            file_id=void_id
        )

        void_catalog_kwargs["workdir"] = tempdir

        tracers_catalog = pathlib.Path(tempdir) / void_catalog_kwargs[
            "run_work_dir"] / "tracers.dat"
        voids_catalog = pathlib.Path(tempdir) / void_catalog_kwargs[
            "run_work_dir"] / "voids.dat"

        sparkling = BoxSparkling(**void_catalog_kwargs)
        
        google_download(output_filepath=tracers_catalog, file_id=dataset_id)
        google_download(output_filepath=voids_catalog, file_id=void_id)

        return sparkling.build_from_existing_files(to_pickle=False)
    

def get_dataset(file_id=FileIDs.fiducial_tracers_r):
    with tempfile.TemporaryDirectory() as tempdir:
        output = pathlib.Path(tempdir) / "tracers.csv"
        google_download(output_filepath=output, file_id=file_id)
        return read_table(output, **file_kwargs(file_id)).data