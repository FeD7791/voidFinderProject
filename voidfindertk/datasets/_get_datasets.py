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

import attrs

import gdown



# =============================================================================
# UTILS
# =============================================================================

@attrs.define
class FileIDs:
    fiducial_tracers_r = "1s0WNZfMtpQh8MfgPpoTRKdKERKb2MnQO"
    tracers_sparkling_s = "1YAmgBWU4Yyb2S8iU2P17RPQOKsYRkG3B"
    voids_sparkling_s = "1TQv_hwDH6Hi5Qi3a4tCMGEvBzyEC6jdT"


def file_kwargs(file_id):

    files_kwargs = {
        # fiducial_tracers.csv
        FileIDs.fiducial_tracers_r : {
        "skiprows": 1,
        "usecols": [1, 2, 3, 4, 5, 6],
        "sep": ",",
        "names": ["x", "y", "z", "vx", "vy", "vz"],},

        # sparkling: tracers.dat
        FileIDs.tracers_sparkling_s: {
        "skiprows": 1,
        "usecols": [1, 2, 3, 4, 5, 6],
        "sep": ",",
        "names": ["x", "y", "z", "vx", "vy", "vz"],
        },
        
        # sparkling: voids.dat
        FileIDs.voids_sparkling_s: {
        "omp_cores":4,
        "maxradiussearch":200,
        "deltathreshold":-0.8,
        "workdir":None,
        "writeprofiles":0,
        "run_work_dir":f"sparkling_s"
        }
    }
    return files_kwargs[file_id]



def google_download(output_filepath, file_id):
    """Downloads File to output_filepath"""
    output_filepath = str(output_filepath)
    gdown.download(
        id=file_id, output=output_filepath, quiet=False)



