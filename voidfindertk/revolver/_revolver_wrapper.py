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

"""Revolver Wrapper."""

# =============================================================================
# IMPORTS
# =============================================================================
import pathlib

import attrs


# =============================================================================
# WRAPPER
# =============================================================================

def write_revolver_config(cfg, filename):

    data = attrs.asdict(cfg)

    #Process keys
    keys = [k.lstrip("_") for k in data.keys()]
    values = [
    str(v) if isinstance(v, pathlib.Path) else v
    for v in data.values()
    ]
    params = dict(zip(keys, values))

    keys_to_remove = [
        "workdir",
        "run_work_dir",
        "full_run_workdir",
        "workdir_clean",
        "env",
        "revolver_dir"
        ]

    {k: params.pop(k) for k in keys_to_remove if k in params}

    params["output_folder"] = params["output_folder"] + "/"


    with open(filename, "w") as f:
        for key, value in params.items():
            f.write(f"{key} = {repr(value)}\n")