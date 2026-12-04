#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

import pathlib


def build_params(input_params: dict):
    """Select the Epaillas finder parameters from a dictionary.

    Parameters
    ----------
    input_params : dict
        Finder attributes, possibly with leading underscores in the keys.

    Returns
    -------
    dict
        Only the Epaillas parameters, with the leading underscores
        stripped from the keys and paths converted to strings.
    """
    param_keys = [
        "tracers_filename",
        "tracers_fileformat",
        "handle",
        "density_threshold",
        "box_size",
        "seeds_method",
        "nseeds",
        "rvoid_max",
        "nthreads",
        "use_weights",
        "nshifts",
        "overlap_factor",
        "ngrid",
    ]
    new_dict = {}

    for key, value in input_params.items():
        key_ = key.lstrip("_")
        if key_ in param_keys:
            new_dict[key_] = (
                str(value) if isinstance(value, pathlib.Path) else value
            )
        else:
            pass
    return new_dict
