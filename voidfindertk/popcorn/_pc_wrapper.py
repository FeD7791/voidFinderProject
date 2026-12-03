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

"""Module for interacting with the Popcorn void finder and related \
utilities."""

# =============================================================================
# IMPORTS
# =============================================================================


# =============================================================================
# FUNCTIONS
# =============================================================================

# Reference:
# https://gitlab.com/dante.paz/popcorn_void_finder#43-popcorn-void-finder


def read_and_modify_config(*, config_file_path, parameter, new_value):
    """Modify a specified parameter in a configuration file.

    The configuration file is made of ``Key=value`` lines (keys are case
    insensitive). Section headers of old configuration files
    (``[INPUT_PARAMS]``) are dropped when the file is rewritten.

    Parameters
    ----------
    config_file_path : str
        Path to the configuration file to be modified.
    parameter : str
        The parameter that needs to be updated (case insensitive).
    new_value : str
        The new value to set for the specified parameter.

    Returns
    -------
    None
        This function modifies the configuration file in place and does not
        return a value.
    """
    config = {}
    with open(config_file_path) as configfile:
        for line in configfile:
            if "=" not in line:
                continue
            key, value = line.split("=", 1)
            config[key.strip()] = value.strip()

    matches = [key for key in config if key.upper() == parameter.upper()]
    if not matches:
        raise KeyError(
            f"Parameter '{parameter}' not found in {config_file_path}."
        )
    config[matches[0]] = new_value

    with open(config_file_path, "w") as configfile:
        for key, value in config.items():
            configfile.write(f"{key}={value}\n")
