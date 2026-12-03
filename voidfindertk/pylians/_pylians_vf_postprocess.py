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

"""Pylians postprocess functionalities."""

# =============================================================================
# IMPORTS
# =============================================================================

import pathlib
 


import numpy as np




# =============================================================================
# POSTPROCESS
# =============================================================================

def load_radius(input_file_name:pathlib.Path):
    return np.loadtxt(input_file_name, ndmin=1)

def load_positions(input_file_name:pathlib.Path):
    return np.loadtxt(input_file_name, ndmin=2)



