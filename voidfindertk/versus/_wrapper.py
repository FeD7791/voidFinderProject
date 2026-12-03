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

"""VERSUS wrapper: inputs of the ``_run.py`` script."""

# =============================================================================
# IMPORTS
# =============================================================================

import json
import pathlib
import shutil

import numpy as np

# =============================================================================
# WRAPPER
# =============================================================================


def box_origin(box):
    """Lower corner of the box.

    A Box with a numeric size lives in ``[0, size)``; with a string size the
    extent is taken from the data, so the origin is ``box.min_``.
    """
    return 0.0 if isinstance(box._size, float) else float(box.min_)


def save_positions(xyz, filepath):
    """Save the (n, 3) tracer positions read by ``_run.py``."""
    np.save(filepath, xyz)


def build_params_file(filepath, params):
    """Write the parameters read by ``_run.py`` as json."""
    pathlib.Path(filepath).write_text(json.dumps(params, indent=2))


def copy_run_script(directory):
    """Copy ``_run.py`` to ``directory`` and return its path.

    The run work directory is the only one bound inside the Apptainer
    container, so the script has to be there.
    """
    script = pathlib.Path(directory) / "_run.py"
    shutil.copy(pathlib.Path(__file__).parent / "_run.py", script)
    return script
