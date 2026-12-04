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

"""Script used to run the VERSUS void finder.

Notes
-----
    This script runs inside the environment with VERSUS installed (the
    VERSUS Apptainer image or a Host python environment). None of the
    toolkit libraries are used here.

    Outputs follow the upstream ``main.py`` of VERSUS:
    ``versus_voids.npy`` (id, x, y, z, radius), ``versus_vsf.npy`` and
    ``versus_membership.npy``.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import argparse
import json
import pathlib

from VERSUS import SphericalVoids, setup_logging

import numpy as np

# =============================================================================
# SCRIPT
# =============================================================================

FILENAMES = {
    "params": "params.json",
    "positions": "positions.npy",
    "voids": "versus_voids.npy",
    "vsf": "versus_vsf.npy",
    "membership": "versus_membership.npy",
}


def run_versus(input_dir):
    """Run VERSUS spherical void finding on the files of a directory.

    Reads the parameters (JSON) and the tracer positions from
    ``input_dir``, runs VERSUS in box mode (periodic boundaries) and saves
    the voids (id, position, radius), the void size function and the cell
    membership in the same directory.

    Parameters
    ----------
    input_dir : str or pathlib.Path
        Directory with the input files, also used for the outputs.
    """
    input_dir = pathlib.Path(input_dir)
    params = json.loads((input_dir / FILENAMES["params"]).read_text())
    positions = np.load(input_dir / FILENAMES["positions"])

    setup_logging()

    # Box mode: without randoms VERSUS uses periodic boundaries
    vf = SphericalVoids(
        data_positions=positions,
        boxsize=[params["boxsize"]] * 3,
        boxcenter=[params["boxcenter"]] * 3,
        cellsize=params["cellsize"],
    )
    vf.run_voidfinding(
        params["radii"],
        void_delta=params["void_delta"],
        void_overlap=params["void_overlap"],
        void_merge=params["void_merge"],
        config_space_resizing=params["config_space_resizing"],
        threads=params["threads"],
    )

    np.save(
        input_dir / FILENAMES["voids"], np.c_[vf.id, vf.position, vf.radius]
    )
    np.save(input_dir / FILENAMES["vsf"], vf.size_function)
    np.save(input_dir / FILENAMES["membership"], vf.cell_membership)


def main():
    """Parse ``--input-dir`` and run VERSUS."""
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input-dir",
        required=True,
        type=pathlib.Path,
        help="Directory containing input files",
    )
    args = parser.parse_args()
    run_versus(args.input_dir)


if __name__ == "__main__":
    main()
