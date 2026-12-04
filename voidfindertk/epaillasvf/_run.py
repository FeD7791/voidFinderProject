#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

import argparse
import json
import pathlib

import numpy as np

from voidfinder.box import SphericalVoidFinder

import yaml


def _build_param_file(file_path, params):

    with open(file_path, "w") as f:
        yaml.safe_dump(params, f, sort_keys=False, default_flow_style=False)


def _run_epaillasvf(parameter_file_path, params):

    _build_param_file(file_path=parameter_file_path, params=params)

    svf = SphericalVoidFinder(parameter_file=parameter_file_path)

    return svf.full_pipeline()


def main():
    """Run the Epaillas finder from the command line.

    Writes the YAML parameters file given by ``--path`` from the JSON
    ``--params``, runs the full pipeline and saves the voids next to the
    parameters file with the name ``--voids_filename``.
    """
    parser = argparse.ArgumentParser()

    parser.add_argument("--path", required=True, help="Paramfile path")

    parser.add_argument(
        "--params", required=True, help="Parameter dict as string"
    )

    parser.add_argument(
        "--voids_filename",
        required=True,
        help="Name for the output file of voids",
    )

    args = parser.parse_args()

    voids = _run_epaillasvf(
        parameter_file_path=args.path, params=json.loads(args.params)
    )

    np.savetxt(
        pathlib.Path(args.path).parent / args.voids_filename, voids, fmt="%.5f"
    )


if __name__ == "__main__":
    main()
