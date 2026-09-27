import argparse
import json
import pathlib

import yaml
import numpy as np

from voidfinder.box import SphericalVoidFinder




def _build_param_file(file_path, params):


    with open(file_path, "w") as f:
        yaml.safe_dump(
            params,
            f,
            sort_keys=False,
            default_flow_style=False
        )






def _run_epaillasvf(parameter_file_path, params):

    _build_param_file(file_path=parameter_file_path, params=params)

    SVF = SphericalVoidFinder(parameter_file=parameter_file_path)

    return SVF.full_pipeline()


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--path",
        required=True,
        help="Paramfile path"
    )

    parser.add_argument(
        "--params",
        required=True,
        help="Parameter dict as string"
    )

    parser.add_argument(
        "--voids_filename",
        required=True,
        help="Name for the output file of voids"
    )

    args = parser.parse_args()

    voids = _run_epaillasvf(
        parameter_file_path=args.path,
        params=json.loads(args.params)
    )

    np.savetxt(
        pathlib.Path(args.path).parent / args.voids_filename, voids, fmt="%.5f")




if __name__ == "__main__":
    main()