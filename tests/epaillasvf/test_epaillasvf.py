#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved

# =============================================================================
# IMPORTS
# =============================================================================

import tempfile

from voidfindertk.environments import Host
from voidfindertk.epaillasvf import EpaillasVF

# =============================================================================
# TEST
# =============================================================================

def test_epaillasvf(get_catalogue):

    catalogue = get_catalogue()
    box = catalogue.to_box(
        size="infer", xyz=["x","y","z"], v_xyz=["vx","vy","vz"])
    

    with tempfile.TemporaryDirectory() as tempdir:

        model = EpaillasVF(
            workdir=tempdir,
            run_work_dir="working_dir",
            environment=Host(python_env="/u/jobus/conda-envs/epailasvf/bin"),
            seeds_method="uniform",
            rvoid_max=30.,
            nshifts=5,
            nthreads=1,
            nseeds=10,
        )
        try:
            voids = model.find(box=box)
        except FileNotFoundError:
            import ipdb; ipdb.set_trace()
            import os
            import shutil
            import pathlib
            os.listdir(pathlib.Path(tempdir) / "working_dir")
            shutil.copy(str(pathlib.Path(tempdir) / "working_dir" / "log.txt"), "./")

        import ipdb; ipdb.set_trace()

