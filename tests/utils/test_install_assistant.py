#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# IMPORTS
# =============================================================================

import os
import pathlib
import shutil
from unittest import mock


import sh


from voidfindertk.utils import install_assistant


# =============================================================================
# TEST
# =============================================================================


def test_cbl_installation_assistant():
    # Get core path.
    vfproject_path = pathlib.Path(
        os.path.abspath(__file__)
    ).parent.parent.parent
    core_path = vfproject_path / "voidfindertk" / "core"

    # The installation assistant should work if the file exists
    if (core_path / "libcleaner.so").is_file():
        install_assistant.cbl_installation_assistant()
    else:
        sh.touch(core_path / "libcleaner.so")
        install_assistant.cbl_installation_assistant()
        sh.rm(core_path / "libcleaner.so")

    # If the file doesnot exists an attempt to install the library should be
    # performed

    with mock.patch.dict("os.environ", {}, clear=True):
        with mock.patch("sh.Command") as mock_make_sh:

            if (core_path / "libcleaner.so").is_file():
                # If the file exists move it back for a while.
                shutil.move(
                    core_path / "libcleaner.so",
                    core_path.parent / "libcleaner.so",
                )

                install_assistant.cbl_installation_assistant()
                # Return the removed file.
                shutil.move(
                    core_path.parent / "libcleaner.so",
                    core_path / "libcleaner.so",
                )
            else:

                install_assistant.cbl_installation_assistant()
    mock_make_sh.assert_called_once()
