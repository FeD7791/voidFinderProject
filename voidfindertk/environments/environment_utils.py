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
import subprocess
import contextlib
from functools import wraps



def process_log(environment_fn):

    @wraps(environment_fn)
    def wrapper(*args, **kwargs):

        working_dir = kwargs["working_dir"]
        log_file = pathlib.Path(working_dir) / "log.txt"

        with open(log_file, "w") as f:

            stdout_fd = os.dup(1)
            stderr_fd = os.dup(2)

            os.dup2(f.fileno(), 1)
            os.dup2(f.fileno(), 2)

            try:
                return environment_fn(*args, **kwargs)

            except subprocess.CalledProcessError as e:
                print(f"Process failed with error: {e}")

            finally:
                os.dup2(stdout_fd, 1)
                os.dup2(stderr_fd, 2)

                os.close(stdout_fd)
                os.close(stderr_fd)

    return wrapper
