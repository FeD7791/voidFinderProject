#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

import os

import pytest

from voidfindertk.utils import images_manager


@pytest.mark.parametrize(
    "filename", ["vft-1.0-popcorn.sif", "vft-1.0-zobov.sif"]
)
def test_get_or_fetch_from(filename):
    url = "https://iate.oac.uncor.edu/~aschachner/vft-images/"

    import ipdb

    ipdb.set_trace()
    images_manager.get_or_fetch_from(filename, url, sig_check=True)
    os.remove(images_manager._CACHE_PATH / filename)
