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

# =============================================================================
# IMPORTS
# =============================================================================

from ...voids import Voids

# =============================================================================
# METHOD
# =============================================================================


def find_tracers(voids:Voids, **kwargs):

    voids = voids.perform_nn_search(
        r_min=0,
        r_max=1,
        search_type="fixed_scale",
        nn_search_method="grispy_bubble"
    )

    return voids.counts_.index