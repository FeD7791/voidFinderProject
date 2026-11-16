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

import numpy as np

from ...voids import Voids

# =============================================================================
# METHOD
# =============================================================================


def find_tracers(voids:Voids, **kwargs):

    idx = np.where(voids.properties_.radius.property > 0)[0]
    voids_ = voids.filter_by_index(idx)

    voids_ = voids_.perform_nn_search(
        r_min=0,
        r_max=1,
        search_type="scaled_radius",
        nn_search_method="grispy_bubble"
    )

    tracers = [[] for _ in range(len(voids))]
    for id, counts_idx in zip(idx, voids_.counts_.index):
        tracers[id] = counts_idx


    return tracers