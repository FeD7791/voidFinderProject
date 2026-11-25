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

"""Tracers inside each void."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np


from ...strategy_abc import StrategyABC
from ....voids.properties import Tracers

# =============================================================================
# METHODS
# =============================================================================


def tracers_within_radius(voids, batches):
    tracers_idx = []
    for batch in voids.batches(batches):
        # Un batch es un subconjunto de vacios
        # Esta forma de buscar ya da automaticamente todos los trazores en radio
        counts = batch.nn_search(
            r_min=0.,
            r_max=1.,
            search_type="scaled_radius",
            nn_search_method="grispy_bubble"
            )
        tracers_idx = tracers_idx + counts.index
    return tracers_idx



# =============================================================================
# STRATEGY
# =============================================================================


@attrs.define
class TracersWithinRadius(StrategyABC):
    """Tracers within the radius of each void (none if the radius is NaN).

    Uses ``voids.properties_.radius``.
    """

    def compute(self, voids, batches):

        index = np.where(np.asarray(voids.properties_.radius) > 0)[0]

        tracers = tracers_within_radius(voids.filter_by_index(index), batches)

        tracers_ = [np.empty(0, dtype=np.int64) for _ in range(len(voids))]
        for i, idx in enumerate(index):
            tracers_[idx] = tracers[i]

        return Tracers(tracers=tracers_)
