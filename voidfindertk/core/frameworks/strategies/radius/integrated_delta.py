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


import attrs

import numpy as np


from ...strategy_abc import StrategyABC
from ....voids.properties import Radius



# =============================================================================
# METHODS
# =============================================================================


def integrated_delta_radius(
        distances:list,
        delta_threshold:float,
        mean_dens:float):
    # distances : counts.dist

    radius = []

    for dist in distances:

        n_tracers = np.arange(len(dist)) + 1.

        sorted_dist = np.sort(dist)

        dist_ = (sorted_dist[1:] + sorted_dist[:-1]) / 2

        vol = (4/3) * np.pi * dist_**3


        delta = (n_tracers[:-1] / vol ) / mean_dens - 1


        boolvalue = delta < delta_threshold

        if np.any(boolvalue):
            radius.append(dist_[boolvalue][-1])
        else:
            radius.append(np.nan)

    return np.array(radius)


# =============================================================================
# STRATEGY
# =============================================================================


@attrs.define
class IntegratedDeltaRadius(StrategyABC):
    """Radius: largest distance at which the integrated density contrast of
    the void is still below ``delta``, searched up to ``r_max`` (NaN if it
    never is).

    Parameters
    ----------
    r_max : float
        Extent of the search (box units); must reach beyond the largest
        expected radius.
    delta : float, default -0.8
        Integrated density contrast that defines the radius.
    """

    r_max: float = attrs.field(converter=float)
    delta: float = attrs.field(default=-0.8, converter=float)

    def compute(self, voids, batches):
        mean_density = float(voids.mean_density)
        radius = []
        for batch, counts in voids.search_batches(
            batches,
            r_min=0.0,
            r_max=self.r_max,
            search_type="fixed_scale",
            nn_search_method="kdtree_tree_bubble",
        ):
            radius.append(
                integrated_delta_radius(counts.dist, self.delta, mean_density)
            )
            del batch, counts
        return Radius(radius=np.concatenate(radius))
