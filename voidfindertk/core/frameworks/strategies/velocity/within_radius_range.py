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

"""Void velocity: mean velocity of the tracers in a shell around the void.

The shell is given in units of the void radius, ``(k_min, k_max)``: a
tracer at distance ``d`` from the center belongs to it when
``k_min * R < d <= k_max * R``.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np



from ...strategy_abc import StrategyABC
from ....voids.properties import Velocity


# =============================================================================
# STRATEGY
# =============================================================================


def shell_velocity(voids, batches, r_min, r_max):
    # Considero que donde requiera busquedas, la firma de la funcion debe ser
    # la misma : voids, batches, **kwargs
    velocity = []
    for batch in voids.batches(batches):
        # Un batch es un subconjunto de vacios
        # Esta forma de buscar ya da automaticamente todos los trazores en radio
        counts = batch.nn_search(
            r_min=r_min,
            r_max=r_max,
            search_type="scaled_radius",
            nn_search_method="grispy_shell"
            )
        
        v_xyz = batch.box.v_xyz_

        velocity = velocity + [
            np.mean(v_xyz[idx], axis=0) for idx in counts.index]

    return velocity




@attrs.define
class MeanVelocityInShell(StrategyABC):
    """Velocity: mean velocity of the tracers in the shell
    ``(k_min * R, k_max * R]`` around each void (NaN if the radius is NaN or
    the shell is empty). Uses ``voids.properties_.radius``; needs tracer
    velocities in the boxes.

    Parameters
    ----------
    radius_range : tuple of float
        ``(k_min, k_max)``, the shell in units of the radius, e.g.
        ``(0.8, 1.2)``.
    """


    radius_range: tuple = attrs.field(default=(0.8, 1.2))

    def compute(self, voids, batches):

        # Como el problema son los radios nan que podrian existir, los manejamos antes

        index = np.where(np.asarray(voids.properties_.radius) > 0)[0]

        velocity = shell_velocity(
            voids=voids.filter_by_index(index),
            batches=batches,
            r_min=self.radius_range[0],
            r_max=self.radius_range[1],
            )
        velocity_ = np.full((len(voids), 3), np.nan)
        velocity_[index] = np.vstack(velocity)
        return Velocity(velocity=velocity_)

