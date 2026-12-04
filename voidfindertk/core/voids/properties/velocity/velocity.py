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

"""Velocity property: one 3D velocity per void."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np


from ..properties_abc import VectorPropertiesABC

# =============================================================================
# METHODS
# =============================================================================


def _as_velocity(value):
    """Float array of shape (n_voids, 3)."""
    arr = np.asarray(value, dtype=float)
    if arr.ndim != 2 or arr.shape[1] != 3:
        raise ValueError(
            f"velocity must have shape (n_voids, 3), got {arr.shape}."
        )
    return arr


@attrs.define
class Velocity(VectorPropertiesABC):
    """Velocity of each void, a float array of shape (n_voids, 3).

    NaN rows mean "not available" for that void. VoidStatistics uses it
    for the void-frame velocity profiles. See VectorPropertiesABC for the
    modulus, projections and filters (by modulus and by direction).

    Plots: ``voids.plot.velocity.slice(min, max)``.
    """

    _property: np.ndarray = attrs.field(
        alias="velocity", converter=_as_velocity
    )

    @property
    def velocity(self):
        """Velocity of each void, shape (n_voids, 3)."""
        return self._property

    def __repr__(self) -> str:
        """Return the string representation."""
        return super().__repr__()
