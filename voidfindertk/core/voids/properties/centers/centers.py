#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.
# =============================================================================
# =============================================================================
# DOCS
# =============================================================================

"""Centers of the voids, a vector property of every void sample."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np


from .plots import CentersPlotter
from ..properties_abc import VectorPropertiesABC


# =============================================================================
# METHODS
# =============================================================================


def _as_positions(value):
    """Float array of shape (n_voids, 3)."""
    arr = np.asarray(value, dtype=float)
    if arr.ndim != 2 or arr.shape[1] != 3:
        raise ValueError(
            f"centers must have shape (n_voids, 3), got {arr.shape}."
        )
    return arr


@attrs.define
class Centers(VectorPropertiesABC):
    """Center of each void, a float array of shape (n_voids, 3).

    It is not given by frameworks: every ``VoidsSingle`` holds its centers
    in ``voids.centers_``. It behaves like the array (indexing, numpy
    functions) and adds the vector methods of VectorPropertiesABC (e.g.
    ``project("z")`` for the z coordinates).

    Plots: ``centers.plot.slice(z_range)``.
    """

    _property: np.ndarray = attrs.field(
        alias="centers", converter=_as_positions
    )

    plot: CentersPlotter = attrs.field(
        init=False,
        default=attrs.Factory(CentersPlotter, takes_self=True),
        repr=False,
        eq=False,
    )

    @property
    def centers(self):
        return self._property

    def __repr__(self) -> str:
        return super().__repr__()
