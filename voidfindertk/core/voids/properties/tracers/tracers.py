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

"""Tracers Property."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs


from .plots import TracersPlotter
from ..properties_abc import PropertiesABC


# =============================================================================
# METHODS
# =============================================================================

@attrs.define
class Tracers(PropertiesABC):

    """Tracers of each void: one array of indices (into its box) per void.

    Plots: ``tracers.plot.slice(centers, box, z_range)``.
    """

    _property:list = attrs.field(alias="tracers")

    plot: TracersPlotter = attrs.field(
        init=False,
        default=attrs.Factory(TracersPlotter, takes_self=True),
        repr=False,
        eq=False,
    )

    @property
    def tracers(self):
        return self._property

    def __repr__(self) -> str:
        return super().__repr__()


