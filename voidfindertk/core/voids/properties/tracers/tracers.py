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


from ..properties_abc import PropertiesABC

# =============================================================================
# METHODS
# =============================================================================


@attrs.define
class Tracers(PropertiesABC):
    """Tracers of each void: one array of indices (into its box) per void.

    Plots: ``voids.plot.tracers.slice(min, max)``.
    """

    _property: list = attrs.field(alias="tracers")

    @property
    def tracers(self):
        """Tracer indices of each void, one array per void."""
        return self._property

    def __repr__(self) -> str:
        """Return the string representation."""
        return super().__repr__()
