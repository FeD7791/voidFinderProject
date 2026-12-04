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

"""Radius property calculator."""

# =============================================================================
# IMPORTS
# =============================================================================


import attrs

import numpy as np

from ..properties_abc import NumericPropertiesABC

# =============================================================================
# METHODS
# =============================================================================


@attrs.define
class Radius(NumericPropertiesABC):
    """Radius of each void.

    Its distribution (VSF) is ``voids.distribution.preset.radius(bins)``,
    or
    ``radius.distribution.vsf(radius, bins, volume)``.
    """

    _property: np.ndarray = attrs.field(alias="radius", converter=np.array)

    @property
    def radius(self):
        """Radius of each void."""
        return self._property

    def __repr__(self) -> str:
        """Return the string representation."""
        return super().__repr__()
