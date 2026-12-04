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

"""Environment density contrast property (``denv``)."""

# =============================================================================
# IMPORTS
# =============================================================================


import attrs

import numpy as np


from ..properties_abc import NumericPropertiesABC

# =============================================================================
# METHOD
# =============================================================================


@attrs.define
class DeltaEnv(NumericPropertiesABC):
    """Environment density contrast of each void.

    Parameters
    ----------
    denv : array_like
        One value per void.
    entropy_analysis : EntropyAnalysis, optional
        How ``denv`` was obtained by the ``entropy`` strategy
        (``frameworks.strategies.denv.EntropyAnalysis``): the entropy
        analysis of the whole sample, including the individual integrated
        density profiles. Filtering keeps it unchanged (it
        describes the sample ``denv`` was computed on); concatenating
        ``denv`` of different samples drops it.

    Its distribution (VEF) is ``voids.distribution.preset.denv(bins)``, or
    ``denv.distribution.vef(denv, bins, volume)``.
    """

    _property: np.ndarray = attrs.field(alias="denv")
    entropy_analysis: object = attrs.field(default=None)

    @property
    def denv(self):
        """Environment density contrast of each void."""
        return self._property

    def update(self, new_property):
        """Concatenate; the result has no single entropy analysis."""
        super().update(new_property)
        self.entropy_analysis = None

    def __repr__(self) -> str:
        """Return the string representation."""
        return super().__repr__()
