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

"""Density Profile Abstract Base Class."""

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC, abstractmethod

import attr


from . import plot_acc
from ..utils import format_outputs

# =============================================================================
# FUNCTIONS
# =============================================================================


@attr.define(repr=False)
class VoidsDensityProfile(ABC):

    _rho_mean = attr.field()
    _dist = attr.field()
    _radius = attr.field()

    # Plot accessor
    plot: "plot_acc.DensityPlotter" = attr.field(
        init=False,
        default=attr.Factory(
            lambda self: plot_acc.VoidsDensityProfilePlotter(self),
            takes_self=True,
        ),
    )

    @property
    def rho_mean(self):
        return self._rho_mean

    @property
    def dist(self):
        return self._dist

    @property
    def radius(self):
        return self._radius

    @abstractmethod
    def diff_profile(self):
        pass

    @abstractmethod
    def cum_profile(self):
        pass

    @abstractmethod
    def stacked_profile(self):
        pass

    def __repr__(self):
        repr = format_outputs.repr(self_class=self)
        return repr
