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

"""Velocity Profile ABC."""

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC, abstractmethod

import attrs

from . import plot_acc
from ..utils import format_outputs


# =============================================================================
# FUNCTIONS
# =============================================================================


@attrs.define(repr=False)
class VelocityProfile(ABC):
    _counts = attrs.field()
    _radius = attrs.field()
    _v_mean = attrs.field()

    @property
    def counts(self):
        return self._counts

    @property
    def radius(self):
        return self._radius

    @property
    def v_mean(self):
        return self._v_mean

    # Plot accessor
    plot: "plot_acc.VelocityProfilePlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: plot_acc.VelocityProfilePlotter(self), takes_self=True
        ),
    )

    @abstractmethod
    def differential_profile(self):
        pass

    @abstractmethod
    def cummulative_profile(self):
        pass

    @abstractmethod
    def stacked_profile(self):
        pass

    @abstractmethod
    def velocity_dispersion(self):
        pass

    def __repr__(self):
        repr = format_outputs.repr(self_class=self)
        return repr
