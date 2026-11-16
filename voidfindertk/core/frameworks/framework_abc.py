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


"""Frameworks Abstract Base Class."""

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC, abstractmethod
import warnings

import attrs

import numpy as np


from ..voids import Voids
from ...utils import format_outputs, validators


# =============================================================================
# IMPLEMENTATION
# =============================================================================

# RULES:
# Single strategy for property calculation over framework
# If another strategy is needed then build another framework.
# Independiente del objeto void particular.


@attrs.define
class FrameworksABC(ABC):
    """Abstract Base Class for Frameworks."""

    @abstractmethod
    def radius(self, voids):
        pass

    @abstractmethod
    def denv(self, voids):
        pass

    @abstractmethod
    def tracers(self, voids):
        pass

    @abstractmethod
    def velocity(self, voids):
        pass

    @abstractmethod
    def ellipticity(self, voids):
        pass

    def __repr__(self):
        return format_outputs.repr(self_class=self)
    

    def to_framework(self, voids:Voids, **kwargs):
        voids_ = voids.copy(framework=self.__class__.__name__)
        voids_.properties_.radius = self.radius(voids=voids_, **kwargs)
        voids_.properties_.denv = self.denv(voids=voids_, **kwargs)
        voids.properties_.tracers = self.tracers(voids=voids_, **kwargs)
        # voids.properties_.velocity = self.velocity(voids=voids_, **kwargs)
        # voids.properties_.ellipticity = self.ellipticity(voids=voids_, **kwargs)

        return voids_




