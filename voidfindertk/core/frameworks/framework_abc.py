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

import attrs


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
    def _radius(self):
        pass

    @abstractmethod
    def _denv(self):
        pass

    @abstractmethod
    def _tracers(self):
        pass

    @abstractmethod
    def _velocity(self):
        pass

    @abstractmethod
    def _ellipticity(self):
        pass

    def __repr__(self):
        return format_outputs.repr(self_class=self)
    

    def to_framework(self, voids, **kwargs):
        voids_ = voids.copy(framework=self.__class__.__name__)
        voids_.properties_.radius = self._radius(**kwargs)
        voids_.properties_.denv = self._denv(**kwargs)
        voids_.properties_.tracers = self._tracers(**kwargs)
        voids_.properties_.velocity = self._velocity(**kwargs)
        voids_.properties_.ellipticity = self._ellipticity(**kwargs)
        return voids_




