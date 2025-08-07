#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

from abc import ABC, abstractmethod
from types import SimpleNamespace


import attrs



# =============================================================================
# COUNTERS
# =============================================================================

@attrs.define
class Counter(ABC):

    _tracers = attrs.field()
    _centers = attrs.field()

    @property
    def tracers(self):
        return self._tracers
    @property
    def centers(self):
        return self._centers
    

    @abstractmethod
    def _perform_counts(self):
        pass

    def get_counts(self, **kwargs):
        """Standarized output for all counters."""
        xyz, dist, index = self._perform_counts(**kwargs)
        return SimpleNamespace(xyz=xyz, dist=dist, index=index)
