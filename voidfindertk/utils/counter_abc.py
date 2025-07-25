#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

from abc import ABC, abstractmethod


import attrs



# =============================================================================
# COUNTERS
# =============================================================================

@attrs.define
class Counter(ABC):

    _box_tracers = attrs.field()
    _xyz_centers = attrs.field()
    _box_tracers_random = attrs.field()
    _xyz_centers_random = attrs.field()

    @property
    def box_tracers(self):
        return self._box_tracers
    @property
    def xyz_centers(self):
        return self._xyz_centers
    @property
    def box_tracers_random(self):
        return self._box_tracers_random
    @property
    def xyz_centers_random(self):
        return self._xyz_centers_random

    @abstractmethod
    def get_dd_counts(self):
        pass

    @abstractmethod
    def get_dr_counts(self):
        pass

    @abstractmethod
    def get_rr_counts(self):
        pass

    @abstractmethod
    def get_rd_counts(self):
        pass