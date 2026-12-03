#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

from abc import ABC, abstractmethod


import attrs


@attrs.define
class Mapping(ABC):
    _xyz = attrs.field()

    @abstractmethod
    def _alpha_mapping(self):
        pass

    @abstractmethod
    def _beta_mapping(self):
        pass
