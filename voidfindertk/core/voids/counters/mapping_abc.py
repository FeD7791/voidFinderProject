#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

"""Abstract base class of the coordinate mappings of counts."""

from abc import ABC, abstractmethod


import attrs


@attrs.define
class Mapping(ABC):
    """Base class of the maps of tracer vectors to two coordinates.

    Subclasses implement ``_alpha_mapping`` and ``_beta_mapping``, the two
    coordinates of the map.

    Parameters
    ----------
    xyz : list of numpy.ndarray
        Per void, the (n_i, 3) tracer vectors.
    """

    _xyz = attrs.field()

    @abstractmethod
    def _alpha_mapping(self):
        pass

    @abstractmethod
    def _beta_mapping(self):
        pass
