#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC, abstractmethod


import attrs


from ....utils import coordinates, format_outputs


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
        return format_outputs.Namespace(xyz=xyz, dist=dist, index=index)

    def get_sigma_pi_counts(self, rv, **kwargs):
        xyz, dist, index = self._perform_counts(**kwargs)
        sigmapi = coordinates.SigmaPi(normalized_distance_vectors=xyz, rv=rv)
        return format_outputs.Namespace(
            sigma_pi=sigmapi, dist=dist, index=index
        )

    def get_mu_s_counts(self, rv, **kwargs):
        xyz, dist, index = self._perform_counts(**kwargs)
        mus = coordinates.MuS(normalized_distance_vectors=xyz, rv=rv)
        return format_outputs.Namespace(mu_s=mus, dist=dist, index=index)
