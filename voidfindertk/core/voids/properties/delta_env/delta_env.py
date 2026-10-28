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

"""Delta environment property calculator."""


# =============================================================================
# IMPORTS
# =============================================================================


import attrs

import numpy as np


from .....utils import format_outputs
from .....utils.validators import isinstance_of
from ..properties_abc import PropertiesABC
from ...accessors import void_stacking

# =============================================================================
# METHOD
# =============================================================================

@attrs.define
class VoidEnvironmentFunction:
    _distribution:void_stacking.StackedProfiles = attrs.field(alias="vef")

    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)

    @property
    def vef(self):
        return self._distribution.vef
    
    def plot(self, **plt_kws):
        return self._distribution.plot.globalp.vef(**plt_kws)




@attrs.define
class DeltaEnv(PropertiesABC):
    _property:np.ndarray = attrs.field(alias="denv")
    _catalogue_volume:float = attrs.field()

    @property
    def denv(self):
        return self._property
    
    def __repr__(self) -> str:
        return repr(self_class=self)
    

    def distribution(self, bins:void_stacking.BinArray):
        bins_s = void_stacking.BinsScheeme(
            vsf_bins=bins
        )

        counts, _ = np.histogram(self.counts, bins=bins)

        vef = void_stacking._vef(
            hist_counts=counts,
            volume_catalog=self._catalogue_volume,
            dens_bins=bins
        )

        distribution = void_stacking.StackedProfiles(
            bins_scheeme=bins_s,
            vef=vef
        )

        return VoidEnvironmentFunction(distribution=distribution)



