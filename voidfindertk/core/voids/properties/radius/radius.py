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

"""Radius property calculator."""


# =============================================================================
# IMPORTS
# =============================================================================


import attrs

import numpy as np

from .plot import RadiusPlotter
from .vsf import simple_vsf, find_shot_noise_radius
from ..properties_abc import PropertiesABC
from ...accessors import void_stacking
from .....utils import format_outputs



# =============================================================================
# METHODS
# =============================================================================

@attrs.define
class VoidSizeFunction:
    _distribution:void_stacking.StackedProfiles = attrs.field(alias="vsf")

    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)

    @property
    def vsf(self):
        return self._distribution.vsf
    
    def plot(self, **plt_kws):
        return self._distribution.plot.globalp.vsf(**plt_kws)



@attrs.define
class Radius(PropertiesABC):

    _property:np.ndarray = attrs.field(alias="radius", converter=np.array)
    _catalogue_volume:float = attrs.field()

    plot:RadiusPlotter = attrs.field(
        init=False,
        default=attrs.Factory(RadiusPlotter, takes_self=True)
    )

    @property
    def radius(self):
        return self._property
    
    def __repr__(self) -> str:
        return super().__repr__()
    



    def analysis_distribution(self, bins, shot_noise_radius=False, **kwargs):
        rad, v_size_f = simple_vsf(
            radius=self.radius,
            catalogue_volume=self._catalogue_volume,
            bins=bins
        )

        if shot_noise_radius and isinstance(shot_noise_radius, bool):
            out = find_shot_noise_radius(
                vsf=v_size_f, radius=rad, **kwargs
            )
        else:
            out = format_outputs.Namespace(radius=rad, vsf=v_size_f)
        return out
    
    def distribution(self, bins:void_stacking.BinArray):
        bins_s = void_stacking.BinsScheeme(
            vsf_bins=bins
        )

        counts, _ = np.histogram(self.radius, bins=bins)

        vsf = void_stacking._vsf(
            hist_counts=counts, volume_catalog=self._catalogue_volume, radial_bins=bins
        )

        distribution = void_stacking.StackedProfiles(
            bins_scheeme=bins_s,
            vsf=vsf
        )

        return VoidSizeFunction(vsf=distribution)





