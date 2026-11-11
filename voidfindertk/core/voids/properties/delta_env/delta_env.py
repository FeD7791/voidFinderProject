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
from ..properties_abc import NumericPropertiesABC
from ....binning import BinArray, BinsScheeme


# =============================================================================
# METHOD
# =============================================================================

@attrs.define
class VoidEnvironmentFunction:
    _distribution:np.ndarray = attrs.field(alias="vef")

    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)

    @property
    def vef(self):
        return self._distribution.vef
    
    def plot(self, **plt_kws):
        return self._distribution.plot.globalp.vef(**plt_kws)




@attrs.define
class DeltaEnv(NumericPropertiesABC):
    _property:np.ndarray = attrs.field(alias="denv")
    _catalogue_volume:float = attrs.field()

    @property
    def denv(self):
        return self._property
    
    def __repr__(self) -> str:
        return super().__repr__()
    

    def distribution(self, bins:BinArray):
        bins_s = BinsScheeme(
            vsf_bins=bins
        )

        counts, _ = np.histogram(self.denv, bins=bins)

        vef = _vef(
            hist_counts=counts,
            volume_catalog=self._catalogue_volume,
            dens_bins=bins
        )


        return VoidEnvironmentFunction(vef=vef)



# =============================================================================
# UTILS
# =============================================================================

def _vef(hist_counts, volume_catalog, dens_bins):
    vef = hist_counts / (volume_catalog * np.diff(dens_bins))
    error = vef / np.sqrt(hist_counts)
    error_pos = np.log10(vef + error) - np.log10(vef)
    error_neg = np.log10(vef) - np.log10(vef - error)
    mask = (
    (vef > 0.0) &
    (error_pos > 0.0) &
    (error_neg > 0.0) &
    np.isfinite(vef) &
    np.isfinite(error_pos) &
    np.isfinite(error_neg)
)

    return format_outputs.Namespace(
        vef=np.log10(vef[mask]),
        err_pos=error_pos[mask],
        err_neg=error_neg[mask],
        mask=mask
    )