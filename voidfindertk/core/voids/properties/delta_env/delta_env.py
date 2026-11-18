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
from ..plot import GlobalPropertiesPlotter
from ..properties_abc import NumericPropertiesABC
from ....binning import BinArray, BinsScheeme


# =============================================================================
# METHOD
# =============================================================================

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
        isinstance_of(value=bins, obj=BinArray, name="bins")

        counts, _ = np.histogram(self.denv, bins=bins)

        profile = _vef(
            hist_counts=counts,
            volume_catalog=self._catalogue_volume,
            dens_bins=bins
        )

        return profile



# =============================================================================
# UTILS
# =============================================================================
@attrs.define
class VoidEnvironmentFunction:
    _vef = attrs.field()
    _err_pos = attrs.field()
    _err_neg = attrs.field()
    _mask = attrs.field()
    _bins_scheeme = attrs.field()

    @property
    def vef(self):
        return self._vef
    @property
    def err_pos(self):
        return self._err_pos
    @property
    def err_neg(self):
        return self._err_neg
    @property
    def mask(self):
        return self._mask
    @property
    def bins_scheeme(self):
        return self._bins_scheeme

    def plot(self, ax=None, **plot_kws):
        return GlobalPropertiesPlotter(self).vef(ax=ax, **plot_kws)

    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)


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

    return VoidEnvironmentFunction(
        vef=np.log10(vef[mask]),
        err_pos=error_pos[mask],
        err_neg=error_neg[mask],
        mask=mask,
        bins_scheeme=BinsScheeme(vef_bins=BinArray(dens_bins))
    )