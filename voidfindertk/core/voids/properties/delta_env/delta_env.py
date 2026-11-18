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
from ..properties_abc import NumericPropertiesABC, check_volume
from ....binning import BinArray


# =============================================================================
# METHOD
# =============================================================================

@attrs.define
class DeltaEnv(NumericPropertiesABC):
    """Environment density contrast of each void.

    Parameters
    ----------
    denv : array_like
        One value per void.
    entropy_analysis : EntropyAnalysis, optional
        How ``denv`` was obtained by the integrated density framework
        (``frameworks.integrated_density.denv.EntropyAnalysis``): the
        entropy analysis of the whole sample, including the individual
        integrated density profiles. Filtering keeps it unchanged (it
        describes the sample ``denv`` was computed on); concatenating
        ``denv`` of different samples drops it.
    """

    _property:np.ndarray = attrs.field(alias="denv")
    entropy_analysis: object = attrs.field(default=None)

    @property
    def denv(self):
        return self._property

    def update(self, new_property):
        """Concatenate; the result has no single entropy analysis."""
        super().update(new_property)
        self.entropy_analysis = None
    
    def __repr__(self) -> str:
        return super().__repr__()
    

    def distribution(self, bins:BinArray, volume):
        """Void environment function.

        Parameters
        ----------
        bins : BinArray
            ``denv`` bin edges.
        volume : float
            Volume of the sample, e.g. ``voids.volume`` (summed over
            catalogues for an ensemble).
        """
        isinstance_of(value=bins, obj=BinArray, name="bins")
        volume = check_volume(volume)

        counts, _ = np.histogram(self.denv, bins=bins)

        profile = _vef(
            hist_counts=counts,
            volume_catalog=volume,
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
    _bins = attrs.field()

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
    def bins(self):
        """Centers of the valid (masked) density bins."""
        return self._bins

    def plot(self, ax=None, **plot_kws):
        return GlobalPropertiesPlotter(self).vef(ax=ax, **plot_kws)

    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)


def _vef(hist_counts, volume_catalog, dens_bins: BinArray):
    dens_bins = BinArray(dens_bins)
    vef = hist_counts / (volume_catalog * dens_bins.diff)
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
        bins=dens_bins.mids[mask],
    )