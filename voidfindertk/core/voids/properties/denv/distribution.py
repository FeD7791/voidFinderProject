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

"""Distribution of ``denv``: the void environment function (VEF)."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np


from .plots import plot_vef
from ....binning import BinArray
from .....utils import format_outputs


# =============================================================================
# VOID ENVIRONMENT FUNCTION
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
        return plot_vef(self, ax=ax, **plot_kws)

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
