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
from ..plot import GlobalPropertiesPlotter
from .vsf import simple_vsf, find_shot_noise_radius
from ..properties_abc import NumericPropertiesABC, check_volume
from ....binning import BinArray
from .....utils import format_outputs, validators



# =============================================================================
# METHODS
# =============================================================================

@attrs.define
class Radius(NumericPropertiesABC):

    _property:np.ndarray = attrs.field(alias="radius", converter=np.array)

    plot:RadiusPlotter = attrs.field(
        init=False,
        default=attrs.Factory(RadiusPlotter, takes_self=True)
    )

    @property
    def radius(self):
        return self._property
    
    def __repr__(self) -> str:
        return super().__repr__()
    



    def analysis_distribution(
        self, bins, volume, shot_noise_radius=False, **kwargs
    ):
        """Void size function (legacy helper).

        ``volume`` is the volume of the sample, e.g. ``voids.volume``.
        """
        rad, v_size_f = simple_vsf(
            radius=self.radius,
            catalogue_volume=check_volume(volume),
            bins=bins
        )

        if shot_noise_radius and isinstance(shot_noise_radius, bool):
            out = find_shot_noise_radius(
                vsf=v_size_f, radius=rad, **kwargs
            )
        else:
            out = format_outputs.Namespace(radius=rad, vsf=v_size_f)
        return out
    
    def distribution(self, bins:BinArray, volume):
        """Void size function.

        Parameters
        ----------
        bins : BinArray
            Radius bin edges.
        volume : float
            Volume of the sample the radii come from, e.g. ``voids.volume``
            (summed over catalogues for an ensemble).
        """
        validators.isinstance_of(value=bins, obj=BinArray, name="bins")
        volume = check_volume(volume)

        counts, _ = np.histogram(self.radius, bins=bins)

        profile = _vsf(
            hist_counts=counts, volume_catalog=volume, radial_bins=bins
        )


        return profile



# =============================================================================
# UTILS
# =============================================================================
@attrs.define
class VoidSizeFunction:
    _vsf = attrs.field()
    _err_pos = attrs.field()
    _err_neg = attrs.field()
    _bins = attrs.field()

    @property
    def vsf(self):
        return self._vsf
    @property
    def err_pos(self):
        return self._err_pos
    @property
    def err_neg(self):
        return self._err_neg
    @property
    def bins(self):
        """Centers of the valid (masked) radial bins."""
        return self._bins

    def plot(self, ax=None, **plot_kws):
        return GlobalPropertiesPlotter(self).vsf(ax=ax, **plot_kws)

    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)


def _vsf(hist_counts, volume_catalog, radial_bins: BinArray):
    radial_bins = BinArray(radial_bins)
    edges = radial_bins.values
    vsf = hist_counts / (
        volume_catalog * (np.log10(edges[1:]) - np.log10(edges[:-1])))
    error = vsf / np.sqrt(hist_counts)
    error_neg = np.log10(vsf) - np.log10(vsf - error)
    error_pos = np.log10(vsf + error) - np.log10(vsf)
    mask = (
    (vsf > 0.0) &
    (error_pos > 0.0) &
    (error_neg > 0.0) &
    np.isfinite(vsf) &
    np.isfinite(error_pos) &
    np.isfinite(error_neg)
    )

    return VoidSizeFunction(
        vsf=np.log10(vsf[mask]),
        err_pos=error_pos[mask],
        err_neg=error_neg[mask],
        bins=radial_bins.mids[mask],
    )




