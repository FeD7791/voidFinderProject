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

from .distribution import _vsf, find_shot_noise_radius, simple_vsf
from .plots import RadiusPlotter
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
