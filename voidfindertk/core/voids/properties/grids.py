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

"""Grids Module."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np


from .grid_abc import Grid
from .radius import Radius
from .delta_env import DeltaEnv
from ...binning import BinsScheeme, BinArray



# =============================================================================
# METHODS
# =============================================================================\


# @attrs.define
# class RadiusDenvGrid(Grid):

#     _property1:Radius = attrs.field(alias="radius")
#     _property2:DeltaEnv = attrs.field(alias="denv")
#     _property1_bins:BinArray = attrs.field(alias="radius_bins")
#     _property2_bins:BinArray = attrs.field(alias="denv_bins")


#     @property
#     def radius(self):
#         return self._property1
#     @property
#     def denv(self):
#         return self._property2
#     @property
#     def radius_bins(self):
#         return self._property1_bins
#     @property
#     def denv_bins(self):
#         return self._property2_bins

#     _stacked_profiles:object = attrs.field(init=False)

#     def __repr__(self) -> str:
#         return super().__repr__()

#     def __attrs_post_init__(self):
#         bins_scheeme = BinsScheeme(
#             vsf_bins=self.radius_bins,
#             vef_bins=self.denv_bins
#         )

#         counts, _, _ = np.histogram2d(
#             self.radius,
#             self.denv,
#             bins=[self.radius_bins, self.denv_bins])
        
#         vsf_vef = profiles._vsf_vef_hist2d(
#             hist2d_counts=counts,
#             volume_catalog=self.radius._catalogue_volume,
#             radial_bins=self.radius_bins,
#             dens_bins=self.denv_bins
#         )

#         self._stacked_profiles=profiles.StackedProfiles(
#             bins_scheeme=bins_scheeme,
#             vsf_vef_dist=vsf_vef
#         )

#     def plot(self, **plt_kws):
#         return self._stacked_profiles.plot.globalp.grid(**plt_kws)






def _vsf_vef_hist2d(hist2d_counts, volume_catalog, radial_bins, dens_bins):

    radial_bins_diff = (np.log10(radial_bins[1:]) - np.log10(radial_bins[:-1]))
    volume_bins = np.outer(radial_bins_diff, np.diff(dens_bins))
    vsf_vef = hist2d_counts / (volume_catalog * volume_bins)

    return np.where(vsf_vef > 0.0, np.log10(vsf_vef), np.nan)