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

"""Profiels Plot Suite."""


# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import matplotlib.pyplot as plt

import numpy as np



from ....utils import format_outputs



@attrs.define(auto_attribs=True, slots=False)
class GlobalPropertiesPlotter:
    _profile: object = attrs.field()

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def _joint_plotter_interface(self, ax, cmap):


        joint_map=self._profile.vsf_vef_dist

        norm = plt.Normalize(vmin=np.nanmin(joint_map), vmax=np.nanmax(joint_map))

        pcm = ax.pcolormesh(
        self._profile.bins_scheeme._vef_bins,
        self._profile.bins_scheeme._vsf_bins,
        # We mask env_map values to zero so we can have wite background
        # np.ma.masked_where(joint_map <= 0.005, joint_map),
        np.ma.masked_invalid(joint_map),
        shading="auto",
        cmap=cmap,
        norm=norm,
        )

        return pcm

    def _plotter_interface(self, profile, bins, ax, error, **plot_kws):
        """Generic Profile Plotter."""
        ax = plt.gca() if ax is None else ax

        line, = ax.plot(
            bins,
            profile,
            **plot_kws
        )
        ax.fill_between(
            bins,
            profile+error[0],
            profile-error[1],
            alpha=0.3,
            color=line.get_color(),
        )
        return ax

    def vsf(self, ax=None, **plot_kws):
        return self._plotter_interface(
            profile=self._profile.vsf,
            bins=self._profile.bins_scheeme.vsf_bins.mids[self._profile.mask],
            error=(self._profile.err_pos, self._profile.err_neg),
            ax=ax,
            **plot_kws)
    
    def vef(self, ax=None, **plot_kws):
        return self._plotter_interface(
            profile=self._profile.vef,
            bins=self._profile.bins_scheeme.vef_bins.mids[self._profile.mask],
            error=(self._profile.err_pos, self._profile.err_neg),
            ax=ax,
            **plot_kws)
    
    def grid(self, ax=None, cmap='RdBu_r', label="PDF"):
        ax = plt.gca() if ax is None else ax
        pcm = self._joint_plotter_interface(ax=ax, cmap=cmap)
        return ax.figure.colorbar(pcm, ax=ax, label=label)