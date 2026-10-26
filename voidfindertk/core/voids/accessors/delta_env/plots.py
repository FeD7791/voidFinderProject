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

"""Delta environment method plotter."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import matplotlib.pyplot as plt

import numpy as np


from .....utils.format_outputs import repr


# =============================================================================
# METHODS
# =============================================================================


@attrs.define
class DeltaEnvPlotter:
    _denv:object = attrs.field()

    def __repr__(self) -> str:
        return repr(self_class=self)

    def normalized_delta_profiles(
            self,
            ax=None, profiles_index=np.arange(0, 50, 1), **plt_kws
            ):
        ax = plt.gca() if ax is None else ax
        norm_prof = self._denv.extra.norm_profiles
        
        for idx in profiles_index:
            ax.plot(
                self._denv.extra.dist / self._denv.extra.threshold_radius[idx],
                norm_prof[idx](
                    self._denv.extra.dist / self._denv.extra.threshold_radius[idx]
                    ),
                **plt_kws
                )
        ax.set_xlabel(r"$r/R_{th}$")
        ax.set_ylabel(r"$\Delta(r)$")
        return ax

    
    def entropy(self, ax=None, **plt_kws):
        ax = plt.gca() if ax is None else ax

        ax.plot(self._denv.extra.k_bins, self._denv.extra.entropy, **plt_kws)
        ax.set_xlabel(r"$k$")
        ax.set_ylabel(r"$H(k)$")
        return ax
    

    def distribution(self, bins, catalogue_volume, ax=None, **plt_kws):

        ax = plt.gca() if ax is None else ax

        profile = self._denv.distribution(bins, catalogue_volume)

        return _plotter_interface(
            profile=profile.vef,
            bins=bins.mids[profile.mask],
            error=(profile.err_pos, profile.err_neg),
            ax=ax, **plt_kws)




# =============================================================================
# UTILS
# =============================================================================

def _plotter_interface(profile, bins, ax, error, **plot_kws):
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