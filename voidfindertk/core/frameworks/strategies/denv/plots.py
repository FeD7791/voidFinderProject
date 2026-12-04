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


from .....utils import format_outputs

# =============================================================================
# METHODS
# =============================================================================


@attrs.define
class DeltaEnvPlotter:
    """Plotting accessor of the delta environment method results."""

    _denv: object = attrs.field()

    def __repr__(self) -> str:
        """Return the string representation."""
        return format_outputs.repr(self_class=self)

    def normalized_delta_profiles(
        self, ax=None, profiles_index=None, **plt_kws
    ):
        """Plot normalised profiles (default: the first 50 voids)."""
        ax = plt.gca() if ax is None else ax
        norm_prof = self._denv.norm_profiles
        if profiles_index is None:
            profiles_index = np.arange(min(50, len(norm_prof)))

        for idx in profiles_index:
            ax.plot(
                self._denv.dist / self._denv.threshold_radius[idx],
                norm_prof[idx](
                    self._denv.dist / self._denv.threshold_radius[idx]
                ),
                **plt_kws,
            )
        ax.set_xlabel(r"$r/R_{th}$")
        ax.set_ylabel(r"$\Delta(r)$")
        return ax

    def entropy(self, ax=None, **plt_kws):
        """Plot the entropy ``H(k)`` against ``k``.

        Parameters
        ----------
        ax : matplotlib.axes.Axes, optional
            Axes to draw on. Defaults to the current axes.
        **plt_kws
            Extra keyword arguments passed to ``ax.plot``.

        Returns
        -------
        matplotlib.axes.Axes
            The axes with the plot.
        """
        ax = plt.gca() if ax is None else ax

        ax.plot(self._denv.k_bins, self._denv.entropy, **plt_kws)
        ax.set_xlabel(r"$k$")
        ax.set_ylabel(r"$H(k)$")
        return ax
