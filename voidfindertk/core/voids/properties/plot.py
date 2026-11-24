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

def voids_in_slab(centers, z_range):
    """Indices of the voids whose center lies in the slab
    ``z_range[0] <= z < z_range[1]`` (the selection of every slab plot)."""
    z = np.asarray(centers)[:, 2]
    return np.flatnonzero((z >= z_range[0]) & (z < z_range[1]))


def errorband(profile, bins, error, ax=None, **plot_kws):
    """Line plot with an asymmetric error band (``error = (pos, neg)``)."""
    ax = plt.gca() if ax is None else ax

    line, = ax.plot(bins, profile, **plot_kws)
    ax.fill_between(
        bins,
        profile + error[0],
        profile - error[1],
        alpha=0.3,
        color=line.get_color(),
    )
    return ax


@attrs.define(auto_attribs=True, slots=False)
class GlobalPropertiesPlotter:
    """Plotter of the joint radius-denv distribution (``Grid``).

    ``grid`` needs ``vsf_vef_dist``, ``bins_scheeme.vsf_bins`` and
    ``bins_scheeme.vef_bins``. The plots of each property and of its
    distribution live in that property's ``plots.py``.
    """

    _profile: object = attrs.field()

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def _joint_plotter_interface(self, ax, cmap):
        joint_map = self._profile.vsf_vef_dist
        norm = plt.Normalize(
            vmin=np.nanmin(joint_map), vmax=np.nanmax(joint_map)
        )
        return ax.pcolormesh(
            self._profile.bins_scheeme.vef_bins,
            self._profile.bins_scheeme.vsf_bins,
            np.ma.masked_invalid(joint_map),
            shading="auto",
            cmap=cmap,
            norm=norm,
        )

    # ── public plots ─────────────────────────────────────────────────────────
    def grid(self, ax=None, cmap="RdBu_r", label="PDF"):
        ax = plt.gca() if ax is None else ax
        pcm = self._joint_plotter_interface(ax=ax, cmap=cmap)
        return ax.figure.colorbar(pcm, ax=ax, label=label)
