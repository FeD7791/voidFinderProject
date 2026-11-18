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
    """Plotter for global void property distributions.

    It works over any object exposing the attributes required by each method:

    - ``vsf``  : vsf, err_pos, err_neg, mask, bins_scheeme.vsf_bins
    - ``vef``  : vef, err_pos, err_neg, mask, bins_scheeme.vef_bins
    - ``grid`` : vsf_vef_dist, bins_scheeme.vsf_bins, bins_scheeme.vef_bins
    """

    _profile: object = attrs.field()

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    # ── generic interfaces ───────────────────────────────────────────────────
    def _plotter_interface(self, profile, bins, ax, error, **plot_kws):
        """Line plot with asymmetric error band."""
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
    def vsf(self, ax=None, **plot_kws):
        p = self._profile
        ax = self._plotter_interface(
            profile=p.vsf,
            bins=p.bins_scheeme.vsf_bins.mids[p.mask],
            error=(p.err_pos, p.err_neg),
            ax=ax,
            **plot_kws,
        )
        ax.set_xlabel(r"$R_v\,[Mpc/h]$")
        ax.set_ylabel(
            r"$\log_{10}\left(\frac{1}{V}\frac{dN_v}{d\log_{10}R_v}\right)$"
        )
        return ax

    def vef(self, ax=None, **plot_kws):
        p = self._profile
        ax = self._plotter_interface(
            profile=p.vef,
            bins=p.bins_scheeme.vef_bins.mids[p.mask],
            error=(p.err_pos, p.err_neg),
            ax=ax,
            **plot_kws,
        )
        ax.set_xlabel(r"$\Delta_{env}$")
        ax.set_ylabel(
            r"$\log_{10}\left(\frac{1}{V}\frac{dN_v}{d\Delta_{env}}\right)$"
        )
        return ax

    def grid(self, ax=None, cmap="RdBu_r", label="PDF"):
        ax = plt.gca() if ax is None else ax
        pcm = self._joint_plotter_interface(ax=ax, cmap=cmap)
        return ax.figure.colorbar(pcm, ax=ax, label=label)
