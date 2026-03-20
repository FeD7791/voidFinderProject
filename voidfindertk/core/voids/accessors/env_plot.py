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

# =============================================================================
# IMPORTS
# =============================================================================
from types import SimpleNamespace


import attrs

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import matplotlib.patches as patches

import numpy as np

import seaborn as sns


# =============================================================================
# PLOTTER
# =============================================================================

# =============================================================================
# GRID PLOTTER
# =============================================================================


@attrs.define(auto_attribs=True, slots=False)
class RadiusDensityGridPlotter:
    _rdg: object
    _default_kind:str = "radius_density_grid"

    def grid_joint_plot(
            self,
            density_percentile=None,
            radius_percentile=None,
            sigma=0.6,
            ):
        
        out = self._rdg.env_map(sigma=sigma)
        z = out.env_map,
        x = out.dens_bins,
        y = out.rad_bins

        g = sns.JointGrid(height=6, space=0)

        m = g.ax_joint.pcolormesh(
            x,
            y,
            z,
            cmap="RdBu_r",
            shading="auto"
        )

        g.ax_marg_x.plot(0.5 * (x[1:] + x[:-1]), z.mean(axis=0))
        g.ax_marg_y.plot(z.mean(axis=1), 0.5 * (y[1:] + y[:-1]))


        g.ax_joint.hist2d(
            self._rdg._mean_density_bins,
            self._rdg._void_radius_bins,
            bins=(
                self._rdg._mean_density_bins,
                self._rdg._void_radius_bins
            ),
            cmap="RdBu_r"
        )


        if density_percentile is not None:
            for val in density_percentile:
                g.ax_joint.axvline(x=val, color="blue", linestyle="--", linewidth=2)
        elif radius_percentile is not None:
            for val in radius_percentile:
                g.ax_joint.axhline(y=val, color="blue", linestyle="--", linewidth=2)

        g.set_axis_labels(self._rdg._mean_density_bins, self._rdg._void_radius_bins)
        return g
    

    def env_map(self, sigma=0.6, ax=None, norm=None, percentile=None):

        out = self._rdg.env_map(sigma=sigma)

        ax = plt.gca() if ax is None else ax

        pcm = _env_map(
            env_map=out.env_map,
            dens_bins=out.dens_bins,
            rad_bins=out.rad_bins,
            ax=ax, percentile=percentile, void_radius=self._rdg._void_radius,
            void_mean_density=self._rdg._void_mean_density,
            norm=norm
            )

        return pcm
    

# KEEP
def _env_map(
    *,
    env_map,
    dens_bins,
    rad_bins,
    ax,
    percentile,
    void_radius,
    void_mean_density,
    norm
    ):

    cmap = plt.colormaps['RdBu_r'].copy()
    cmap.set_bad(color='white')

    norm = Normalize(
        vmin=np.min(env_map), vmax=np.max(env_map)) if norm is None else norm

    pcm = ax.pcolormesh(
    dens_bins,
    rad_bins,
    # We mask env_map values to zero so we can have wite background
    np.ma.masked_where(env_map <= 0.005, env_map),
    shading="auto",
    cmap=cmap,
    norm=norm
    )

    # ax.set_ylabel(r"$R_v$")
    # ax.set_xlabel(r"$\bar{\Delta}$")

    if norm is None:
        ax.figure.colorbar(pcm, ax=ax, label="PDF")
    if percentile is not None:
        ax = _percentile_plotter(
            percentile_values=percentile,
            radius=void_radius,
            mean_density=void_mean_density,
            ax=ax
            )

    return pcm

def plot_single(profiles:list, radial_bins, global_cmap_bins, cmap_bins, ax):
    """Used for plotting single colorbar profiles."""
    ax = plt.gca() if ax is None else ax

    cmap = plt.get_cmap('RdBu_r')

    norm = plt.Normalize(
        vmin=global_cmap_bins.min(), vmax=global_cmap_bins.max())

    for profile, color in zip(profiles, cmap_bins):
        ax.plot(
            _mids(radial_bins),
            profile,
            color=cmap(norm(color))
            )
    
    # Colorbar
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array(cmap_bins)

    cbar = plt.colorbar(sm, ax=ax)
    ax.cbar = cbar

    return ax


def plot_single_2(profiles, radial_bins, cmap_bins, ax, *, norm, cmap):
    """Used for plotting multiple colorbar profiles."""
    ax = plt.gca() if ax is None else ax

    for profile, color in zip(profiles, cmap_bins):
        ax.plot(
            _mids(radial_bins),
            profile,
            color=cmap(norm(color))
        )

    return ax



@attrs.define(auto_attribs=True, slots=False)
class GridProfilePlotter:
    _gpp: object
    _default_kind = "grid_profile_plotter"

    def profile_plotter(
        self,
        mean_density_range,
        void_radius_range,
        n_min_elements,
        sigma=0.6,
        cmap_display="radius",
        ax=None
        ):

        out = self._gpp.profile(
        mean_density_range=mean_density_range,
        void_radius_range=void_radius_range,
        n_min_elements=n_min_elements,
        sigma=sigma,
        )

        profiles = out.profiles
        radial_bins = out.radial_bins

        if cmap_display=="radius":
            global_cmap_bins = self._gpp._grid._void_radius_bins
            cmap_bins = out.grid_radius_mids
        elif cmap_display=="density":
            global_cmap_bins = self._gpp._grid._mean_density_bins
            cmap_bins = out.grid_mean_dens_mids
        else: 
            raise ValueError(
                "cmap_display values are: { 'radius', 'density' }"
            )

        ax =  plot_single(
            profiles=profiles,
            radial_bins=radial_bins,
            global_cmap_bins=global_cmap_bins,
            cmap_bins=cmap_bins,
            ax=ax
        )
        # ax.set_xlabel(rf"$d [{self._gpp._distance_unit}]$")
        ax.set_ylabel(rf"$\Delta$")
        ax.cbar.set_label(
            r"$R_v$" if cmap_display=="radius" else r"$\overline{\Delta}$")
        
        return ax
    










def _add_patch_references(ax, delta_perc, radius_perc):

    square_reference = "A11 A12 A13\nA21 A22 A23\nA31 A32 A33"

    ax.annotate(f'{square_reference}', xy=(0.85, 0.65), xycoords='axes fraction',
            bbox=dict(boxstyle="round,pad=0.9", facecolor="red", alpha=0.1),
            fontsize=14, ha='center', va='center')
    
    rect = patches.Rectangle(
    (delta_perc[0], radius_perc[0]),        # bottom-left corner
    delta_perc[-1] - delta_perc[0], radius_perc[-1] - radius_perc[0],    # width & height
    linewidth=2,
    edgecolor='red',
    facecolor='gray',
    alpha=0.3
    )
    ax.add_patch(rect)

    return ax







def _percentile_plotter(percentile_values, radius, mean_density, ax):
    out = _percentile_calculator(
        percentile_values=percentile_values,
        radius=radius,
        mean_density=mean_density
    )

    for dens_perc, radius_perc in zip(out.mean_dens_perc, out.rad_perc):
        ax.axvline(dens_perc, color="black", linestyle="--", linewidth=2)
        ax.axhline(radius_perc, color="black", linestyle="--", linewidth=2)

    ax = _add_patch_references(
        ax=ax,
        delta_perc=out.mean_dens_perc,
        radius_perc=out.rad_perc,
        )

    return ax


def _percentile_calculator(percentile_values, radius, mean_density):
    rad_perc = np.percentile(radius, percentile_values)
    mean_dens_perc = np.percentile(mean_density, percentile_values)
    return SimpleNamespace(
        rad_perc=rad_perc,
        mean_dens_perc=mean_dens_perc
    )



# =============================================================================
# UTILS
# =============================================================================

def _mids(arr):
    return (arr[:-1] + arr[1:]) / 2



