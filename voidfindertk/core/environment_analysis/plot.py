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

import numpy as np

import seaborn as sns


# =============================================================================
# PLOTTER
# =============================================================================

@attrs.define(auto_attribs=True, slots=False)
class EnvironmentSizeAanalyzerPlotter:
    _esa: object
    _default_kind:str = "environment_size_analyzer"
    _cmap_bins:dict = attrs.field(init=False)



    # def xi_mu_s(
    #     self, analysis_parameter, sigma_bins, pi_bins, rv=False,
    #     sigma=0.01
    # ):
    #     plt_kws.setdefault('cmap', plt.get_cmap('RdBu_r'))
    #     plt_kws.setdefault('levels', 10)


    def xi_s_multipoles(
        self,
        analysis_parameter:str,
        mu_bins,
        s_bins,
        n,
        rv=False,
        dimension="1d",
        sigma=0.6,
        ax=None,
        n_min_elements=5,
        plot_type=None,
        **plt_kws
    ):
        plt_kws.setdefault('cmap', plt.get_cmap('RdBu_r'))
        plt_kws.setdefault('levels', 10)

        out = self._esa.xi_s_multipoles(
            analysis_parameter=analysis_parameter,
            mu_bins=mu_bins,
            s_bins=s_bins,
            n=n,
            rv=rv,
            sigma=sigma,
            n_min_elements=n_min_elements,
            )
        
        _cmap_bins = {
                "void_radius":self._esa._analysis_index.void_radius_bins,
                "mean_density":self._esa._analysis_index.mean_density_bins
            }

        ax = plot_interface(
            profile_type="xi_s_multipoles",
            dimension=dimension,
            profiles_matrix=out,
            analysis_parameter=analysis_parameter,
            rv=rv,
            cmap_bins=_cmap_bins, ax=ax,
            distance_unit=self._esa._vvp._distance_unit,
            velocity_unit=self._esa._vvp._velocity_unit,
            plot_type=plot_type,
            **plt_kws
            )
        return ax


    def velocity_dispersion(
        self,
        analysis_parameter:str,
        radial_bins,
        dispersion_axis="z",
        dimension="2d",
        rv=False,
        sigma=0.6,
        radial=False,
        ax=None,
        n_min_elements=5,
        plot_type=None,
        **plt_kws
    ):
        

        plt_kws.setdefault('cmap', plt.get_cmap('RdBu_r'))
        plt_kws.setdefault('levels', 10)

        out = self._esa.velocity_dispersion(
            analysis_parameter=analysis_parameter,
            radial_bins=radial_bins,
            rv=rv,
            sigma=sigma,
            radial=radial,
            n_min_elements=n_min_elements
            )
        
        dispersion_profile_axis = {
            "x":out.disp_x,
            "y":out.disp_y,
            "z":out.disp_z,
            "mean":out.disp_mean
        }

        # Wrapper
        out_ = SimpleNamespace(
            profiles=dispersion_profile_axis[dispersion_axis],
            radial_bins=out.radial_bins
        )

        _cmap_bins = {
                "void_radius":self._esa._analysis_index.void_radius_bins,
                "mean_density":self._esa._analysis_index.mean_density_bins
            }
        
        ax = plot_interface(
            profile_type="velocity_dispersion",
            dimension=dimension,
            profiles_matrix=out_,
            analysis_parameter=analysis_parameter,
            rv=rv,
            cmap_bins=_cmap_bins, ax=ax,
            distance_unit=self._esa._vvp._distance_unit,
            velocity_unit=self._esa._vvp._velocity_unit,
            plot_type=plot_type,
            **plt_kws
            )
        return ax

    def velocity_profile(
            self,
            analysis_parameter:str,
            radial_bins,
            dimension="2d",
            rv=False,
            sigma=0.6,
            ax=None,
            n_min_elements=5,
            plot_type=None,
            **plt_kws
            ):
        

        plt_kws.setdefault('cmap', plt.get_cmap('RdBu_r'))
        plt_kws.setdefault('levels', 10)

        # This only provides indexes of interested profiles.
        out = self._esa.velocity_profile(
            analysis_parameter=analysis_parameter,
            radial_bins=radial_bins,
            rv=rv,
            sigma=sigma,
            n_min_elements=n_min_elements
            )
        
        _cmap_bins = {
                "void_radius":self._esa._analysis_index.void_radius_bins,
                "mean_density":self._esa._analysis_index.mean_density_bins
            }


        ax = plot_interface(
            profile_type="velocity_profile",
            dimension=dimension,
            profiles_matrix=out,
            analysis_parameter=analysis_parameter,
            rv=rv,
            cmap_bins=_cmap_bins, ax=ax,
            distance_unit=self._esa._vvp._distance_unit,
            velocity_unit=self._esa._vvp._velocity_unit,
            plot_type=plot_type,
            **plt_kws
            )
        return ax


    def differential_density(
            self,
            analysis_parameter:str,
            radial_bins,
            dimension="2d",
            rv=False,
            sigma=0.6,
            ax=None,
            n_min_elements=5,
            plot_type=None,
            **plt_kws
            ):
        

        plt_kws.setdefault('cmap', plt.get_cmap('RdBu_r'))
        plt_kws.setdefault('levels', 10)

        # This only provides indexes of interested profiles.
        out = self._esa.differential_density(
            analysis_parameter=analysis_parameter,
            radial_bins=radial_bins,
            rv=rv,
            sigma=sigma,
            n_min_elements=n_min_elements,
            )
        
        _cmap_bins = {
                "void_radius":self._esa._analysis_index.void_radius_bins,
                "mean_density":self._esa._analysis_index.mean_density_bins
            }


        ax = plot_interface(
            profile_type="differential_density",
            dimension=dimension,
            profiles_matrix=out,
            analysis_parameter=analysis_parameter,
            rv=rv,
            cmap_bins=_cmap_bins, ax=ax,
            distance_unit=self._esa._vvp._distance_unit,
            velocity_unit=self._esa._vvp._velocity_unit,
            plot_type=plot_type,
            **plt_kws
            )
        return ax
    

    def integrated_density(
            self,
            radial_bins,
            #
            mean_density_bins,
            void_radius_bins,
            analysis_parameter,
            #
            index:list,
            rv=False,
            sigma=0.6,

            # Plots
            dimension="1d",
            ax=None,
            plot_type=None,
            **plt_kws
            ):


        plt_kws.setdefault('cmap', plt.get_cmap('RdBu_r'))
        plt_kws.setdefault('levels', 10)

        # This only provides indexes of interested profiles.
        out = self._esa.integrated_density(
            radial_bins=radial_bins,
            index=index,
            rv=rv,
            sigma=sigma,
            )
        
        _cmap_bins = {
                "void_radius":self._esa._void_radius_bins(void_radius_bins),
                "mean_density":self._esa._void_mean_density_bins(mean_density_bins)
            }



        ax = plot_interface(
            profile_type="integrated_density",
            dimension=dimension,
            profiles_matrix=out,
            analysis_parameter=analysis_parameter,
            rv=rv,
            cmap_bins=_cmap_bins, ax=ax,
            distance_unit=self._esa._vvp._distance_unit,
            velocity_unit=self._esa._vvp._velocity_unit,
            plot_type=plot_type,
            **plt_kws
            )
        return ax
    

    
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

        cmap = plt.colormaps['RdBu_r'].copy()
        cmap.set_bad(color='white')

        norm = Normalize(
            vmin=out.env_map, vmax=out.env_map) if norm is not None else norm

        pcm = ax.pcolormesh(
        out.dens_bins,
        out.rad_bins,
        # We mask env_map values to zero so we can have wite background
        np.ma.masked_where(out.env_map <= 0.005, out.env_map),
        shading="auto",
        cmap=cmap,
        norm=norm
        )

        ax.set_xlabel(r"$R_v$")
        ax.set_ylabel(r"$\bar{\Delta}$")

        if norm is None:
            ax.figure.colorbar(pcm, ax=ax, label="PDF")
        if percentile is not None:
            ax = _percentile_plotter(
                percentile_values=percentile,
                radius=self._rdg._void_radius,
                mean_density=self._rdg._void_mean_density,
                ax=ax
                )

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
LABELS = {
        "void_radius":r"$R_{void} [Mpc/h]$",
        "mean_density":r"$\bar{\Delta}$"
    }

def _mids(arr):
    return (arr[:-1] + arr[1:]) / 2


def plot_interface(
    profile_type,
    dimension,
    profiles_matrix,
    analysis_parameter,
    cmap_bins,
    rv,
    ax,
    velocity_unit="[km/s]",
    distance_unit="[Mpc/h]",
    plot_type=None,
    **plt_kws):



    if dimension=="2d":
        ax = _plot_matrix(
            profiles_matrix=profiles_matrix,
            analysis_parameter=analysis_parameter,
            cmap_bins=cmap_bins,
            ax=ax,
            **plt_kws
        )


    elif dimension=="1d":
        ax = _plot_single_wrapper(
            analysis_parameter=analysis_parameter,
            cmap_bins=cmap_bins,
            profiles_matrix=profiles_matrix,
            plot_type=plot_type,
            ax=ax,
            **plt_kws
        )


    ax = _set_labels(
        ax=ax,
        analysis_parameter=analysis_parameter,
        rv=rv,
        dimension=dimension,
        profile_type=profile_type,
        velocity_unit=velocity_unit,
        distance_unit=distance_unit
    )
    plt.tight_layout()
    return ax


def _plot_matrix(
    profiles_matrix,
    analysis_parameter,
    cmap_bins, ax=None, norm=None, **plot_kws):

    ax = plt.gca() if ax is None else ax

    levels = plot_kws['levels']

    parameter_mids = _mids(np.array(cmap_bins[analysis_parameter]))
    profile_radial_mids = _mids(profiles_matrix.radial_bins)


    x, y = np.meshgrid(parameter_mids, profile_radial_mids)
    z = profiles_matrix.profiles

    cf = ax.contourf(x, y, z, levels=levels, cmap=plot_kws["cmap"], norm=norm)
    cs = ax.contour(
    x, y, z,levels=levels, colors="black", linestyles="dashed")
    ax.clabel(cs, inline=True, fontsize=8, colors="black")
    cbar = ax.figure.colorbar(cf, ax=ax)
    ax.cbar = cbar

    return ax


def _plot_single_wrapper(analysis_parameter, cmap_bins, profiles_matrix, ax, plot_type, **plt_kws):
    if plot_type=="cbar":

        ax =  _plot_single(
            profile_namespace=profiles_matrix,
            cmap_bins=np.array(cmap_bins[analysis_parameter]),
            ax=ax, **plt_kws)
    elif plot_type=="line":
        # Removing default unused plt_kws
        plt_kws.pop("cmap")
        plt_kws.pop("levels")
        ax.plot(
            _mids(profiles_matrix.radial_bins),
            profiles_matrix.profiles.ravel() if profiles_matrix.profiles.ndim==2 else profiles_matrix.profiles,
            marker='o',
            markersize=5,
            linewidth=2.5,
            **plt_kws
        )
    else:
        raise ValueError(f"plot_type {plot_type} not recognized. Use 'cbar' or 'line'.")
    return ax


def _plot_single(profile_namespace, cmap_bins, ax, **plt_kws):
    ax = plt.gca() if ax is None else ax

    cmap = plt_kws['cmap']

    norm = plt.Normalize(vmin=cmap_bins.min(), vmax=cmap_bins.max())
    for profile, color in zip(profile_namespace.profiles.T, cmap_bins):
        ax.plot(
            _mids(profile_namespace.radial_bins),
            profile,
            color=cmap(norm(color))
            )
    
    # Colorbar
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array(cmap_bins)

    cbar = plt.colorbar(sm, ax=ax)
    ax.cbar = cbar

    return ax



def _set_labels(
        ax,
        analysis_parameter,
        rv,
        dimension,
        profile_type:str,
        velocity_unit:str,
        distance_unit:str,
        ):
    profile_type_ = {
        "integrated_density": r"$\Delta$",
        "differential_density": r"\delta",
        "velocity_profile": rf"$v(r) {velocity_unit}$",
        "velocity_dispersion": rf"$\sigma_v(r) {velocity_unit}$",
        "xi_s_multipoles":rf"$\xi(s)$"
    }
    if dimension=="2d":
        ax.set_xlabel(LABELS[analysis_parameter])
        ax.set_ylabel(rf"$d [{distance_unit}]$" if not rv else r"$R_v$")
    elif dimension=="1d":
        ax.set_xlabel(rf"$d [{distance_unit}]$" if not rv else r"$R_v$")
        ax.set_ylabel(profile_type_[profile_type])
    if hasattr(ax, "cbar"):
        ax.cbar.set_label(LABELS[analysis_parameter])
    return ax