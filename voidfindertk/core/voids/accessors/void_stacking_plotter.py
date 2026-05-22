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

"""Plotter for void_stacking module."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import matplotlib.pyplot as plt

import numpy as np

import seaborn as sns

from ....utils import accabc, plot_utils, format_outputs

# =============================================================================
# ACCESSORS
# =============================================================================
@attrs.define(auto_attribs=True, slots=False)
class CorrelationMaps:
    _profileplotter: object = attrs.field()
    _default_kind = "correlation_maps"
    _profile:object = attrs.field(init=False)

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def __attrs_post_init__(self):
        self._profile = self._profileplotter._profile


@attrs.define(auto_attribs=True, slots=False)
class GlobalPropertiesPlotter(accabc.AccessorABC):
    _profileplotter: object = attrs.field()
    _default_kind = "global_properties_plotter"
    _profile:object = attrs.field(init=False)

    def __attrs_post_init__(self):
        self._profile = self._profileplotter._profile

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def _joint_plotter_interface(self, ax, cmap):


        joint_map=self._profile.vsf_vef_dist

        norm = plt.Normalize(vmin=np.nanmin(joint_map), vmax=np.nanmax(joint_map))

        pcm = ax.pcolormesh(
        self._profile._bins_scheeme._vef_bins,
        self._profile._bins_scheeme._vsf_bins,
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
        profile = self._profile.vsf
        return self._plotter_interface(
            profile=profile.vsf,
            bins=self._profile._bins_scheeme.vsf_mids[profile.mask],
            error=(profile.err_pos, profile.err_neg),
            ax=ax,
            **plot_kws)
    
    def vef(self, ax=None, **plot_kws):
        profile = self._profile.vef
        return self._plotter_interface(
            profile=profile.vef,
            bins=self._profile._bins_scheeme.vef_mids[profile.mask],
            error=(profile.err_pos, profile.err_neg),
            ax=ax,
            **plot_kws)
    
    def grid(self, ax=None, cmap='RdBu_r', label="PDF"):
        ax = plt.gca() if ax is None else ax
        pcm = self._joint_plotter_interface(ax=ax, cmap=cmap)
        return ax.figure.colorbar(pcm, ax=ax, label=label)
    


@attrs.define(auto_attribs=True, slots=False)
class PanelProfiles(accabc.AccessorABC):
    _profileplotter: object = attrs.field()
    _default_kind = "panel_1d_plotter"
    _profile:object = attrs.field(init=False)

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def __attrs_post_init__(self):
        self._profile = self._profileplotter._profile

    def _panel_plot(
            self,
            profile:list,
            shape:tuple,
            profile_index:list,
            **plt_kws
            ):
        if shape[0]*shape[1]!=len(profile):
            raise ValueError("Not apropiated shape")
        fig, axes = plt.subplots(
            shape[0],
            shape[1],
            figsize=(5*shape[1], 5*shape[0]),
            sharex=True,
            sharey=True,
            constrained_layout=True
            )

        for ax, prof in zip(axes.ravel(), [profile[idx] for idx in profile_index]):
            ax.plot(
                self._profile._bins_scheeme.mids_radial_bins,
                prof,
                **plt_kws
                )
        return axes

    def _preamble_interface(
        self, profile, shape, profile_index=None, ax=None , **plot_kws):

        if profile_index is None:
            profile_index = np.arange(len(profile))

        ax = self._panel_plot(
            profile=profile,
            shape=shape,
            profile_index=profile_index,
            **plot_kws
            )
        return ax
    
    def integrated_density(self, ax=None, **plot_kws):
        profile = self._profile._integrated_density
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)
    
    def diff_density(self, ax=None, **plot_kws):
        profile = self._profile._diff_density
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)

    def obs_frame_radial_velocity(self, ax=None, **plot_kws):
        profile = self._profile._obs_frame_radial_velocity
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)

    def void_frame_radial_velocity(self, ax=None, **plot_kws):
        profile = self._profile._void_frame_radial_velocity
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)
    
    def void_frame_velocity_z_dispersion(self, ax=None, **plot_kws):
        profile = self._profile._void_frame_velocity_z_dispersion
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)

    def obs_frame_velocity_z_dispersion(self, ax=None, **plot_kws):
        profile = self._profile._obs_frame_velocity_z_dispersion
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)
    
    def monopole_moment(self, ax=None, **plot_kws):
        profile = self._profile._monopole_moment
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)
    
    def dipole_moment(self, ax=None, **plot_kws):
        profile = self._profile._dipole_moment
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)

    def quadrupole_moment(self, ax=None, **plot_kws):
        profile = self._profile._quadrupole_moment
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)


@attrs.define(auto_attribs=True, slots=False)
class Cbar1DPlotter(accabc.AccessorABC):
    _profileplotter: object = attrs.field()
    _default_kind = "cbar_1d_plotter"
    _profile:object = attrs.field(init=False)

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def __attrs_post_init__(self):
        self._profile = self._profileplotter._profile


    def _colorbar_plot(
            self,
            profile:list,
            color_parameter:list,
            ax,
            cmap,
            colorbar_label,
            **plot_kws):
        """Plots several profiles, corresponding each to some color_parameter.

        For example if profiles are from a radial grid stacking then each
        profile corresponds to a radial bin.
        """
        if len(profile) != len(color_parameter):
            raise ValueError(
                "profile and color_parameter must have the same length")
        
        # 1. Get cmap
        cmap = plt.get_cmap(cmap)

        # 2. Get axis
        ax = plt.gca() if ax is None else ax

        # 3. Build Normalization
        norm = plt.Normalize(
            vmin=min(color_parameter), vmax=max(color_parameter)
            )
        
        # 4. Plot profiles
        for prof, color in zip(profile, color_parameter):
            ax.plot(
                self._profile._bins_scheeme.mids_radial_bins,
                prof, color=cmap(norm(color)), **plot_kws)
            
        # 5. Colorbar
        fig = ax.figure
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        fig.colorbar(sm, ax=ax, label=colorbar_label)
        
        # 6 Return values
        return ax
    
    def _preamble_interface(
            self, profile, cbar_param, ax=None , **plot_kws):

        plot_kws.setdefault('cmap', 'RdBu_r')
        plot_kws.setdefault('colorbar_label', 'grid parameter')

        cmap_kwargs = {
            key: plot_kws.pop(key) for key in [
                'cmap','colorbar_label'] if key in plot_kws}

        ax = self._colorbar_plot(
            profile=profile,
            color_parameter=cbar_param,
            ax=ax,
            cmap=cmap_kwargs['cmap'],
            colorbar_label=cmap_kwargs['colorbar_label'],
            **plot_kws)

        return ax
    

    def integrated_density(self, ax=None, **plot_kws):
        profile = self._profile._integrated_density
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)
    
    def diff_density(self, ax=None, **plot_kws):
        profile = self._profile._diff_density
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)

    def obs_frame_radial_velocity(self, ax=None, **plot_kws):
        profile = self._profile._obs_frame_radial_velocity
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)

    def void_frame_radial_velocity(self, ax=None, **plot_kws):
        profile = self._profile._void_frame_radial_velocity
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)
    
    def void_frame_velocity_z_dispersion(self, ax=None, **plot_kws):
        profile = self._profile._void_frame_velocity_z_dispersion
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)

    def obs_frame_velocity_z_dispersion(self, ax=None, **plot_kws):
        profile = self._profile._obs_frame_velocity_z_dispersion
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)
    
    def monopole_moment(self, ax=None, **plot_kws):
        profile = self._profile._monopole_moment
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)
    
    def dipole_moment(self, ax=None, **plot_kws):
        profile = self._profile._dipole_moment
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)

    def quadrupole_moment(self, ax=None, **plot_kws):
        profile = self._profile._quadrupole_moment
        return self._preamble_interface(profile=profile, ax=ax, **plot_kws)


@attrs.define(auto_attribs=True, slots=False)
class ProfilePlotter(accabc.AccessorABC):
    _profile: object = attrs.field()
    _default_kind = "void_profile_plotter"


    _panel: "PanelProfiles" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: PanelProfiles(
                self,
                ),
            takes_self=True),
    )


    _globalp: "GlobalPropertiesPlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: GlobalPropertiesPlotter(
                self,
                ),
            takes_self=True),
    )



    # Ploter for radial grid parameters
    _cbar: "Cbar1DPlotter" = attrs.field(
    init=False,
    default=attrs.Factory(
        lambda self: Cbar1DPlotter(self),
        takes_self=True),
    )



    _corr_map: "CorrelationMaps" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: CorrelationMaps(self),
            takes_self=True,
        ),
    )

    @property
    def cbar(self):
        return self._cbar
    @property
    def corr_map(self):
        return self._corr_map
    @property
    def globalp(self):
        return self._globalp
    @property
    def panel(self):
        return self._panel
    

    def __repr__(self):
        return format_outputs.repr(self_class=self)






# =============================================================================
# UTILS
# =============================================================================

    def _correlation_maps(
        self,

        bins_mids,
        profile,
        levels,
        ax=None,
        **plot_kws
    ):

        a_mids, b_mids = bins_mids
        plot_kws.setdefault("colorbar", True)


        contour_kws, fcontour_kws, cbar_levels = (
            plot_utils.vgcf_xi_map_plot_input_handler(plot_kws=plot_kws)
        )


        output = profile


        # Set varables

        ax = plt.gca() if ax is None else ax

        x, y = np.meshgrid(a_mids, b_mids)

        z = output.xi_stacked.T

        cf = ax.contourf(x, y, z, levels=levels)
        cs = ax.contour(x, y, z)

        if plot_kws["colorbar"]:
            ax.clabel(cs, inline=True, fontsize=8, colors="black")
            cbar = ax.figure.colorbar(cf, ax=ax)
            cbar.set_label(r"$\xi(\mu, s)$")

        return ax