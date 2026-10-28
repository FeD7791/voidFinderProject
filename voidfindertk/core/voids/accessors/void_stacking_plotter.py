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
from matplotlib.colors import Normalize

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

    def _plotter_interface(
            self,
            xi,
            ax,
            levels,
            label,
            a_bins,
            b_bins,
            kind,
            norm,
            **plt_kws):

        return _correlation_maps(
            a_mids=a_bins.mids,
            b_mids=b_bins.mids,
            xi=xi,
            levels=levels,
            ax=ax,
            label=label,
            kind=kind,
            norm=norm,
            **plt_kws
    )

    def xi_sigma_pi_map(self, index, ax=None, **plt_kws):

        sigma_bins = self._profile._bins_scheeme.sigma_pi_bins[0]
        pi_bins = self._profile._bins_scheeme.sigma_pi_bins[1]


        plt_kws.setdefault("levels", 10)
        plt_kws.setdefault("xlim", None)
        plt_kws.setdefault("ylim", None)
        plt_kws.setdefault("vmin", -1)
        plt_kws.setdefault("vmax", 1)

        xi = self._profile.xi_sigma_pi_map
        norm = Normalize(
            vmin=plt_kws["vmin"],
            vmax=plt_kws["vmax"]
            )
        
        plt_kws.update({
            "levels": np.linspace(
                plt_kws["vmin"],
                plt_kws["vmax"],
                plt_kws["levels"],
            )
        })




            
        ax_ = self._plotter_interface(
            xi=xi[index].T,
            ax=ax,
            a_bins=sigma_bins,
            b_bins=pi_bins,
            kind="symmetric",
            label=r"$\xi(\sigma, \pi)$",
            norm=norm,
            **plt_kws
        )
        ax_.set_xlim(plt_kws["xlim"])
        ax_.set_ylim(plt_kws["ylim"])

        
        return ax_
    
    def xi_mu_s_map(self, index, ax=None, **plt_kws):


        mu_bins = self._profile._bins_scheeme.mu_s_bins[0]
        s_bins = self._profile._bins_scheeme.mu_s_bins[1]


        plt_kws.setdefault("levels", 10)
        plt_kws.setdefault("xlim", None)
        plt_kws.setdefault("ylim", None)
        plt_kws.setdefault("vmin", -1)
        plt_kws.setdefault("vmax", 1)


        xi = self._profile.xi_mu_s_map

        norm = Normalize(
            vmin=plt_kws["vmin"],
            vmax=plt_kws["vmax"]
            )
        
        plt_kws.update({
            "levels": np.linspace(
                plt_kws["vmin"],
                plt_kws["vmax"],
                plt_kws["levels"],
            )
        })


            
        ax_ = self._plotter_interface(
            xi=xi[index].T,
            ax=ax,
            a_bins=mu_bins,
            b_bins=s_bins,
            label=r"$\xi(\mu, s)$",
            kind=None,
            norm=norm,
            **plt_kws
        )

        ax_.set_xlim(plt_kws["xlim"])
        ax_.set_ylim(plt_kws["ylim"])


            
        return ax_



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
            bins=self._profile._bins_scheeme.vsf_bins.mids[profile.mask],
            error=(profile.err_pos, profile.err_neg),
            ax=ax,
            **plot_kws)
    
    def vef(self, ax=None, **plot_kws):
        profile = self._profile.vef
        return self._plotter_interface(
            profile=profile.vef,
            bins=self._profile._bins_scheeme.vef_bins.mids[profile.mask],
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
            bins:list,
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
            constrained_layout=True,
            squeeze=False
            )

        for ax, prof in zip(
            axes.ravel() if isinstance(axes, np.ndarray) else ax,
            [profile[idx] for idx in profile_index]):
            ax.plot(
                bins,
                prof,
                **plt_kws
                )
        return axes

    def _preamble_interface(
        self,
        profile,
        shape,
        bins=None,
        profile_index=None, ax=None , **plot_kws
        ):

        if profile_index is None:
            profile_index = np.arange(len(profile))

        bins =(
        self._profile._bins_scheeme.radial_bins.mids if bins is None else bins
        )


        ax = self._panel_plot(
            bins=bins,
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
        return self._preamble_interface(
            profile=profile,
            bins=self._profile._bins_scheeme.mu_s_bins[1].mids,
            ax=ax, **plot_kws)
    
    def dipole_moment(self, ax=None, **plot_kws):
        profile = self._profile._dipole_moment
        return self._preamble_interface(
            profile=profile,
            bins=self._profile._bins_scheeme.mu_s_bins[1].mids,
            ax=ax, **plot_kws)

    def quadrupole_moment(self, ax=None, **plot_kws):
        profile = self._profile._quadrupole_moment
        return self._preamble_interface(
            profile=profile,
            bins=self._profile._bins_scheeme.mu_s_bins[1].mids,
            ax=ax, **plot_kws)


@attrs.define(auto_attribs=True, slots=False)
class Cbar1DPlotter(accabc.AccessorABC):
    _profileplotter: object = attrs.field()
    _default_kind = "cbar_1d_plotter"
    _profile:object = attrs.field(init=False)

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def __attrs_post_init__(self):
        self._profile = self._profileplotter._profile

    def _index_selector(self, value):
        if isinstance(value, str):
            if value=="all":
                return np.arange(len(self._profile.integrated_density))
            else:
                raise ValueError("Index must be 'all' or a list or an array of indexes")
        elif isinstance(value, np.ndarray):
            return value
        elif isinstance(value, list):
            return np.array(value)
        else: 
            raise ValueError(
                "value must be 'all' or a list or an array of indexes")


    def _colorbar_plot(
            self,
            profile:list,
            color_parameter:list,
            color_parameter2:list,
            ax,
            cmap,
            colorbar_label,
            mids,
            normalize,
            **plot_kws):
        """Plots several profiles, corresponding each to some color_parameter.

        For example if profiles are from a radial grid stacking then each
        profile corresponds to a radial bin.
        """
        if len(profile) != len(color_parameter2):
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
        for idx, (prof, color) in enumerate(zip(profile, color_parameter2)):
            ax.plot(
                mids if normalize is None else mids / normalize[idx],
                prof, color=cmap(norm(color)), **plot_kws)
            
        # 5. Colorbar
        fig = ax.figure
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        fig.colorbar(sm, ax=ax, label=colorbar_label)
        
        # 6 Return values
        return ax
    
    def _preamble_interface(
            self,
            profile,
            mids,
            index,
            cbar_param="environ", ax=None , **plot_kws):

        plot_kws.setdefault('cmap', 'RdBu_r')
        plot_kws.setdefault('colorbar_label', 'grid parameter')
        plot_kws.setdefault('normalize', False)



        if cbar_param=="environ":
            cbar_param_ = cbar_param = self._profile.bins_scheeme.grid_mean_dens_bins.mids
        elif cbar_param=="radius":
            cbar_param_ = self._profile.bins_scheeme.grid_radius_bins.mids
        else:
            raise ValueError("Valid cbar_param are: environ ; radius")


        cmap_kwargs = {
            key: plot_kws.pop(key) for key in [
                'cmap','colorbar_label'] if key in plot_kws}
        
        norm_value = plot_kws.pop('normalize')

        ax = self._colorbar_plot(
            profile=[profile[idx] for idx in index],
            color_parameter=cbar_param_,
            color_parameter2=[cbar_param_[idx] for idx in index],
            ax=ax,
            cmap=cmap_kwargs['cmap'],
            colorbar_label=cmap_kwargs['colorbar_label'],
            mids=mids,
            normalize=cbar_param_ if norm_value else None,
            **plot_kws)

        return ax
    

    def integrated_density(self, index="all", ax=None, **plot_kws):
        profile = self._profile._integrated_density
        return self._preamble_interface(
            profile=profile,
            mids=self._profile._bins_scheeme.radial_bins.mids,
            index=self._index_selector(index),
            ax=ax,
            **plot_kws)
    
    def diff_density(self, index="all", ax=None, **plot_kws):
        profile = self._profile._diff_density
        return self._preamble_interface(
            profile=profile,
            mids=self._profile._bins_scheeme.radial_bins.mids,
            index=self._index_selector(index),
            ax=ax,
            **plot_kws)

    def obs_frame_radial_velocity(self, index="all", ax=None, **plot_kws):
        profile = self._profile._obs_frame_radial_velocity
        return self._preamble_interface(
            profile=profile,
            mids=self._profile._bins_scheeme.radial_bins.mids,
            index=self._index_selector(index),
            ax=ax, **plot_kws)

    def void_frame_radial_velocity(self, index="all", ax=None, **plot_kws):
        profile = self._profile._void_frame_radial_velocity
        return self._preamble_interface(profile=profile,
            mids=self._profile._bins_scheeme.radial_bins.mids,
            index=self._index_selector(index),
            ax=ax, **plot_kws)
    
    def void_frame_velocity_z_dispersion(self, index="all", ax=None, **plot_kws):
        profile = self._profile._void_frame_velocity_z_dispersion
        return self._preamble_interface(
            profile=profile,
            mids=self._profile._bins_scheeme.radial_bins.mids,
            index=self._index_selector(index),
            ax=ax, **plot_kws)

    def obs_frame_velocity_z_dispersion(self, index="all", ax=None, **plot_kws):
        profile = self._profile._obs_frame_velocity_z_dispersion
        return self._preamble_interface(
            profile=profile,
            mids=self._profile._bins_scheeme.radial_bins.mids,
            index=self._index_selector(index),
            ax=ax, **plot_kws)
    
    def monopole_moment(self, index="all", ax=None, **plot_kws):
        profile = self._profile._monopole_moment
        return self._preamble_interface(
            profile=profile,
            mids=self._profile._bins_scheeme.mu_s_bins[1].mids,
            index=self._index_selector(index),
            ax=ax,
            **plot_kws)
    
    def dipole_moment(self, index="all", ax=None, **plot_kws):
        profile = self._profile._dipole_moment
        return self._preamble_interface(
            profile=profile,
            mids=self._profile._bins_scheeme.mu_s_bins[1].mids,
            index=self._index_selector(index),
            ax=ax,
            **plot_kws)

    def quadrupole_moment(self, index="all", ax=None, **plot_kws):
        profile = self._profile._quadrupole_moment
        return self._preamble_interface(
            profile=profile,
            mids=self._profile._bins_scheeme.mu_s_bins[1].mids,
            index=self._index_selector(index),
            ax=ax,
            **plot_kws)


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
    a_mids,
    b_mids,
    xi,
    levels,
    ax=None,
    label=r"$\xi(\mu, s)$",
    kind="symmetric",
    norm=None,
    **plt_kws
):

    ax = plt.gca() if ax is None else ax

    x, y = np.meshgrid(a_mids, b_mids)


    if kind=="symmetric":
        x, y = np.meshgrid(
        np.concatenate((-a_mids[::-1], a_mids)),
        np.concatenate((-b_mids[::-1], b_mids)),
        )
        z = _xi_full(xi=xi)
    else:
        z = xi

    cf = ax.contourf(x, y, z, levels=levels, cmap="RdBu_r", norm=norm)
    cs = ax.contour(x, y, z)


    ax.clabel(cs, inline=True, fontsize=8, colors="black")
    cbar = ax.figure.colorbar(cf, ax=ax)
    cbar.set_label(label)

    return ax



def _xi_full(xi):
    xi_full = np.hstack(
            (  # Mirror now along the y axis
                np.flip(
                    # Stack the two 1/4s row-wise (Vertical stack)
                    np.vstack(
                        (
                            # mirroring 1/4 from IV quadrant to I quadrant
                            # This is mirroring along the x axis
                            np.flip(xi, axis=0),
                            # Original 1/4 in the IV quadrant
                            xi,
                        )
                    ),
                    axis=1,
                ),
                np.vstack((np.flip(xi, axis=0), xi)),
            )
        )
    return xi_full