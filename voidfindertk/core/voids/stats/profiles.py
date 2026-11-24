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

"""Void profiles from binned sums.

Profiles are computed for groups of voids. Every input array has the groups
on its first axis: one row per group. A single void is a group of one, so the
same functions produce individual and stacked profiles.
"""

# =============================================================================
# IMPORTS
# =============================================================================

from functools import wraps
import pickle


import attrs

import numpy as np

import scipy


from ...binning import BinArray
from .plots import ProfilePlotter
from ....utils import format_outputs


# =============================================================================
# PROFILES FROM SUMS
# =============================================================================


def compute_profiles(
    n_voids, sums, bins_scheeme, catalog_mean_dens, maps=True
):
    """Profiles of groups of voids from their binned sums.

    Parameters
    ----------
    n_voids : numpy.ndarray, shape (n_groups,)
        Number of voids in each group.
    sums : dict of str -> numpy.ndarray
        Group sums, each of shape ``(n_groups, ...)`` (see
        ``VoidSums.group``).
    bins_scheeme : BinsScheeme
    catalog_mean_dens : float
        Mean tracer density used to normalise densities.
    maps : bool, default True
        Whether to compute the correlation maps and their multipoles.

    Returns
    -------
    StackedProfiles
        Every profile has shape ``(n_groups, ...)``; missing quantities are
        ``None``.
    """
    n_voids = np.asarray(n_voids, dtype=float)
    radial_volume = bins_scheeme.radial_volume
    n_tracers = sums.get("n_tracers")
    # Tracers of the voids with a known velocity (void-frame profiles).
    vf_n_tracers = sums.get("vf_n_tracers")

    def velocity_sums(frame):
        return [sums.get(f"{frame}_{name}") for name in (
            "sum_vx", "sum_vy", "sum_vz", "sum_vx_2", "sum_vy_2", "sum_vz_2"
        )]

    with np.errstate(divide="ignore", invalid="ignore"):
        vf_disp = _velocity_dispersion_profile(
            vf_n_tracers, *velocity_sums("vf")
        ) or (None, None, None)
        obs_disp = _velocity_dispersion_profile(
            n_tracers, *velocity_sums("obs")
        ) or (None, None, None)

        profiles = {
            "integrated_density": _integrated_density_profile(
                n_tracers, radial_volume, catalog_mean_dens, n_voids
            ),
            "diff_density": _differential_density_profile(
                n_tracers, radial_volume, catalog_mean_dens, n_voids
            ),
            "void_frame_radial_velocity": _radial_velocity_profile(
                vf_n_tracers, sums.get("vf_sum_rad_v")
            ),
            "obs_frame_radial_velocity": _radial_velocity_profile(
                n_tracers, sums.get("obs_sum_rad_v")
            ),
            "void_frame_velocity_x_dispersion": vf_disp[0],
            "void_frame_velocity_y_dispersion": vf_disp[1],
            "void_frame_velocity_z_dispersion": vf_disp[2],
            "obs_frame_velocity_x_dispersion": obs_disp[0],
            "obs_frame_velocity_y_dispersion": obs_disp[1],
            "obs_frame_velocity_z_dispersion": obs_disp[2],
        }

        if maps:
            xi_mu_s = _finite_or_zero(_xi_map(
                n_voids, sums.get("n_tracers_mu_s"),
                bins_scheeme.mu_s_volume, catalog_mean_dens,
            ))
            xi_sigma_pi = _finite_or_zero(_xi_map(
                n_voids, sums.get("n_tracers_sigma_pi"),
                bins_scheeme.sigma_pi_volume, catalog_mean_dens,
            ))
            profiles.update({
                "xi_mu_s_map": xi_mu_s,
                "xi_sigma_pi_map": xi_sigma_pi,
                "monopole_moment": _xi_multipoles(
                    0, xi_mu_s, bins_scheeme.mu_s_bins
                ),
                "dipole_moment": _xi_multipoles(
                    1, xi_mu_s, bins_scheeme.mu_s_bins
                ),
                "quadrupole_moment": _xi_multipoles(
                    2, xi_mu_s, bins_scheeme.mu_s_bins
                ),
            })

    return StackedProfiles(bins_scheeme=bins_scheeme, **profiles)


# =============================================================================
# PROFILE HELPERS (groups on the first axis)
# =============================================================================


def _none_arguments_helper(elements):
    args_ = []
    for arg in elements:
        if isinstance(arg, BinArray):
            args_.append(arg.values)
        else:
            args_.append(arg)
    return args_


def none_cheking(func):
    """Return None when any argument is None."""
    @wraps(func)
    def wrapper(*args, **kwargs):
        if any(x is None for x in _none_arguments_helper(elements=args)):
            return None
        if any(
            x is None for x in _none_arguments_helper(elements=kwargs.values())
        ):
            return None
        return func(*args, **kwargs)
    return wrapper


def _finite_or_zero(arr):
    return None if arr is None else np.where(np.isfinite(arr), arr, 0.0)


@none_cheking
def _integrated_density_profile(n_tracers, volume, catalog_mean_dens, n_voids):
    rho = np.cumsum(n_tracers, axis=-1) / np.cumsum(volume)
    return (rho / n_voids[:, None]) / catalog_mean_dens - 1


@none_cheking
def _differential_density_profile(
        n_tracers, volume, catalog_mean_dens, n_voids):
    rho = n_tracers / volume
    return (rho / n_voids[:, None]) / catalog_mean_dens - 1


@none_cheking
def _radial_velocity_profile(n_tracers, sum_radial_v):
    return sum_radial_v / n_tracers


@none_cheking
def _velocity_dispersion_profile(
        n_tracers, sum_vx, sum_vy, sum_vz, sum_vx_2, sum_vy_2, sum_vz_2):
    dispersion_x = np.sqrt(sum_vx_2 / n_tracers - (sum_vx / n_tracers)**2)
    dispersion_y = np.sqrt(sum_vy_2 / n_tracers - (sum_vy / n_tracers)**2)
    dispersion_z = np.sqrt(sum_vz_2 / n_tracers - (sum_vz / n_tracers)**2)
    return dispersion_x, dispersion_y, dispersion_z


@none_cheking
def _xi_map(n_voids, n_tracers, volume, catalog_mean_dens):
    dr = n_voids[:, None, None] * volume[None] * catalog_mean_dens
    return n_tracers / dr - 1


@none_cheking
def _xi_multipoles(n, xi, mu_s_bins):
    """Multipole ``n`` of each (mu, s) map, shape (n_groups, n_s).

    ``xi`` is constant inside each mu bin, so

        xi_n(s) = (2n + 1) / 2 * sum_i xi_i(s) * integral_{bin i} P_n(mu) dmu

    with the integral of the Legendre polynomial P_n computed exactly over
    each bin. Exact for a binned xi; works for non-uniform mu bins.
    """
    mu_edges = np.asarray(mu_s_bins[0], dtype=float)
    primitive = scipy.special.legendre(n).integ()
    weights = primitive(mu_edges[1:]) - primitive(mu_edges[:-1])
    return (2 * n + 1) / 2 * np.einsum("gms,m->gs", xi, weights)


# =============================================================================
# STACKED PROFILES
# =============================================================================


@attrs.define(repr=False)
class StackedProfiles:
    # Profiles
    _integrated_density = attrs.field(default=None)
    _diff_density = attrs.field(default=None)

    _obs_frame_radial_velocity = attrs.field(default=None)
    _void_frame_radial_velocity = attrs.field(default=None)

    _obs_frame_velocity_x_dispersion = attrs.field(default=None)
    _obs_frame_velocity_y_dispersion = attrs.field(default=None)
    _obs_frame_velocity_z_dispersion = attrs.field(default=None)

    _void_frame_velocity_x_dispersion = attrs.field(default=None)
    _void_frame_velocity_y_dispersion = attrs.field(default=None)
    _void_frame_velocity_z_dispersion = attrs.field(default=None)

    _monopole_moment = attrs.field(default=None)
    _dipole_moment = attrs.field(default=None)
    _quadrupole_moment = attrs.field(default=None)

    _xi_mu_s_map = attrs.field(default=None)
    _xi_sigma_pi_map = attrs.field(default=None)
    _vsf = attrs.field(default=None)
    _vef = attrs.field(default=None)
    _vsf_vef_dist = attrs.field(default=None)

    # Mids and bins
    _bins_scheeme = attrs.field(default=None)

    # color parameter
    _grid_parameter = attrs.field(default=None)



    @property
    def integrated_density(void_stacking):
        return void_stacking._integrated_density
    @property
    def diff_density(void_stacking):
        return void_stacking._diff_density

    @property
    def obs_frame_radial_velocity(void_stacking):
        return void_stacking._obs_frame_radial_velocity
    @property
    def void_frame_radial_velocity(void_stacking):
        return void_stacking._void_frame_radial_velocity


    @property
    def obs_frame_velocity_x_dispersion(void_stacking):
        return void_stacking._obs_frame_velocity_x_dispersion
    @property
    def obs_frame_velocity_y_dispersion(void_stacking):
        return void_stacking._obs_frame_velocity_y_dispersion
    @property
    def obs_frame_velocity_z_dispersion(void_stacking):
        return void_stacking._obs_frame_velocity_z_dispersion


    @property
    def void_frame_velocity_x_dispersion(void_stacking):
        return void_stacking._void_frame_velocity_x_dispersion
    @property
    def void_frame_velocity_y_dispersion(void_stacking):
        return void_stacking._void_frame_velocity_y_dispersion
    @property
    def void_frame_velocity_z_dispersion(void_stacking):
        return void_stacking._void_frame_velocity_z_dispersion
    

    @property
    def monopole_moment(void_stacking):
        return void_stacking._monopole_moment
    @property
    def dipole_moment(void_stacking):
        return void_stacking._dipole_moment
    @property
    def quadrupole_moment(void_stacking):
        return void_stacking._quadrupole_moment
    

    @property
    def xi_mu_s_map(void_stacking):
        return void_stacking._xi_mu_s_map
    @property
    def xi_sigma_pi_map(void_stacking):
        return void_stacking._xi_sigma_pi_map


    @property
    def vsf(void_stacking):
        return void_stacking._vsf
    @property
    def vef(void_stacking):
        return void_stacking._vef
    @property
    def vsf_vef_dist(void_stacking):
        return void_stacking._vsf_vef_dist

    @property
    def bins_scheeme(void_stacking):
        return void_stacking._bins_scheeme


    plot: "ProfilePlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda void_stacking: ProfilePlotter(void_stacking),
            takes_self=True,
        ),
    )

    def __repr__(void_stacking):
        return format_outputs.repr(self_class=void_stacking)

    def to_pickle(void_stacking, filename, **kwargs):
        """Save Void to pickle.

        Parameters
        ----------
            filename: pathlike object, str.
                Directory where the object is saved.
        Notes
        -----
            filename = path/to/dir/void.pkl
        """
        with open(filename, "wb") as f:
            pickle.dump(void_stacking, f, **kwargs)