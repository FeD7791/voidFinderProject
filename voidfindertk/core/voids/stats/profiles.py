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

Users do not call these functions directly: a ``VoidStatisticsResult``
returns :class:`Profiles` objects, and each one can plot itself::

    result = VoidStatistics(bins_scheeme)(voids)

    single = result.single()                     # one row per void
    groups = result.stack([idx_a, idx_b])        # one row per group
    by_prop = result.stacked(bins_properties)    # one Profiles per property

    by_prop.radius.integrated_density            # (n_radius_bins, n_r)
    by_prop.radius.plot.integrated_density()     # see ``_plots.ProfilePlots``
"""

# =============================================================================
# IMPORTS
# =============================================================================

import pickle
from functools import wraps

import attrs

import numpy as np

import scipy

from ._plots import ProfilePlots
from ...binning import BinArray
from ....utils import format_outputs

# =============================================================================
# PROFILES FROM SUMS
# =============================================================================


def compute_profiles(
    n_voids,
    sums,
    bins_scheeme,
    catalog_mean_dens,
    maps=True,
    property_binning=None,
    property_name=None,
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
    property_binning : BinArray, optional
        Bins of the property used to build the groups, one bin per group.
        Only for stacking by property; used by the plots for the colours,
        the colorbar and the y axis of the maps.
    property_name : str, optional
        Name of that property (``properties_`` name, e.g. ``"radius"``),
        used by the plots to label it.

    Returns
    -------
    Profiles
        Every profile has shape ``(n_groups, ...)``; missing quantities are
        ``None``.
    """
    n_voids = np.asarray(n_voids, dtype=float)
    radial_volume = bins_scheeme.radial_volume
    n_tracers = sums.get("n_tracers")
    # Tracers of the voids with a known velocity (void-frame profiles).
    vf_n_tracers = sums.get("vf_n_tracers")

    def velocity_sums(frame):
        return [
            sums.get(f"{frame}_{name}")
            for name in (
                "sum_vx",
                "sum_vy",
                "sum_vz",
                "sum_vx_2",
                "sum_vy_2",
                "sum_vz_2",
            )
        ]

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
            xi_mu_s = _finite_or_zero(
                _xi_map(
                    n_voids,
                    sums.get("n_tracers_mu_s"),
                    bins_scheeme.mu_s_volume,
                    catalog_mean_dens,
                )
            )
            xi_sigma_pi = _finite_or_zero(
                _xi_map(
                    n_voids,
                    sums.get("n_tracers_sigma_pi"),
                    bins_scheeme.sigma_pi_volume,
                    catalog_mean_dens,
                )
            )
            profiles.update(
                {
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
                }
            )

    return Profiles(
        bins_scheeme=bins_scheeme,
        property_binning=property_binning,
        property_name=property_name,
        **profiles,
    )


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
    n_tracers, volume, catalog_mean_dens, n_voids
):
    rho = n_tracers / volume
    return (rho / n_voids[:, None]) / catalog_mean_dens - 1


@none_cheking
def _radial_velocity_profile(n_tracers, sum_radial_v):
    return sum_radial_v / n_tracers


@none_cheking
def _velocity_dispersion_profile(
    n_tracers, sum_vx, sum_vy, sum_vz, sum_vx_2, sum_vy_2, sum_vz_2
):
    dispersion_x = np.sqrt(sum_vx_2 / n_tracers - (sum_vx / n_tracers) ** 2)
    dispersion_y = np.sqrt(sum_vy_2 / n_tracers - (sum_vy / n_tracers) ** 2)
    dispersion_z = np.sqrt(sum_vz_2 / n_tracers - (sum_vz / n_tracers) ** 2)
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
class Profiles:
    """Profiles of a set of voids or groups of voids, with plots.

    Every profile is an array with one row per void (``single``) or per
    group (``stack``, ``stacked``) and one column per bin. Quantities that
    could not be computed are ``None``. Build it through
    ``VoidStatisticsResult``, not by hand.

    Attributes
    ----------
    integrated_density, diff_density : numpy.ndarray, shape (n, n_r)
        Integrated and differential density contrast on the radial bins.
    obs_frame_radial_velocity, void_frame_radial_velocity : numpy.ndarray
        Mean radial velocity of the tracers, shape (n, n_r), in the observer
        or in the void frame (NaN for voids without velocity).
    obs_frame_velocity_{x,y,z}_dispersion : numpy.ndarray, shape (n, n_r)
        Velocity dispersion of the tracers in the observer frame.
    void_frame_velocity_{x,y,z}_dispersion : numpy.ndarray, shape (n, n_r)
        Velocity dispersion of the tracers in the void frame.
    xi_mu_s_map : numpy.ndarray, shape (n, n_mu, n_s)
        Correlation function on the ``(mu, s)`` bins. Stacked only.
    xi_sigma_pi_map : numpy.ndarray, shape (n, n_sigma, n_pi)
        Correlation function on the ``(sigma, pi)`` bins. Stacked only.
    monopole_moment, dipole_moment, quadrupole_moment : numpy.ndarray
        Multipoles of ``xi_mu_s_map``, shape (n, n_s). Stacked only.
    bins_scheeme : BinsScheeme
        Bins of every profile.
    property_binning : BinArray or None
        Bins of the stacking property, one per row. ``None`` for single
        profiles and for ``stack`` with custom groups.
    property_name : str or None
        Name of the stacking property (e.g. ``"radius"``).
    plot : ProfilePlots
        Plotter with one method per profile.

    Examples
    --------
    >>> profiles = result.stacked({"radius": edges}).radius
    >>> profiles.integrated_density.shape
    (2, 7)
    >>> profiles.plot.integrated_density()            # curves + colorbar
    >>> profiles.plot.quadrupole_moment(kind="2d")    # contour map
    """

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

    # Mids and bins
    _bins_scheeme = attrs.field(default=None)

    # color parameter
    _property_binning = attrs.field(default=None)
    _property_name = attrs.field(default=None)

    @property
    def integrated_density(self):
        """Integrated density contrast, shape (n, n_r)."""
        return self._integrated_density

    @property
    def diff_density(self):
        """Differential density contrast, shape (n, n_r)."""
        return self._diff_density

    @property
    def obs_frame_radial_velocity(self):
        """Mean radial velocity, observer frame, (n, n_r)."""
        return self._obs_frame_radial_velocity

    @property
    def void_frame_radial_velocity(self):
        """Mean radial velocity, void frame, (n, n_r)."""
        return self._void_frame_radial_velocity

    @property
    def obs_frame_velocity_x_dispersion(self):
        """X velocity dispersion, observer frame."""
        return self._obs_frame_velocity_x_dispersion

    @property
    def obs_frame_velocity_y_dispersion(self):
        """Y velocity dispersion, observer frame."""
        return self._obs_frame_velocity_y_dispersion

    @property
    def obs_frame_velocity_z_dispersion(self):
        """Z velocity dispersion, observer frame."""
        return self._obs_frame_velocity_z_dispersion

    @property
    def void_frame_velocity_x_dispersion(self):
        """X velocity dispersion, void frame."""
        return self._void_frame_velocity_x_dispersion

    @property
    def void_frame_velocity_y_dispersion(self):
        """Y velocity dispersion, void frame."""
        return self._void_frame_velocity_y_dispersion

    @property
    def void_frame_velocity_z_dispersion(self):
        """Z velocity dispersion, void frame."""
        return self._void_frame_velocity_z_dispersion

    @property
    def monopole_moment(self):
        """Monopole of xi(mu, s), shape (n, n_s). Stacked only."""
        return self._monopole_moment

    @property
    def dipole_moment(self):
        """Dipole of xi(mu, s), shape (n, n_s). Stacked only."""
        return self._dipole_moment

    @property
    def quadrupole_moment(self):
        """Quadrupole of xi(mu, s), shape (n, n_s). Stacked only."""
        return self._quadrupole_moment

    @property
    def xi_mu_s_map(self):
        """Correlation map xi(mu, s), (n, n_mu, n_s). Stacked only."""
        return self._xi_mu_s_map

    @property
    def xi_sigma_pi_map(self):
        """Correlation map xi(sigma, pi), (n, n_sigma, n_pi)."""
        return self._xi_sigma_pi_map

    @property
    def bins_scheeme(self):
        """Bins of every profile (BinsScheeme)."""
        return self._bins_scheeme

    @property
    def property_binning(self):
        """Bins of the stacking property, or None."""
        return self._property_binning

    @property
    def property_name(self):
        """Name of the stacking property, or None."""
        return self._property_name

    plot: "ProfilePlots" = attrs.field(
        init=False,
        default=attrs.Factory(ProfilePlots, takes_self=True),
    )

    def __repr__(self):
        """Return the string representation."""
        return format_outputs.repr(self_class=self)

    def to_pickle(self, filename, **kwargs):
        """Save the profiles to a pickle file.

        Parameters
        ----------
        filename : str or path-like
            Output file, e.g. ``path/to/dir/profiles.pkl``.
        **kwargs
            Passed to ``pickle.dump``.
        """
        with open(filename, "wb") as f:
            pickle.dump(self, f, **kwargs)
