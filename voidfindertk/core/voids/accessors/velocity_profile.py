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

"""Velocity Profile implementations."""

# =============================================================================
# IMPORTS
# =============================================================================
from collections.abc import Iterable

import attrs

from numba import njit

import numpy as np


from . import velocity_plot
from ..counters import counter_tools
from ....utils import format_outputs, validators
from .environment_analyzer import GridProfile, apply_smoothing


# =============================================================================
# FUNCTIONS
# =============================================================================

def interface(counts, box, range, radius):
    """
    Create velocity profile instances.

    Creates the appropriate VelocityProfile implementation based on the
    specified profile type and calculates mean velocities for normalization.

    Parameters
    ----------
    counts : object
        Counts object containing distance and index information for tracers.
    box : voidfindertk.box.Box
        Box object with the tracer properties.
    range : list or tuple, optional
        Radial range [min, max] for mean velocity calculation. If None,
        zero mean velocity is assumed.


    Returns
    -------
    VelocityProfile
        Concrete VoidVelocityProfile instance.

    """

    if range is None:
        # range = None means: observer frame
        v_mean = np.zeros(len(radius))
    else:
        # range = [min, max] means: void frame
        validators.is_iterable(obj=range, length=2)
        v_mean = counter_tools.mean_velocity(
            v_xyz_=box.v_xyz_, counts=counts, range=range, radius=radius
        )

    velocity=compute_velocity(
        v_xyz=box.v_xyz_, counts_index=counts.index, v_mean=v_mean
        )

    return VoidVelocityProfile(
        dist=counts.dist,
        rv_dist=counter_tools.void_radius_dist(counts=counts, radius=radius),
        rho_vel=counter_tools.radial_velocity(counts=counts, velocity=velocity),
        velocity=velocity,
        distance_unit=str(box.x.unit),
        velocity_unit=str(box.vx.unit)
    )



@attrs.define(repr=False)
class VoidVelocityProfile:

    _dist: object = attrs.field()
    _velocity: np.ndarray = attrs.field()
    _rv_dist: np.ndarray = attrs.field()
    _rho_vel: np.ndarray = attrs.field()
    _distance_unit: str = attrs.field()
    _velocity_unit: str = attrs.field()

    plot: "velocity_plot.VelocityProfilePlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: velocity_plot.VelocityProfilePlotter(self),
            takes_self=True,
        ),
    )
    # TODO: Build docstring for this object, also complete jackknife.
    def __repr__(self):
        """
        Return formatted string representation.

        Returns
        -------
        str
            Formatted representation of the velocity profile instance.
        """
        repr = format_outputs.repr(self_class=self)
        return repr
    
    def _index_handler(self, index):
        if index is None:
            index = np.arange(0, len(self._dist), 1)
        else:
            validators.isinstance_of(value=index, obj=Iterable, name="index")

            validators.array_dtype_validator(
                array=index, dtype=np.integer, name="index")

        return index


    def velocity_profile(self, bins, rv, index=None):
        validators.isinstance_of(value=bins, obj=Iterable, name="bins")
        rv_dist = [self._rv_dist[idx] for idx in self._index_handler(index)]
        dist = [self._dist[idx] for idx in self._index_handler(index)]
        rho_vel = [self._rho_vel[idx] for idx in self._index_handler(index)]

        profile_single, n_tracers_single, _ = _compute_profiles(
            bins=bins, rv=rv, rv_dist=rv_dist, dist=dist,
            rho_vel=rho_vel
        )

        profile_stacked = np.sum(profile_single, axis=0)
        n_tracers_stacked = np.sum(n_tracers_single, axis=0)

        n_tracers_single[n_tracers_single == 0] = 1
        n_tracers_stacked[n_tracers_stacked == 0] = 1


        return format_outputs.Namespace(
            radius=(bins[1:] + bins[:-1]) / 2,
            single=profile_single / n_tracers_single,
            stacked=profile_stacked / n_tracers_stacked,
            cov=0,
        )

    def velocity_dispersion(self, bins, radial=False, rv=False, index=None):

        validators.isinstance_of(value=bins, obj=Iterable, name="bins")

        if rv:
            dist = np.concatenate(
                [self._rv_dist[idx] for idx in self._index_handler(index)])
        else:
            dist = np.concatenate(
                [self._dist[idx] for idx in self._index_handler(index)]
            )

        if radial:
            prop = np.concatenate(
                [self._rho_vel[idx] for idx in self._index_handler(index)]
            )
        else:
            prop = np.concatenate(
                [self._velocity[idx] for idx in self._index_handler(index)]
            )

        stacked_output = _stack_voids_by_dist(
            concatenated_dist=dist,
            concatenated_property=prop,
            bins_=bins,
        )

        bins_ = stacked_output.bins

        std_values = []
        for i in [0, 1, 2]:
            props = [p_.T[i] for p_ in stacked_output.properties]
            std_values.append(np.array(list(map(np.nanstd, props))))

        std_values.append(
            np.array(list(map(np.nanstd, stacked_output.properties)))
        )

        return format_outputs.Namespace(
            radius=(bins_[1:] + bins_[:-1]) / 2,
            disp_x=std_values[0],
            disp_y=std_values[1],
            disp_z=std_values[2],
            disp_mean=std_values[3],
        )
    

    
    def grid_interface(self, grid, bins, rv, profile_type="velocity", **kwargs):

        if profile_type=="velocity":
            profile = self.velocity_profile(bins=bins, rv=rv, index=None)
            return GridVoidVelocityProfiles(
                profile=profile.single,
                bins=bins,
                grid=grid,
                velocity_unit=self._velocity_unit
            )
        elif profile_type=="dispersion":
            return GridVoidVelocityDispersion(
            profile=self,
            bins=bins,
            grid=grid,
            velocity_unit=self._velocity_unit,
            radial=False,
            rv=rv
        )
        else:
            raise ValueError("Not available profile_type")



@attrs.define
class GridVoidVelocityProfiles(GridProfile):
    _velocity_unit:str = attrs.field()

@attrs.define
class GridVoidVelocityDispersion(GridProfile):

    _radial:bool = attrs.field()
    _rv:bool = attrs.field()
    _velocity_unit:str = attrs.field()


    def profile(
        self,
        mean_density_range,
        void_radius_range,
        n_min_elements,
        sigma=0.6,
        ):

        params = self._grid.get_index(
                radius_range=void_radius_range,
                delta_range=mean_density_range,
                n_min_elements=n_min_elements
                )
        matrix_x=[]
        matrix_y=[]
        matrix_z=[]
        matrix_mean=[]
        for idx in params.index:
            profile = self._profile.velocity_dispersion(
                bins=self._bins, radial=self._radial, rv=self._rv, index=idx)
            matrix_x.append(profile.disp_x)
            matrix_y.append(profile.disp_y)
            matrix_z.append(profile.disp_z)
            matrix_mean.append(profile.disp_mean)

        return format_outputs.Namespace(
        profiles=apply_smoothing(matrices=matrix_z, sigma=sigma),
        radial_bins=self._bins,
        grid_radius_mids=params.radius_mids,
        grid_mean_dens_mids=params.mean_density_mids
        )




# =============================================================================
# UTILS
# =============================================================================

@njit
def compute_velocity(v_xyz, counts_index, v_mean):
    result = []
    for i, idx in enumerate(counts_index):
        diff = v_xyz[idx] - v_mean[i]
        result.append(diff)
    return result


def _velocity_profile(dist, rho_vel, bins):
    """Calculates the velocity profile for a void catalog.

    Parameters
    ----------
        dist : list of np.ndarray
            List containing the distances of tracers from void centers.
        velocity : list of np.ndarray
            List containting the velocities of tracers within voids.
        bins : np.ndarray
            Bins to compute the profile.
    
    Returns
    -------
        profile_sum : np.ndarray , shape (n_voids, n_bins)
            Sum of velocities in each bin for each void.
        n_tracers : np.ndarray , shape (n_voids, n_bins)
            Number of tracers in each bin for each void.
        std : np.ndarray , shape (n_voids, n_bins)
            Standard deviation of velocities in each bin for each void.

    Notes
    -----
        Profiles are computed as follows:
        1. Tracers within each void are binned according to their distance from
        the void center. We use an index to characterize the tracers belonging
        to different bins.
        2. For each void, we compute the sum of velocities and the number of
        tracers in each bin using the indexes obtained in step 1.
        3. Compute the standard deviation of velocities in each bin for each
        void.

    """

    bins_ = len(bins)
    # Get indexes of tracers per void, for different bins.
    digi_idx = [np.digitize(d_, bins) - 1 for d_ in dist]

    available_indexes = np.arange(bins_ - 1)
    profile_sum = []
    n_tracers = []
    std = []


    for v_, id_ in zip(rho_vel, digi_idx):


        n_tracers.append(
            np.bincount(
                id_, minlength=bins_ if isinstance(bins_, int) else len(bins_)
            )[:-1]
        )
        profile_sum.append([np.sum(v_[id_ == id]) for id in available_indexes])
        std.append([np.std(v_[id_ == id]) for id in available_indexes])



    profile_sum = np.array(profile_sum)
    n_tracers = np.array(n_tracers)
    return np.nan_to_num(profile_sum, nan=0), n_tracers, std


def _compute_profiles(bins, rv, rv_dist, dist, rho_vel):
    if rv:
        profile_, n_tracers_, std_ = _velocity_profile(
            dist=rv_dist, rho_vel=rho_vel, bins=bins
        )

    else:
        profile_, n_tracers_, std_= _velocity_profile(
            dist=dist, rho_vel=rho_vel, bins=bins
        )
    return profile_, n_tracers_, std_


def _stack_voids_by_dist(*, concatenated_dist, concatenated_property, bins_):

    rbin = np.arange(len(bins_))

    digitize_index = np.digitize(concatenated_dist, bins=bins_) - 1

    props_per_bin = []
    for i in rbin[:-1]:
        props_per_bin.append(concatenated_property[digitize_index == i])
    return format_outputs.Namespace(bins=bins_, properties=props_per_bin)
