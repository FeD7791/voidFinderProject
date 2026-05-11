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

"""Module for computing void velocity properties."""

# =============================================================================
# IMPORTS
# =============================================================================

import warnings

import attrs

import numpy as np

from ...box import Box
from ..counters.counter_abc import CountsWrapper
from ....utils import format_outputs, validators


# =============================================================================
# METHODS
# =============================================================================

# quiero un metodo que me de:
# 	- velocidad media de cada void basado en los trazadores entre [rv1 , rv2]
# 	- velocidad de los trazadores del void en observer frame
# 	- velocidad de los trazadores del void en void frame
	
# 	- velocidad radial de cada void en observer frame
# 	- velocidad radial de cada void en void frame
	
# 	- distribucion de la velocidad de los trazadores
	
# Para esto requerimos:
# 	- box.v_xyz_
# 	- counts.index
# 	- counts.xyz <--- Void centric 
	
# Debe retornar
# 	- v_mean : np.ndarray
# 	- velocity_obs : list of np.ndarray shape (n_tracers, 3)
# 	- velocity_vf : list of np.ndarray shape (n_tracers, 3)
# 	- rad_velocity_obs : list of np.ndarray shape (n_tracers, 3)
# 	- rad_velocity_vf : list of np.ndarray shape (n_tracers, 3)


# =============================================================================
# METHODS
# =============================================================================

@attrs.define
class VoidVelocity:
    _box:Box = attrs.field(
        validator=validators.attrs_validator(Box))
    _counts:CountsWrapper = attrs.field(
        validator=validators.attrs_validator(CountsWrapper))
    _radius:np.ndarray = attrs.field(
        validator=validators.attrs_validator(np.ndarray))

    _void_tracers_rep_index = attrs.field(init=False)
    _void_tracers_cnt_index = attrs.field(init=False)
    _n_tracers_voids = attrs.field(init=False)

    @property
    def box(self):
        return self._box
    @property
    def counts(self):
        return self._counts
    @property
    def radius(self):
        return self._radius

    def __attrs_post_init__(self):
        flat_idx, void_ids = _fast_concat(index=self._counts.index)
        self._void_tracers_rep_index = void_ids
        self._void_tracers_cnt_index = flat_idx
        self._n_tracers_voids = np.array(list(map(len, self._counts.index)))

    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)


    def _split_vector(self, arr):

        n_lenght_arr = self._n_tracers_voids
        return np.split(arr, np.cumsum(n_lenght_arr)[:-1])

    def velocity_mean(self, void_radius_range):
        vmean = _mean_velocity(
            box=self._box,
            counts=self._counts,
            range=void_radius_range,
            radius=self._radius
        )
        nan_values = np.where(np.all(np.isnan(vmean), axis=1))[0]
        if len(nan_values) > 0:
            warnings.warn(
                "Some v mean are nan values! Suggestion: Increase counts max_rad"
            )
        return vmean
    
    @property
    def obs_frame_velocity(self):
        v_xyz = self._box.v_xyz_[self._void_tracers_cnt_index]
        return self._split_vector(v_xyz)
    
    @property
    def obs_frame_radial_velocity(self):
        v_xyz = np.vstack(self.obs_frame_velocity)
        xyz = np.vstack(self._counts.xyz) # Void centric positions
        unit_vector = xyz / np.linalg.norm(xyz, axis=1)[:, None]
        v_rad = np.einsum("ij,ij->i", v_xyz, unit_vector)
        return self._split_vector(v_rad)
    
    
    def void_frame_velocity(self, v_mean:np.ndarray):
        if len(v_mean) != len(self._counts.index):
            raise ValueError("v_mean should have same size as n_voids")
        v_xyz = self._box.v_xyz_[self._void_tracers_cnt_index] - v_mean[self._void_tracers_rep_index]
        return self._split_vector(v_xyz)
    
    def void_frame_radial_velocity(self, vf_v_xyz:list):
        v_xyz = np.vstack(vf_v_xyz)
        xyz = np.vstack(self._counts.xyz) # Void centric positions
        unit_vector = xyz / np.linalg.norm(xyz, axis=1)[:, None]
        v_rad = np.einsum("ij,ij->i", v_xyz, unit_vector)
        return self._split_vector(v_rad)
    
    def pipeline(self, void_radius_range:tuple):
        with np.errstate(invalid='ignore'): 
            v_mean = self.velocity_mean(void_radius_range=void_radius_range)
            vf_v_xyz=self.void_frame_velocity(v_mean=v_mean)
            vf_rad_v=self.void_frame_radial_velocity(vf_v_xyz=vf_v_xyz)
            obs_v_xyz=self.obs_frame_velocity
            obs_rad_v=self.obs_frame_radial_velocity
        return format_outputs.Namespace(
            obs_v_xyz=obs_v_xyz,
            obs_rad_v=obs_rad_v,
            vf_v_xyz=vf_v_xyz,
            vf_rad_v=vf_rad_v,
            v_mean=v_mean
        )

    

# =============================================================================
# Utils
# =============================================================================


def _mean_velocity(box, counts, range, radius):

    v_xyz = box.v_xyz_
    dist = counts.dist
    index = counts.index
    radius = radius

    v_mean = []
    range_ = np.array([[range[0] * rv, range[1] * rv] for rv in radius])
    with np.errstate(invalid='ignore'): 
        # Returns nan on empty slices, this is spected depending on rad interval
        for d_, ran, idx in zip(dist, range_, index):
            v_mean.append(np.mean(
                v_xyz[idx][
                    np.where((d_ > ran[0]) & (d_ <= ran[1]))[0]], axis=0
            ))
    

    return np.array(v_mean)


def _fast_concat(index:list):
    """Provides a fast way to concatenate lists of indexes and obtain the\
    corresponding void ids.

    Parameters
    ----------
        index : counts.index

    Returns
    -------
        flat_idx : np.ndarray
            Concatenated list of indexes.
        void_ids : np.ndarray
            Array of void ids corresponding to each index in flat_idx.

    Notes
    -----
        If len(index)=k , then when len(arr:np.ndarray) = k you get 
        arr repeated elements based on index when arr[void_ids]

        Instead use flat_idx over box.v_xyz_, box.xyz_
    """
    flat_idx = np.concatenate(index)
    void_ids = np.repeat(
        np.arange(len(index)),
        [len(idx) for idx in index]
    )
    return flat_idx, void_ids