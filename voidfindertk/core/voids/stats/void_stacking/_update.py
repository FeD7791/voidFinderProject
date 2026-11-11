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



import attrs

import numpy as np



from .....utils import format_outputs




# =============================================================================
# METHODS
# =============================================================================



@attrs.define(repr=False)
class UpdateProperties:

    # Init Parameters
    _length_init_parameter = attrs.field(default=None)
    _shape_mu_s_init_parameter = attrs.field(default=None)
    _shape_sigma_pi_init_parameter = attrs.field(default=None)


    # Update parameters
    _n_tracers = attrs.field(init=False, default=None) # Environment number of tracers
    _n_voids = attrs.field(init=False, default=None)
    _n_tracers_sigma_pi = attrs.field(init=False, default=None)
    _n_tracers_mu_s = attrs.field(init=False, default=None)

    # Observer Frame
    _obs_sum_rad_v = attrs.field(init=False, default=None)
    _obs_sum_vx = attrs.field(init=False, default=None)
    _obs_sum_vx_2 = attrs.field(init=False, default=None)
    _obs_sum_vy = attrs.field(init=False, default=None)
    _obs_sum_vy_2 = attrs.field(init=False, default=None)
    _obs_sum_vz = attrs.field(init=False, default=None)
    _obs_sum_vz_2 = attrs.field(init=False, default=None)

    # Void Frame
    _vf_sum_rad_v = attrs.field(init=False, default=None)
    _vf_sum_vx = attrs.field(init=False, default=None)
    _vf_sum_vx_2 = attrs.field(init=False, default=None)
    _vf_sum_vy = attrs.field(init=False, default=None)
    _vf_sum_vy_2 = attrs.field(init=False, default=None)
    _vf_sum_vz = attrs.field(init=False, default=None)
    _vf_sum_vz_2 = attrs.field(init=False, default=None)


    # Initialization Properties:
    @property
    def length_init_parameter(self):
        return self._length_init_parameter
    @property
    def shape_mu_s_init_parameter(self):
        return self._shape_mu_s_init_parameter
    @property
    def shape_sigma_pi_init_parameter(self):
        return self._shape_sigma_pi_init_parameter

    # Update parameters
    @property
    def n_tracers(self):
        return self._n_tracers
    @property
    def n_voids(self):
        return self._n_voids
    @property
    def n_tracers_sigma_pi(self):
        return self._n_tracers_sigma_pi
    @property
    def n_tracers_mu_s(self):
        return self._n_tracers_mu_s
    
    # Observer Frame Properties
    @property
    def obs_sum_rad_v(self):
        return self._obs_sum_rad_v
    @property
    def obs_sum_vx(self):
        return self._obs_sum_vx
    @property
    def obs_sum_vx_2(self):
        return self._obs_sum_vx_2
    @property
    def obs_sum_vy(self):
        return self._obs_sum_vy
    @property
    def obs_sum_vy_2(self):
        return self._obs_sum_vy_2
    @property
    def obs_sum_vz(self):
        return self._obs_sum_vz
    @property
    def obs_sum_vz_2(self):
        return self._obs_sum_vz_2
    
    # Void Frame Properties
    @property
    def vf_sum_rad_v(self):
        return self._vf_sum_rad_v
    @property
    def vf_sum_vx(self):
        return self._vf_sum_vx
    @property
    def vf_sum_vx_2(self):
        return self._vf_sum_vx_2
    @property
    def vf_sum_vy(self):
        return self._vf_sum_vy
    @property
    def vf_sum_vy_2(self):
        return self._vf_sum_vy_2
    @property
    def vf_sum_vz(self):
        return self._vf_sum_vz
    @property
    def vf_sum_vz_2(self):
        return self._vf_sum_vz_2



    def __attrs_post_init__(self):
        """Main idea here is:
        All values are initialized as zero, those not updated will
        remain zero
        """
        if self._length_init_parameter is not None:
            self._n_tracers = np.zeros(
                self._length_init_parameter, dtype=np.int64)

            self._vf_sum_vx = np.zeros(self._length_init_parameter)
            self._vf_sum_vy = np.zeros(self._length_init_parameter)
            self._vf_sum_vz = np.zeros(self._length_init_parameter)
            self._vf_sum_vx_2 = np.zeros(self._length_init_parameter)
            self._vf_sum_vy_2 = np.zeros(self._length_init_parameter)
            self._vf_sum_vz_2 = np.zeros(self._length_init_parameter)
            self._vf_sum_rad_v = np.zeros(self._length_init_parameter)

            self._obs_sum_vx = np.zeros(self._length_init_parameter)
            self._obs_sum_vy = np.zeros(self._length_init_parameter)
            self._obs_sum_vz = np.zeros(self._length_init_parameter)
            self._obs_sum_vx_2 = np.zeros(self._length_init_parameter)
            self._obs_sum_vy_2 = np.zeros(self._length_init_parameter)
            self._obs_sum_vz_2 = np.zeros(self._length_init_parameter)
            self._obs_sum_rad_v = np.zeros(self._length_init_parameter)


        if self._shape_mu_s_init_parameter is not None:
            self._n_tracers_mu_s = np.zeros(
                self._shape_mu_s_init_parameter, dtype=np.int64)
        if self._shape_sigma_pi_init_parameter is not None:
            self._n_tracers_sigma_pi = np.zeros(
                self._shape_sigma_pi_init_parameter, dtype=np.int64)

        self._n_voids = np.int64(0)


    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def update(self, properties):
        self._update_n_tracers(properties.n_tracers)
        self._update_n_voids(properties.n_voids)
        self._update_n_tracers_sigma_pi(properties.n_tracers_sigma_pi)
        self._update_n_tracers_mu_s(properties.n_tracers_mu_s)

        self._update_obs_sum_vk(properties.obs_sum_vk)
        self._update_obs_sum_vk_2(properties.obs_sum_vk_2)
        self._update_obs_rad_v(properties.obs_sum_rad_v)

        self._update_vf_sum_vk(properties.vf_sum_vk)
        self._update_vf_sum_vk_2(properties.vf_sum_vk_2)
        self._update_vf_rad_v(properties.vf_sum_rad_v)





    def _update_n_tracers(self, n_tracers:np.ndarray):
        if n_tracers is not None:
            self._n_tracers = self._n_tracers + n_tracers

    def _update_n_voids(self, n_voids:np.ndarray):
        if n_voids is not None:
            self._n_voids = self._n_voids + n_voids

    def _update_n_tracers_sigma_pi(self, n_tracers_sigma_pi:np.ndarray):
        """Asume 2d array"""
        if n_tracers_sigma_pi is not None:
            self._n_tracers_sigma_pi = self._n_tracers_sigma_pi + n_tracers_sigma_pi

    def _update_n_tracers_mu_s(self, n_tracers_mu_s:np.ndarray):
        """Asume 2d array"""
        if n_tracers_mu_s is not None:
            self._n_tracers_mu_s = self._n_tracers_mu_s + n_tracers_mu_s


    def _update_obs_sum_vk(self, sum_vk:np.ndarray):
        if sum_vk is not None:
            self._obs_sum_vx = self._obs_sum_vx + sum_vk.sum_vx
            self._obs_sum_vy = self._obs_sum_vy + sum_vk.sum_vy
            self._obs_sum_vz = self._obs_sum_vz + sum_vk.sum_vz

    def _update_obs_sum_vk_2(self, sum_vk_2:np.ndarray):
        if sum_vk_2 is not None:
            self._obs_sum_vx_2 = self._obs_sum_vx_2 + sum_vk_2.sum_vx_2
            self._obs_sum_vy_2 = self._obs_sum_vy_2 + sum_vk_2.sum_vy_2
            self._obs_sum_vz_2 = self._obs_sum_vz_2 + sum_vk_2.sum_vz_2

    def _update_obs_rad_v(self, sum_rad_v:np.ndarray):
        if sum_rad_v is not None:
            self._obs_sum_rad_v = self._obs_sum_rad_v + sum_rad_v


    def _update_vf_sum_vk(self, sum_vk:np.ndarray):
        if sum_vk is not None:
            self._vf_sum_vx = self._vf_sum_vx + sum_vk.sum_vx
            self._vf_sum_vy = self._vf_sum_vy + sum_vk.sum_vy
            self._vf_sum_vz = self._vf_sum_vz + sum_vk.sum_vz

    def _update_vf_sum_vk_2(self, sum_vk_2:np.ndarray):
        if sum_vk_2 is not None:
            self._vf_sum_vx_2 = self._vf_sum_vx_2 + sum_vk_2.sum_vx_2
            self._vf_sum_vy_2 = self._vf_sum_vy_2 + sum_vk_2.sum_vy_2
            self._vf_sum_vz_2 = self._vf_sum_vz_2 + sum_vk_2.sum_vz_2

    def _update_vf_rad_v(self, sum_rad_v:np.ndarray):
        if sum_rad_v is not None:
            self._vf_sum_rad_v = self._vf_sum_rad_v + sum_rad_v