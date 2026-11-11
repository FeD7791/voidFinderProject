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
from functools import wraps
import os
import psutil



import attrs

import numpy as np



from .....utils import format_outputs




# =============================================================================
# METHODS
# =============================================================================

def memory_profile(func):
    @wraps(func)
    def wrapper(*args, **kwargs):

        process = psutil.Process(os.getpid())

        mem_before = process.memory_info().rss / 1024**3

        result = func(*args, **kwargs)

        mem_after = process.memory_info().rss / 1024**3

        print(
            f"[MEM] {func.__name__}: "
            f"{mem_before:.2f} GB -> "
            f"{mem_after:.2f} GB "
            f"(Δ {mem_after - mem_before:+.2f} GB)"
        )

        return result

    return wrapper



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
    """
    flat_idx = np.concatenate(index)
    void_ids = np.repeat(
        np.arange(len(index)),
        [len(idx) for idx in index]
    )
    return flat_idx, void_ids



@attrs.define
class VoidProperties:
    """Computes void properties.

    Void properties are the following:

    void_radius : Radius of the voids.
    void_mean_dens : Integrated density contrast of each void
    dist : Distance of tracers of voids
    obs_v_xyz : Velocity of tracers in the observer frame
    vf_v_xyz : Velocity of tracers in the void frame
    obs_rad_v : Radial velocity of tracers in the observer frame
    vf_rad_v : Radial velocity of tracers in the void frame
    mu : Cosine of the angle between the line of sight and the vector that goes from the void center to the tracer
    s : Distance between the void center and the tracer
    sigma : Distance between the void center and the tracer in the plane of the sky
    pi : Distance between the void center and the tracer along the line of sight

    Very important notes:
    This class works on properties of a single void and uses a single list of
    void indexes to perform void stacking.
    """

    # Void dist properties
    _dist:list = attrs.field(init=False, default=None)

    _obs_v_xyz:list = attrs.field(init=False, default=None)
    _obs_rad_v:list = attrs.field(init=False, default=None)
    _vf_v_xyz:list = attrs.field(init=False, default=None)
    _vf_rad_v:list = attrs.field(init=False, default=None)

    # Void sigma pi, mu s properties
    _mu:list = attrs.field(init=False, default=None)
    _s:list = attrs.field(init=False, default=None)
    _sigma:list = attrs.field(init=False, default=None)
    _pi:list = attrs.field(init=False, default=None)


    # Utility
    _rep_index:np.ndarray = attrs.field(init=False, default=None)



    @property
    def dist(self):
        return self._dist
    @property
    def obs_v_xyz(self):
        return self._obs_v_xyz
    @property
    def obs_rad_v(self):
        return self._obs_rad_v
    @property
    def vf_v_xyz(self):
        return self._vf_v_xyz
    @property
    def vf_rad_v(self):
        return self._vf_rad_v
    @property
    def mu(self):
        return self._mu
    @property
    def s(self):
        return self._s
    @property
    def sigma(self):
        return self._sigma
    @property
    def pi(self):
        return self._pi
    @property
    def rep_index(self):
        return self._rep_index

    @memory_profile
    def _refactor(self):
        """To perform void stacking we work on concatenated properties
        just masking them so we pass from list of lists pattern to single
        np.ndarray
        """
        if self._dist is None:
            raise ValueError("Distance properties always should be computed")
        # Cast to np.float64 and remove nan values that can propagate
        if self._obs_v_xyz is not None:
            self._obs_v_xyz = np.vstack(self._obs_v_xyz).astype(np.float64)
            self._obs_v_xyz = np.nan_to_num(self._obs_v_xyz, nan=np.float64(0.0)) # Remove Nan
        if self._obs_rad_v is not None:
            self._obs_rad_v = np.concatenate(self._obs_rad_v).astype(np.float64)
            self._obs_rad_v = np.nan_to_num(self._obs_rad_v, nan=np.float64(0.0)) # Remove Nan
        if self._vf_v_xyz is not None:
            self._vf_v_xyz = np.vstack(self._vf_v_xyz).astype(np.float64)
            self._vf_v_xyz = np.nan_to_num(self._vf_v_xyz, nan=np.float64(0.0)) # Remove Nan
        if self._vf_rad_v is not None:
            self._vf_rad_v = np.concatenate(self._vf_rad_v).astype(np.float64)
            self._vf_rad_v = np.nan_to_num(self._vf_rad_v, nan=np.float64(0.0)) # Remove Nan
        if self._mu is not None:
            self._mu = np.concatenate(self._mu).astype(np.float64)
            self._mu = np.nan_to_num(self._mu, nan=np.float64(0.0)) # Remove Nan
        if self._s is not None:
            self._s = np.concatenate(self._s).astype(np.float64)
            self._s = np.nan_to_num(self._s, nan=np.float64(0.0)) # Remove Nan
        if self._sigma is not None:
            self._sigma = np.concatenate(self._sigma).astype(np.float64)
            self._sigma = np.nan_to_num(self._sigma, nan=np.float64(0.0)) # Remove Nan
        if self._pi is not None:
            self._pi = np.concatenate(self._pi).astype(np.float64)
            self._pi = np.nan_to_num(self._pi, nan=np.float64(0.0)) # Remove Nan

        _, rep_idx = _fast_concat(self._dist)
        self._dist = np.concatenate(self._dist).astype(np.float64)
        self._dist = np.nan_to_num(self._dist, nan=np.float64(0.0))
        self._rep_index = rep_idx



    
    def __repr__(self):
        return format_outputs.repr(self_class=self)
    

    def gather(self, voids):


        if "velocity" in voids.properties_.to_dict.keys():
            velocities=voids.properties_.velocity
            obs_v_xyz=velocities.obs_v_xyz
            vf_v_xyz =velocities.vf_v_xyz
            obs_rad_v=velocities.obs_rad_v
            vf_rad_v =velocities.vf_rad_v
        else: 
            obs_v_xyz=None
            vf_v_xyz=None
            obs_rad_v=None
            vf_rad_v=None

        counts=voids.counts_


        self._dist=counts.dist
        self._obs_v_xyz=obs_v_xyz
        self._obs_rad_v=obs_rad_v
        self._vf_v_xyz=vf_v_xyz
        self._vf_rad_v=vf_rad_v
        self._mu=counts.mu
        self._s=counts.s
        self._sigma=counts.sigma
        self._pi=counts.pi

        self._refactor()





    def get_properties(
            self, bins_scheeme, voids_indexes:np.ndarray, **kwargs):
        """Transforms current properties to data useful for stacked profiles
        such as integrated density, velocity, multipole moments, dispersions.
        """
        bins = bins_scheeme.radial_bins
        mu_s_bins = bins_scheeme.mu_s_bins
        sigma_pi_bins = bins_scheeme.sigma_pi_bins

        dist_properties = self._compute_dist_properties(
            bins=bins, voids_indexes=voids_indexes
            ) if bins is not None else None
        


        counts_sigma_pi_mu_s = self._compute_mu_s_sigma_pi_properties(
            mu_s_bins=mu_s_bins,
            sigma_pi_bins=sigma_pi_bins,
            voids_indexes=voids_indexes
            )
        return format_outputs.Namespace(
            n_tracers=dist_properties.n_tracers,
            n_voids=len(voids_indexes),

            obs_sum_vk=dist_properties.obs_sum_vk,
            obs_sum_vk_2=dist_properties.obs_sum_vk_2,
            obs_sum_rad_v=dist_properties.obs_sum_rad_v,

            vf_sum_vk=dist_properties.vf_sum_vk,
            vf_sum_vk_2=dist_properties.vf_sum_vk_2,
            vf_sum_rad_v=dist_properties.vf_sum_rad_v,
            n_tracers_sigma_pi=counts_sigma_pi_mu_s.n_tracers_sigma_pi,
            n_tracers_mu_s=counts_sigma_pi_mu_s.n_tracers_mu_s,
        )

        
    def _compute_velocity_properties(
            self, dist:np.ndarray, bins:np.ndarray, v_xyz:np.ndarray, rad_v:np.ndarray):
        sum_vx = np.histogram(dist, bins=bins, weights=v_xyz[:,0])[0]
        sum_vy = np.histogram(dist, bins=bins, weights=v_xyz[:,1])[0]
        sum_vz = np.histogram(dist, bins=bins, weights=v_xyz[:,2])[0]

        sum_vx_2 = np.histogram(dist, bins=bins, weights=v_xyz[:,0]**2)[0]
        sum_vy_2 = np.histogram(dist, bins=bins, weights=v_xyz[:,1]**2)[0]
        sum_vz_2 = np.histogram(dist, bins=bins, weights=v_xyz[:,2]**2)[0]
    
        sum_rad_v = np.histogram(dist, bins=bins, weights=rad_v)[0]

        return format_outputs.Namespace(
            sum_vk=format_outputs.Namespace(
                sum_vx=sum_vx,
                sum_vy=sum_vy,
                sum_vz=sum_vz
            ),
            sum_vk_2=format_outputs.Namespace(
                sum_vx_2=sum_vx_2,
                sum_vy_2=sum_vy_2,
                sum_vz_2=sum_vz_2
            ),
            sum_rad_v=sum_rad_v
        )



    def _compute_dist_properties(self, bins, voids_indexes:np.ndarray):

        mask = np.isin(self._rep_index, voids_indexes)
        n_tracers = np.histogram(self._dist[mask], bins=bins)[0]
        if self._obs_rad_v is not None and self._vf_rad_v is not None:


            # Observer frame
            obs_frame = self._compute_velocity_properties(
                dist=self._dist[mask],
                bins=bins,
                v_xyz=self._obs_v_xyz[mask],
                rad_v=self._obs_rad_v[mask]
            )

            # Void frame
            vf_frame = self._compute_velocity_properties(
                dist=self._dist[mask],
                bins=bins,
                v_xyz=self._vf_v_xyz[mask],
                rad_v=self._vf_rad_v[mask]
            )
        else:
            obs_frame = None
            vf_frame = None



        return format_outputs.Namespace(
            n_tracers=n_tracers,
            obs_sum_vk=obs_frame.sum_vk if obs_frame is not None else None,
            obs_sum_vk_2=obs_frame.sum_vk_2 if obs_frame is not None else None,
            obs_sum_rad_v=obs_frame.sum_rad_v if obs_frame is not None else None,
            vf_sum_vk=vf_frame.sum_vk if vf_frame is not None else None,
            vf_sum_vk_2=vf_frame.sum_vk_2 if vf_frame is not None else None,
            vf_sum_rad_v=vf_frame.sum_rad_v if vf_frame is not None else None
        )
    
    def _compute_mu_s_sigma_pi_properties(self, mu_s_bins, sigma_pi_bins, voids_indexes):

        mask = np.isin(self._rep_index, voids_indexes)

        if mu_s_bins is not None:

            n_tracers_mu_s = np.histogram2d(
                self._mu[mask],
                self._s[mask], bins=[mu_s_bins[0], mu_s_bins[1]])[0]

        else:
            n_tracers_mu_s = None



        if sigma_pi_bins is not None:

            n_tracers_sigma_pi = np.histogram2d(
                self._sigma[mask],
                self._pi[mask],
                bins=[sigma_pi_bins[0],
                sigma_pi_bins[1]])[0]

        else:
            n_tracers_sigma_pi = None

        return format_outputs.Namespace(
            n_tracers_mu_s=n_tracers_mu_s,
            n_tracers_sigma_pi=n_tracers_sigma_pi
        )