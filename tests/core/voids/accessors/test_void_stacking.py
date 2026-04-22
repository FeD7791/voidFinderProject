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

"""Void Stacking test suite."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

from voidfindertk.core.voids.accessors import void_stacking

# =============================================================================
# TESTS
# =============================================================================

def test_binscheeme():

    binsscheeme_1 = void_stacking.BinsScheeme(
        radial_bins=np.linspace(0,50,50),
        mu_s_bins=(np.linspace(-1,1,10), np.linspace(0,50,50)),
        sigma_pi_bins=(np.linspace(0,50,50), np.linspace(0,50,50)),
        vsf_bins=np.linspace(0,50,40),
        vef_bins=np.linspace(-1,1,6),
        grid_radius_bins=np.linspace(0,50,50),
        grid_mean_dens_bins=np.linspace(-1,1,50)
    )
    binsscheeme_2 = void_stacking.BinsScheeme()

    assert len(binsscheeme_1.volume_radial_bins)==49
    assert binsscheeme_1.volume_bins_mu_s.shape==(9,49)
    assert binsscheeme_1.volume_bins_sigma_pi.shape==(49,49)
    assert len(binsscheeme_1.volume_bins_vsf)==39
    assert len(binsscheeme_1.volume_bins_vef)==5

    assert binsscheeme_2.volume_radial_bins==None
    assert binsscheeme_2.volume_bins_mu_s==None
    assert binsscheeme_2.volume_bins_sigma_pi==None
    assert binsscheeme_2.volume_bins_vef==None
    assert binsscheeme_2.volume_bins_vsf==None


def test_void_properties(sparkling_voids):
    sparkling_voids = sparkling_voids.perform_nn_search(
        max_rad=10, search_type="fixed_scale"
    )
    sparkling_voids = sparkling_voids.voids_velocity()
    sparkling_voids = sparkling_voids.grid(
        void_radius_bins=np.linspace(0, 60, 20),
        mean_density_bins=np.linspace(-1,1, 20),
    )

    binsscheeme = void_stacking.BinsScheeme(
        radial_bins=np.linspace(0,50,50),
        mu_s_bins=(np.linspace(-1,1,10), np.linspace(0,50,50)),
        sigma_pi_bins=(np.linspace(0,50,50), np.linspace(0,50,50)),
        vsf_bins=np.linspace(0,50,40),
        vef_bins=np.linspace(-1,1,6),
        grid_radius_bins=np.linspace(0,50,50),
        grid_mean_dens_bins=np.linspace(-1,1,50)
    )

    void_prop = void_stacking.VoidProperties(
    n_voids=len(sparkling_voids),
    void_radius=sparkling_voids.extra_.radius,
    void_mean_dens=sparkling_voids.extra_.grid.void_mean_density,
    dist=sparkling_voids.counts_.dist,
    obs_v_xyz=sparkling_voids.extra_.velocity.obs_v_xyz,
    obs_rad_v=sparkling_voids.extra_.velocity.obs_rad_v,
    vf_v_xyz=sparkling_voids.extra_.velocity.vf_v_xyz,
    vf_rad_v=sparkling_voids.extra_.velocity.vf_rad_v,
    mu=sparkling_voids.counts_.mu,
    s=sparkling_voids.counts_.s,
    sigma=sparkling_voids.counts_.sigma,
    pi=sparkling_voids.counts_.pi,
    catalog_mean_dens=sparkling_voids.box.rho_med_,
    void_catalogue_volume=sparkling_voids.box.size**3,
    n_tracers=len(sparkling_voids.box)
    )

    all_indexes = np.arange(0,len(sparkling_voids.counts),1)

    props = void_prop.compute_stacked_properties(
        bins_scheeme=binsscheeme,
        voids_indexes=all_indexes
        )
    
    props_vkf = void_prop.compute_global_properties(
        bins_scheeme=binsscheeme,
        )
    
    # Consistency when using all voids indexes.
    mask = np.isin(void_prop._rep_index, all_indexes)

    assert void_prop._dist.shape==void_prop._dist[mask].shape
    assert props.n_voids==len(all_indexes)
    assert props.n_tracers_sigma_pi.shape == (
        np.outer(binsscheeme.sigma_pi_bins[0][:-1],
                 binsscheeme.sigma_pi_bins[1][:-1])
        ).shape
    assert props.n_tracers_sigma_pi.shape == (
        np.outer(binsscheeme.sigma_pi_bins[0][:-1],
                 binsscheeme.sigma_pi_bins[1][:-1])
        ).shape

    for key, value in (props.to_dict).items():
        if key in ['obs_sum_vk', 'vf_sum_vk', 'obs_sum_vk_2', 'vf_sum_vk_2']:
            for key_, value_ in (value.to_dict).items():
                assert len(
                    np.where(props.n_tracers > 0
                    )[0])==len(np.where(value_ != 0)[0])
        if key in ['obs_sum_rad_v', 'vf_sum_rad_v']:
            assert len(
                np.where(props.n_tracers > 0
                )[0])==len(np.where(value != 0)[0])

def test_update_properties(sparkling_voids):
    sparkling_voids = sparkling_voids.perform_nn_search(
        max_rad=10, search_type="fixed_scale"
    )

    sparkling_voids = sparkling_voids.voids_velocity()
    sparkling_voids = sparkling_voids.grid(
        void_radius_bins=np.linspace(0, 60, 20),
        mean_density_bins=np.linspace(-1,1, 20),
    )

    binsscheeme = void_stacking.BinsScheeme(
        radial_bins=np.linspace(0,50,50),
        mu_s_bins=(np.linspace(-1,1,10), np.linspace(0,50,50)),
        sigma_pi_bins=(np.linspace(0,50,50), np.linspace(0,50,50)),
        vsf_bins=np.linspace(0,50,40),
        vef_bins=np.linspace(-1,1,6),
        grid_radius_bins=np.linspace(0,50,50),
        grid_mean_dens_bins=np.linspace(-1,1,50)
    )

    void_prop = void_stacking.VoidProperties(
    n_voids=len(sparkling_voids),
    void_radius=sparkling_voids.extra_.radius,
    void_mean_dens=sparkling_voids.extra_.grid.void_mean_density,
    dist=sparkling_voids.counts_.dist,
    obs_v_xyz=sparkling_voids.extra_.velocity.obs_v_xyz,
    obs_rad_v=sparkling_voids.extra_.velocity.obs_rad_v,
    vf_v_xyz=sparkling_voids.extra_.velocity.vf_v_xyz,
    vf_rad_v=sparkling_voids.extra_.velocity.vf_rad_v,
    mu=sparkling_voids.counts_.mu,
    s=sparkling_voids.counts_.s,
    sigma=sparkling_voids.counts_.sigma,
    pi=sparkling_voids.counts_.pi,
    catalog_mean_dens=sparkling_voids.box.rho_med_,
    void_catalogue_volume=sparkling_voids.box.size**3,
    n_tracers=len(sparkling_voids.box)
    )

    all_indexes = np.arange(0,len(sparkling_voids.counts),1)

    props = void_prop.compute_stacked_properties(
        bins_scheeme=binsscheeme,
        voids_indexes=all_indexes
        )
    
    props_vkf = void_prop.compute_global_properties(
        bins_scheeme=binsscheeme,
        )

    update_properties = void_stacking.UpdateProperties(
        length_init_parameter = len(props.n_tracers),
        shape_mu_s_init_parameter = props.n_tracers_mu_s.shape,
        shape_sigma_pi_init_parameter = props.n_tracers_sigma_pi.shape,
    )

    update_global_properties = void_stacking.UpdateGlobalProperties(
        vsf_init = len(binsscheeme.vsf_bins) - 1,
        vef_init = len(binsscheeme.vef_bins) - 1
    )

    max_ = 7
    for i in np.arange(0,max_,1):
        update_properties.update(properties=props)

    update_global_properties.update(props_vkf)

    assert np.allclose(update_properties.n_tracers, max_*props.n_tracers)
    assert np.allclose(update_properties.n_tracers_mu_s, max_*props.n_tracers_mu_s)
    assert np.allclose(update_properties.n_tracers_sigma_pi, max_*props.n_tracers_sigma_pi)
    assert np.allclose(update_properties.n_voids, max_*props.n_voids)


    assert np.allclose(update_properties.obs_sum_rad_v, max_*props.obs_sum_rad_v)
    assert np.allclose(update_properties.obs_sum_vx, max_*props.obs_sum_vk.sum_vx)
    assert np.allclose(update_properties.obs_sum_vy, max_*props.obs_sum_vk.sum_vy)
    assert np.allclose(update_properties.obs_sum_vz, max_*props.obs_sum_vk.sum_vz)

    assert np.allclose(update_properties.obs_sum_vx_2, max_*props.obs_sum_vk_2.sum_vx_2)
    assert np.allclose(update_properties.obs_sum_vy_2, max_*props.obs_sum_vk_2.sum_vy_2)
    assert np.allclose(update_properties.obs_sum_vz_2, max_*props.obs_sum_vk_2.sum_vz_2)

    assert np.allclose(update_properties.vf_sum_rad_v, max_*props.vf_sum_rad_v)
    assert np.allclose(update_properties.vf_sum_vx, max_*props.vf_sum_vk.sum_vx)
    assert np.allclose(update_properties.vf_sum_vy, max_*props.vf_sum_vk.sum_vy)
    assert np.allclose(update_properties.vf_sum_vz, max_*props.vf_sum_vk.sum_vz)

    assert np.allclose(update_properties.vf_sum_vx_2, max_*props.vf_sum_vk_2.sum_vx_2)
    assert np.allclose(update_properties.vf_sum_vy_2, max_*props.vf_sum_vk_2.sum_vy_2)
    assert np.allclose(update_properties.vf_sum_vz_2, max_*props.vf_sum_vk_2.sum_vz_2)


    assert np.allclose(update_global_properties.vef_counts , props_vkf.vef_counts)
    assert np.allclose(update_global_properties.vsf_counts, props_vkf.vsf_counts)


def test_void_stacking(sparkling_voids):
    sparkling_voids = sparkling_voids.perform_nn_search(
        max_rad=10, search_type="fixed_scale"
    )
    sparkling_voids = sparkling_voids.voids_velocity()
    sparkling_voids = sparkling_voids.grid(
        void_radius_bins=np.linspace(0, 60, 20),
        mean_density_bins=np.linspace(-1,1, 20),
    )

    binsscheeme = void_stacking.BinsScheeme(
        radial_bins=np.linspace(0,50,50),
        mu_s_bins=(np.linspace(-1,1,10), np.linspace(0,50,50)),
        sigma_pi_bins=(np.linspace(0,50,50), np.linspace(0,50,50)),
        vsf_bins=np.linspace(0,50,40),
        vef_bins=np.linspace(-1,1,6),
        grid_radius_bins=np.linspace(0,50,50),
        grid_mean_dens_bins=np.linspace(-1,1,50)
    )


    all_indexes = np.arange(0, len(sparkling_voids), 1)

    vs = void_stacking.VoidStacking(
        bins_scheeme=binsscheeme,
        init_indexes=1
    )
    # Execute two times
    vs.pipeline(voids=sparkling_voids, voids_indexes=[all_indexes])
    vs.pipeline(voids=sparkling_voids, voids_indexes=[all_indexes])
    vs.pipeline(voids=sparkling_voids, voids_indexes=[all_indexes])

    profiles = vs.compute_profiles()

    assert vs.update_global_properties.catalog_volume==3*sparkling_voids.box.size**3
    assert vs.update_global_properties.n_tracers==3*len(sparkling_voids.box)
    assert vs.update_global_properties.n_voids==3*len(sparkling_voids)



def test_void_stacking_plots(sparkling_voids):
    sparkling_voids = sparkling_voids.perform_nn_search(
        max_rad=10, search_type="fixed_scale"
    )
    sparkling_voids = sparkling_voids.voids_velocity()

    sparkling_voids = sparkling_voids.grid(
        void_radius_bins=np.linspace(0, 60, 20),
        mean_density_bins=np.linspace(-1,1, 20),
    )

    binsscheeme = void_stacking.BinsScheeme(
        radial_bins=np.linspace(0,50,50),
        mu_s_bins=(np.linspace(-1,1,10), np.linspace(0,50,50)),
        sigma_pi_bins=(np.linspace(0,50,50), np.linspace(0,50,50)),
        vsf_bins=np.linspace(0,50,40),
        vef_bins=np.linspace(-1,1,6),
        grid_radius_bins=sparkling_voids.extra_.grid.void_radius_bins,
        grid_mean_dens_bins=sparkling_voids.extra_.grid.mean_density_bins
    )


    vs = void_stacking.VoidStacking(
        bins_scheeme=binsscheeme,
        init_indexes=len(sparkling_voids.extra_.grid.void_radius_index)
    )
    vs.pipeline(
        voids=sparkling_voids,
        voids_indexes=sparkling_voids.extra_.grid.void_radius_index)

    profiles = vs.compute_profiles()
    profiles.plot.radial.integrated_density()
    profiles.plot.radial.void_frame_radial_velocity()
    profiles.plot.radial.void_frame_velocity_z_dispersion()
    profiles.plot.radial.monopole_moment()
