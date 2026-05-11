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

    all_indexes = np.arange(0,len(sparkling_voids.counts),1)

    void_prop = void_stacking.VoidProperties()
    void_prop.gather(voids=sparkling_voids)
    props = void_prop.get_properties(
        bins_scheeme=binsscheeme,
        voids_indexes=all_indexes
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

    all_indexes = np.arange(0,len(sparkling_voids.counts),1)

    void_prop = void_stacking.VoidProperties()
    void_prop.gather(voids=sparkling_voids)
    props = void_prop.get_properties(
        bins_scheeme=binsscheeme,
        voids_indexes=all_indexes
        )


    update_properties = void_stacking.UpdateProperties(
        length_init_parameter = len(props.n_tracers),
        shape_mu_s_init_parameter = props.n_tracers_mu_s.shape,
        shape_sigma_pi_init_parameter = props.n_tracers_sigma_pi.shape,
    )



    max_ = 7
    for i in np.arange(0,max_,1):
        update_properties.update(properties=props)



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


def test_update_global_properties(sparkling_voids):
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


    void_prop = void_stacking.VoidGlobalProperties()
    void_prop.gather(voids=sparkling_voids)
    props = void_prop.get_properties(bins_scheeme=binsscheeme)

    update_global_properties = void_stacking.UpdateGlobalProperties(
        vsf_init = len(binsscheeme.vsf_bins) - 1,
        vef_init = len(binsscheeme.vef_bins) - 1
    )
    update_global_properties.update(properties=props)

    assert np.allclose(update_global_properties.vef_counts , props.vef_counts)
    assert np.allclose(update_global_properties.vsf_counts, props.vsf_counts)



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
        init_indexes=2
    )
    vs.compute_and_update(
            voids=sparkling_voids,
            props=vs.void_properties,
            voids_indexes=[all_indexes, all_indexes]
        )

    n_tracers=vs.update_stacked_properties[0].n_tracers
    n_tracers_mu_s=vs.update_stacked_properties[0].n_tracers_mu_s
    n_tracers_sigma_pi=vs.update_stacked_properties[0].n_tracers_sigma_pi
    n_voids=vs.update_stacked_properties[0].n_voids
    obs_sum_rad_v=vs.update_stacked_properties[0].obs_sum_rad_v
    obs_sum_vx=vs.update_stacked_properties[0].obs_sum_vx
    obs_sum_vx_2=vs.update_stacked_properties[0].obs_sum_vx_2
    obs_sum_vy=vs.update_stacked_properties[0].obs_sum_vy
    obs_sum_vy_2=vs.update_stacked_properties[0].obs_sum_vy_2
    obs_sum_vz=vs.update_stacked_properties[0].obs_sum_vz
    obs_sum_vz_2=vs.update_stacked_properties[0].obs_sum_vz_2
    vf_sum_rad_v=vs.update_stacked_properties[0].vf_sum_rad_v
    vf_sum_vx=vs.update_stacked_properties[0].vf_sum_vx
    vf_sum_vx_2=vs.update_stacked_properties[0].vf_sum_vx_2
    vf_sum_vy=vs.update_stacked_properties[0].vf_sum_vy
    vf_sum_vy_2=vs.update_stacked_properties[0].vf_sum_vy_2
    vf_sum_vz=vs.update_stacked_properties[0].vf_sum_vz
    vf_sum_vz_2=vs.update_stacked_properties[0].vf_sum_vz_2

    for _ in np.arange(0,3,1):
        vs.compute_and_update(
            voids=sparkling_voids,
            props=vs.void_properties,
            voids_indexes=[all_indexes, all_indexes]
        )
    assert len(vs.update_stacked_properties)==2
    assert vs.catalog_properties.catalog_volume==None
    assert vs.catalog_properties.n_tracers==None
    assert vs.void_global_properties.n_voids==None
    assert vs.void_global_properties.void_mean_dens==None
    assert vs.void_global_properties.void_radius==None


    assert np.all(vs.update_stacked_properties[0].n_tracers==4*n_tracers)
    assert np.all(vs.update_stacked_properties[0].n_voids==4*len(sparkling_voids))
    assert np.all(vs.update_stacked_properties[0].n_tracers==4*n_tracers)
    assert np.all(vs.update_stacked_properties[1].n_voids==4*len(sparkling_voids))

    assert np.all(vs.update_stacked_properties[0].n_tracers_mu_s==4*n_tracers_mu_s)
    assert np.all(vs.update_stacked_properties[0].n_tracers_sigma_pi==4*n_tracers_sigma_pi)
    assert np.all(vs.update_stacked_properties[0].n_voids==4*n_voids)
    assert np.all(vs.update_stacked_properties[0].obs_sum_rad_v==4*obs_sum_rad_v)
    assert np.all(vs.update_stacked_properties[0].obs_sum_vx==4*obs_sum_vx)
    assert np.all(vs.update_stacked_properties[0].obs_sum_vx_2==4*obs_sum_vx_2)
    assert np.all(vs.update_stacked_properties[0].obs_sum_vy==4*obs_sum_vy)
    assert np.all(vs.update_stacked_properties[0].obs_sum_vy_2==4*obs_sum_vy_2)
    assert np.all(vs.update_stacked_properties[0].obs_sum_vz==4*obs_sum_vz)
    assert np.all(vs.update_stacked_properties[0].obs_sum_vz_2==4*obs_sum_vz_2)
    assert np.all(vs.update_stacked_properties[0].vf_sum_rad_v==4*vf_sum_rad_v)
    assert np.all(vs.update_stacked_properties[0].vf_sum_vx==4*vf_sum_vx)
    assert np.all(vs.update_stacked_properties[0].vf_sum_vx_2==4*vf_sum_vx_2)
    assert np.all(vs.update_stacked_properties[0].vf_sum_vy==4*vf_sum_vy)
    assert np.all(vs.update_stacked_properties[0].vf_sum_vy_2==4*vf_sum_vy_2)
    assert np.all(vs.update_stacked_properties[0].vf_sum_vz==4*vf_sum_vz)
    assert np.all(vs.update_stacked_properties[0].vf_sum_vz_2==4*vf_sum_vz_2)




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
        vsf_bins=np.array([ 0.5       ,  0.5738254 ,  0.65855117,  0.75578677,  0.86737929,
        0.99544852,  1.14242729,  1.31110758,  1.50469365,  1.72686286,
        1.98183553,  2.27445511,  2.61028021,  2.99569014,  3.43800616,
        3.94563049,  4.52820596,  5.19679915,  5.96411066,  6.84471632,
        7.8553441 ,  9.01519187, 10.34629209, 11.8739303 , 13.6271255 ,
       15.63918137, 17.94831887, 20.59840236, 23.63977277, 27.13020392,
       31.136     ]),
        vef_bins=np.linspace(-1,1,6),
        grid_radius_bins=np.linspace(0,50,50),
        grid_mean_dens_bins=np.linspace(-1,1,50)
    )


    all_indexes = np.arange(0, len(sparkling_voids), 1)

    vs = void_stacking.VoidStacking(
        bins_scheeme=binsscheeme,
        init_indexes=1
    )
    vs.compute_and_update(
            voids=sparkling_voids,
            props=vs.void_properties,
            voids_indexes=[all_indexes]
        )
    vs.compute_and_update(
            voids=sparkling_voids,
            props=vs.void_global_properties
        )
    vs.compute_and_update(
            voids=sparkling_voids,
            props=vs.catalog_properties
        )

    out = sparkling_voids.vsf(bins=30)
    profiles = vs.compute_profiles()
    profiles.plot.cbar.integrated_density(cbar_param=[50])
    profiles.plot.cbar.void_frame_radial_velocity(cbar_param=[50])
    profiles.plot.cbar.void_frame_velocity_z_dispersion(cbar_param=[50])
    profiles.plot.cbar.monopole_moment(cbar_param=[50])
    profiles.plot.globalp.vsf()

    assert np.allclose(out.vsf[12:], profiles.vsf[12:])
