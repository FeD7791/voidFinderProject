# #!/usr/bin/env python3
# # -*- coding: utf-8 -*-
# # Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
# #                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
# #                            Schachner
# # License: MIT
# # Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# # All rights reserved.

# # =============================================================================
# # DOCS
# # =============================================================================

# """Test for voidfindertk.core.box."""

# # =============================================================================
# # IMPORTS
# # =============================================================================
# import os
# import pathlib
# import tempfile

# from astropy import units as u

# import numpy as np

# import pytest

# from voidfindertk.core import Box
# from voidfindertk.io import read_table

# # =============================================================================
# # GLOBAL
# # =============================================================================

# _MOCK_REDSHIFT = pathlib.Path(os.path.abspath(__file__)).parent.parent.parent / "mock_data" / "box" / "redshift"

# colossus_cosmo = {
#     # 'flat': True,           # Flat universe (Ω_m + Ω_DE = 1)
#     'H0': 67.77,            # Hubble parameter in km/s/Mpc
#     'Om0': 0.307,           # Matter density parameter
#     'Ob0': 0.048,           # Optional: baryon density
#     'sigma8': 0.81,         # Optional: amplitude of matter fluctuations
#     'ns': 0.965,             # Optional: spectral index
#     'cosmo_name':"default"
#     }

# astropy_cosmo = {
#     'name':"default",
#     'H0': 67.77,            # Hubble parameter in km/s/Mpc
#     'Om0': 0.307,           # Matter density parameter
#     'Ob0': 0.048,           # Optional: baryon density
#     }

# # Define Custom Unit

# mpc_h = u.def_unit(
#     'Mpc/h',
#     u.Mpc / u.dimensionless_unscaled
# )

# # =============================================================================
# # TESTS
# # =============================================================================


# def test_unit_conversion_to_any_other_pos_unit(mkbox):
#     box = mkbox()
#     box_kpc = box.set_units(prop="pos", unit=u.kpc)
#     assert box_kpc.x.unit == u.kpc
#     assert box_kpc.y.unit == u.kpc
#     assert box_kpc.z.unit == u.kpc


# def test_unit_conversion_to_mpc_h(mkbox):
#     box = mkbox()
#     # First convert to any other unit
#     box_kpc = box.set_units(prop="pos", unit=u.kpc)
#     # Then convert to Mpc/h
#     box_mpc_h = box_kpc.set_units(prop="pos", unit=mpc_h)
#     assert box_mpc_h.x.unit == mpc_h
#     assert box_mpc_h.y.unit == mpc_h
#     assert box_mpc_h.z.unit == mpc_h


# def test_save_to_file(mkbox):
#     box = mkbox()
#     with tempfile.TemporaryDirectory() as tempdir:
#         box.save_to_file(filename=pathlib.Path(tempdir) / "box.txt")
#         loaded_box = read_table(
#             pathlib.Path(tempdir) / "box.txt",
#             usecols=[0,1,2,3,4,5],
#             names=["x","y","z","vx","vy","vz"],
#             skiprows=1,
#             sep=r"\s+"
#             )


#     assert np.allclose(box.arr_.x,  loaded_box.arr_.x, atol=2e-1)
#     assert np.allclose(box.arr_.y,  loaded_box.arr_.y, atol=2e-1)
#     assert np.allclose(box.arr_.z,  loaded_box.arr_.z, atol=2e-1)
#     assert np.allclose(box.arr_.vx, loaded_box.arr_.vx, atol=2e-1)
#     assert np.allclose(box.arr_.vy, loaded_box.arr_.vy, atol=2e-1)
#     assert np.allclose(box.arr_.vz, loaded_box.arr_.vz, atol=2e-1)


# @pytest.mark.parametrize(
#         "cosmo_name, cosmo",[
#             ("colossus", colossus_cosmo),
#             ("astropy", astropy_cosmo),
#         ])
# def test_box_add_redshift_dist(cosmo_name, cosmo):

#     real_box = read_table(_MOCK_REDSHIFT / "real_box.txt", usecols=[0,1,2,3,4,5], names=["x","y","z","vx","vy","vz"], skiprows=1, sep=r"\s+")
#     redshift_box = read_table(_MOCK_REDSHIFT / "redshift_box.txt",usecols=[0,1,2,3,4,5], names=["x","y","z","vx","vy","vz"], skiprows=1)
    
#     real_box = real_box.copy(redshift=0.5)

#     real_box = real_box.set_cosmology(from_lib=cosmo_name, **cosmo)
#     real_box_ = real_box.add_redshift_dist

    
#     assert np.allclose(real_box_.x, redshift_box.x)
#     assert np.allclose(real_box_.y, redshift_box.y)
#     assert np.allclose(real_box_.z, redshift_box.z, atol=2e-1) # 2e-1 = 0.2
#     assert np.allclose(real_box_.vx, redshift_box.vx)
#     assert np.allclose(real_box_.vy, redshift_box.vy)
#     assert np.allclose(real_box_.vz, redshift_box.vz)



# def test_box_rho_med(mkbox):
#     box = mkbox()
#     len_box_side = box.size
#     n_tracers = len(box)

#     rho = box.rho_med_
#     assert rho == n_tracers / len_box_side**3



# def test_box_units():
#     vals = np.arange(0, 1000, 1)
#     box = Box(x=vals * u.km)
#     assert box.x.unit == u.km
#     assert box.y.unit == mpc_h  # Default unit


# def test_box_set_units(mkbox):
#     box = mkbox(seed=42, size=1000)
#     box2 = box.set_units(prop="pos", unit=u.km)
#     box3 = box.set_units(prop="vel", unit=u.km / u.h)
#     assert box2.x.unit == u.km
#     assert box2.y.unit == u.km
#     assert box2.z.unit == u.km
#     assert box3.vx.unit == u.km / u.h
#     assert box3.vy.unit == u.km / u.h
#     assert box3.vz.unit == u.km / u.h



# def test_box_initialization(mkbox):
#     box = mkbox(seed=42, size=1000)
#     assert box.x.unit == mpc_h
#     assert box.y.unit == mpc_h
#     assert box.z.unit == mpc_h
#     assert box.vx.unit == u.km / u.second
#     assert box.vy.unit == u.km / u.second
#     assert box.vz.unit == u.km / u.second

#     assert len(box) == 1000
#     assert repr(box) == "<Box size=1000> cosmo=Planck18 size=Inferred redshift=0.0"
#     assert isinstance(box.x, np.ndarray)
#     assert isinstance(box.y, np.ndarray)
#     assert isinstance(box.z, np.ndarray)
#     assert isinstance(box.vx, np.ndarray)
#     assert isinstance(box.vy, np.ndarray)
#     assert isinstance(box.vz, np.ndarray)
#     assert isinstance(box.m, np.ndarray)


# def test_box_different_length_tracers(mkbox_params):
#     params = mkbox_params(seed=42, size=1000)
#     params["x"] = params["x"][:-1]

#     with pytest.raises(ValueError, match="Arrays should be of the same size"):
#         Box(**params)


# def test_box_equality(mkbox):
#     box1 = mkbox(seed=42, size=1000)
#     box2 = mkbox(seed=42, size=1000)
#     box3 = mkbox(seed=42, size=999)
#     assert box1 == box2
#     assert not box1 == box3


# def test_box_mass_cutoff(mkbox):
#     m_threshold = 10
#     box = mkbox(seed=42, size=1000, mass_scale=15)
#     new_box = box.mass_cutoff(mass_threshold=m_threshold)

#     assert m_threshold <= np.min(new_box.m)
#     assert len(new_box) < len(box)
#     assert new_box.max_ <= box.max_
#     assert box.min_ <= box.max_
