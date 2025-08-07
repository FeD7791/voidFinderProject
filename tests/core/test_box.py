#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================

"""Test for voidfindertk.core.box."""

# =============================================================================
# IMPORTS
# =============================================================================

from astropy import cosmology
from astropy import units as u

import numpy as np

import pytest

from voidfindertk.core.box import Box

# =============================================================================
# TESTS
# =============================================================================

def test_box_rho_med(mkbox):
    box = mkbox()
    len_box_side = box.size()
    n_tracers = len(box)
    
    rho = box.rho_med_
    assert rho == n_tracers/len_box_side**3


def test_box_set_redshift(mkbox):
    redshift = 0.6
    box = mkbox(seed=42, size=1000)
    n_tracers = len(box.arr_.x)
    box2 = box.set_redshift(redshift=redshift)
    assert np.all(box2.redshift == redshift * np.ones(n_tracers))


def test_box_units():
    vals = np.arange(0, 1000, 1)
    box = Box(x=vals * u.km)
    assert box.x.unit == u.km
    assert box.y.unit == u.Mpc  # Default unit


def test_box_set_units(mkbox):
    box = mkbox(seed=42, size=1000)
    box2 = box.set_units(prop="pos", unit=u.km)
    box3 = box.set_units(prop="vel", unit=u.km / u.h)
    assert box2.x.unit == u.km
    assert box2.y.unit == u.km
    assert box2.z.unit == u.km
    assert box3.vx.unit == u.km / u.h
    assert box3.vy.unit == u.km / u.h
    assert box3.vz.unit == u.km / u.h


def test_box_redshift(mkbox):
    cosmo = cosmology.Planck18
    box = mkbox(seed=42, size=1000)
    box_with_redshift = box.copy(redshift=1.0)
    box2 = box.add_redshift_dist(cosmo=cosmo)

    # All tracers have the same redshift
    box3 = box_with_redshift.add_redshift_dist(cosmo=cosmo)

    assert np.all(box2.x == box.x)
    assert np.all(box2.y == box.y)
    assert np.all(box2.vx == box.vx)
    assert np.all(box2.vy == box.vy)
    assert np.all(box2.vz == box.vz)
    assert np.all(box2.z != box.z)

    assert np.all(box3.x == box.x)
    assert np.all(box3.y == box.y)
    assert np.all(box3.vx == box.vx)
    assert np.all(box3.vy == box.vy)
    assert np.all(box3.vz == box.vz)
    assert np.all(box3.z != box.z)

    # This may not be mandatory
    assert box2.max_ == box.max_
    assert box2.min_ == box.min_
    assert box2.size() == box.size()

    with pytest.raises(
        ValueError,
        match="redshift allowed sizes should be: 1 or same as x,y,z",
    ):
        box.copy(redshift=[1, 3, 4])


def test_box_initialization(mkbox):
    box = mkbox(seed=42, size=1000)
    assert box.x.unit == u.Mpc
    assert box.y.unit == u.Mpc
    assert box.z.unit == u.Mpc
    assert box.vx.unit == u.km / u.second
    assert box.vy.unit == u.km / u.second
    assert box.vz.unit == u.km / u.second

    assert len(box) == 1000
    assert repr(box) == "<Box size=1000>"
    assert isinstance(box.x, np.ndarray)
    assert isinstance(box.y, np.ndarray)
    assert isinstance(box.z, np.ndarray)
    assert isinstance(box.vx, np.ndarray)
    assert isinstance(box.vy, np.ndarray)
    assert isinstance(box.vz, np.ndarray)
    assert isinstance(box.m, np.ndarray)


def test_box_different_length_tracers(mkbox_params):
    params = mkbox_params(seed=42, size=1000)
    params["x"] = params["x"][:-1]

    with pytest.raises(ValueError, match="Arrays should be of the same size"):
        Box(**params)


def test_box_equality(mkbox):
    box1 = mkbox(seed=42, size=1000)
    box2 = mkbox(seed=42, size=1000)
    box3 = mkbox(seed=42, size=999)
    assert box1 == box2
    assert not box1 == box3


def test_box_mass_cutoff(mkbox):
    m_threshold = 10
    box = mkbox(seed=42, size=1000, mass_scale=15)
    new_box = box.mass_cutoff(mass_threshold=m_threshold)

    assert m_threshold <= np.min(new_box.m)
    assert len(new_box) < len(box)
    assert new_box.max_ <= box.max_
    assert box.min_ <= box.max_
