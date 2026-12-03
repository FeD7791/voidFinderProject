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

"""Tests for voidfindertk.core.catalogue.cosmology."""

# =============================================================================
# IMPORTS
# =============================================================================

import copy
import pickle

from astropy.cosmology import FlatLambdaCDM, LambdaCDM, Planck18

import attrs

from colossus.cosmology import cosmology as colossus_cosmology

import numpy as np

import pytest

from voidfindertk.core.catalogue import cosmology
from voidfindertk.core.catalogue.cosmology import VFTKCosmology

# =============================================================================
# FIXTURES
# =============================================================================

PARAMS = {
    "Om0": 0.285,
    "Ode0": 0.715,
    "H0": 69.5,
    "sigma8": 0.828,
    "ns": 0.9632,
    "Ob0": 0.045,
}


@pytest.fixture(params=["colossus", "astropy"])
def cosmo(request):
    return VFTKCosmology.from_dict(dict(PARAMS), backend=request.param)


@pytest.fixture
def colossus():
    return VFTKCosmology.from_dict(dict(PARAMS))


@pytest.fixture
def astropy():
    return VFTKCosmology.from_dict(dict(PARAMS), backend="astropy")


# =============================================================================
# CONSTRUCTION
# =============================================================================


def test_default_backend_is_colossus(colossus):
    assert colossus.backend_name == "colossus"
    assert isinstance(colossus._backend, cosmology._ColossusCosmology)


def test_astropy_backend_from_dict(astropy):
    assert astropy.backend_name == "astropy"
    flrw = astropy._backend._cosmo
    assert isinstance(flrw, LambdaCDM)
    assert flrw.Ode0 == pytest.approx(0.715)
    assert flrw.Ob0 == pytest.approx(0.045)


def test_astropy_flat_without_ode0():
    params = {"H0": 70.0, "Om0": 0.3, "Ob0": 0.05}
    cosmo = VFTKCosmology.from_dict(params, backend="astropy")
    assert isinstance(cosmo._backend._cosmo, FlatLambdaCDM)
    assert cosmo.Oml == pytest.approx(0.7)


@pytest.mark.xfail(
    reason=(
        "_AstropyCosmology.from_dict passes Ob0=None to astropy, which "
        "rejects it: Ob0 is not optional as documented"
    ),
    strict=True,
)
def test_astropy_without_ob0():
    cosmo = VFTKCosmology.from_dict({"H0": 70, "Om0": 0.3}, backend="astropy")
    assert cosmo.Om0 == pytest.approx(0.3)


def test_unknown_backend():
    with pytest.raises(ValueError, match="Unknown backend 'camb'"):
        VFTKCosmology.from_dict(PARAMS, backend="camb")


def test_from_astropy():
    cosmo = VFTKCosmology.from_astropy(Planck18)
    assert cosmo.backend_name == "astropy"
    assert cosmo.h == pytest.approx(Planck18.h)
    assert cosmo.Om0 == pytest.approx(Planck18.Om0)
    assert cosmo.Omrad == pytest.approx(Planck18.Ogamma0)


def test_from_colossus():
    raw = colossus_cosmology.setCosmology("planck18")
    cosmo = VFTKCosmology.from_colossus(raw)
    assert cosmo.backend_name == "colossus"
    assert cosmo.Om0 == pytest.approx(raw.Om0)
    assert cosmo.h == pytest.approx(raw.h)


@pytest.mark.parametrize(
    "factory, match",
    [
        (lambda: VFTKCosmology(backend=3), "_backend must be a _Cosmology"),
        (lambda: VFTKCosmology.from_colossus(Planck18), "colossus"),
        (lambda: VFTKCosmology.from_astropy("x"), "astropy.cosmology.FLRW"),
    ],
)
def test_validators(factory, match):
    with pytest.raises(TypeError, match=match):
        factory()


def test_backend_name_of_an_unregistered_backend(colossus):
    class Custom(cosmology._ColossusCosmology):
        pass

    custom = VFTKCosmology(backend=Custom(cosmo=colossus._backend._cosmo))
    assert custom.backend_name == "Custom"


# =============================================================================
# INTERFACE
# =============================================================================


def test_density_parameters(cosmo):
    assert cosmo.Om0 == pytest.approx(0.285)
    assert cosmo.omega_matter() == cosmo.Om0
    assert cosmo.Oml == pytest.approx(0.715, abs=1e-3)
    assert cosmo.omega_lambda() == cosmo.Oml
    assert 0 <= cosmo.Omrad < 1e-3
    assert cosmo.omega_rad() == cosmo.Omrad


def test_hubble(cosmo):
    assert cosmo.h == pytest.approx(0.695)
    assert cosmo.little_h() == cosmo.h
    assert cosmo.big_h(0) == pytest.approx(69.5, rel=1e-6)
    assert cosmo.H is not None
    assert cosmo.H(0.5) == cosmo.big_h(0.5)
    # E(z)^2 ~ Om0 (1+z)^3 + OL at low z (radiation negligible)
    expected = 69.5 * np.sqrt(0.285 * 1.5**3 + 0.715)
    assert cosmo.big_h(0.5) == pytest.approx(expected, rel=1e-3)


def test_scale_factor(cosmo):
    assert cosmo.a(0) == 1
    assert cosmo.a(1) == 0.5
    np.testing.assert_allclose(cosmo.a(np.array([0.0, 3.0])), [1.0, 0.25])


def test_rsd_factors(cosmo):
    z = 0.5
    expected = 1.0 / (cosmo.a(z) * cosmo.big_h(z))
    assert cosmo.rsd_factor(z) == pytest.approx(expected)
    assert cosmo.rsd_factor_mpc_h(z) == pytest.approx(cosmo.h * expected)


def test_backends_agree():
    a = VFTKCosmology.from_dict(dict(PARAMS), backend="astropy")
    c = VFTKCosmology.from_dict(dict(PARAMS))
    for z in (0.1, 0.5, 1.0):
        assert a.big_h(z) == pytest.approx(c.big_h(z), rel=1e-3)
        assert a.rsd_factor(z) == pytest.approx(c.rsd_factor(z), rel=1e-3)


def test_astropy_comoving_distance_in_mpc_h(astropy):
    flrw = astropy._backend._cosmo
    z = np.array([0.1, 0.5])
    np.testing.assert_allclose(
        astropy.comoving_distance(z),
        flrw.comoving_distance(z).value * flrw.h,
    )
    assert astropy.comoving_distance(0.5) == pytest.approx(1329, rel=1e-3)


@pytest.mark.xfail(
    reason=(
        "_ColossusCosmology.comoving_distance calls "
        "comovingDistance(redshift), i.e. z_min=redshift, z_max=0: the "
        "distance comes out negative"
    ),
    strict=True,
)
def test_colossus_comoving_distance_is_positive(colossus):
    z = np.array([0.1, 0.5])
    got = colossus.comoving_distance(z)
    assert np.all(got > 0)
    np.testing.assert_allclose(
        got, colossus._backend._cosmo.comovingDistance(z_max=z)
    )


def test_colossus_comoving_distance_magnitude(colossus, astropy):
    z = np.array([0.1, 0.5])
    np.testing.assert_allclose(
        np.abs(colossus.comoving_distance(z)),
        astropy.comoving_distance(z),
        rtol=1e-3,
    )


# =============================================================================
# BACKEND EXTRAS AND DELEGATION
# =============================================================================


def test_colossus_extras(colossus):
    assert colossus.sigma8 == pytest.approx(0.828)
    assert colossus.ns == pytest.approx(0.9632)
    assert colossus.Ob0 == pytest.approx(0.045)


def test_astropy_has_no_power_spectrum_extras(astropy):
    with pytest.raises(AttributeError, match="sigma8"):
        astropy.sigma8


def test_repr(cosmo):
    text = repr(cosmo)
    assert text.startswith("<VFTKCosmology")
    assert "rsd_factor" in text and "backend_name" in text


def test_pickle_and_copy(cosmo):
    for clone in (pickle.loads(pickle.dumps(cosmo)), copy.deepcopy(cosmo)):
        assert clone.backend_name == cosmo.backend_name
        assert clone.h == pytest.approx(cosmo.h)
        assert clone.big_h(0.3) == pytest.approx(cosmo.big_h(0.3))


# =============================================================================
# BACKEND FALLBACKS
# =============================================================================


class _Raw:
    """Minimal stand-in for a backend cosmology object."""

    Om0 = 0.3
    Ogamma0 = None
    Or0 = None
    Omr0 = None


def test_colossus_omega_rad_fallbacks():
    with attrs.validators.disabled():
        backend = cosmology._ColossusCosmology(cosmo=_Raw())
    assert backend.omega_rad() == 0.0
    raw = _Raw()
    raw.Or0 = 1e-4
    with attrs.validators.disabled():
        backend = cosmology._ColossusCosmology(cosmo=raw)
    assert backend.omega_rad() == 1e-4


def test_astropy_fallbacks_without_attributes():
    class Bare:
        Om0 = 0.3

    with attrs.validators.disabled():
        backend = cosmology._AstropyCosmology(cosmo=Bare())
    assert backend.omega_rad() == 0.0
    assert backend.omega_lambda() == pytest.approx(0.7)


def test_abstract_base_little_h():
    class Simple(cosmology._Cosmology):
        def omega_matter(self):
            return 0.3

        def omega_rad(self):
            return 0.0

        def omega_lambda(self):
            return 0.7

        def big_h(self, redshift):
            return 70.0 * (1 + redshift)

        H = big_h  # the alias is abstract too

        def comoving_distance(self, redshift):
            return redshift

    simple = Simple(cosmo=None)
    assert simple.little_h() == pytest.approx(0.7)
    assert simple.h == pytest.approx(0.7)
    assert (simple.Om0, simple.Omrad, simple.Oml) == (0.3, 0.0, 0.7)
    assert simple.rsd_factor(1.0) == pytest.approx(1 / (0.5 * 140.0))
    assert simple.rsd_factor_mpc_h(1.0) == pytest.approx(0.7 / 70.0)
    with pytest.raises(TypeError):
        cosmology._Cosmology(cosmo=None)
