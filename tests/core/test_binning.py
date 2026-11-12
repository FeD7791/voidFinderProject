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

"""Tests for voidfindertk.core.binning."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.core.binning import BinArray, BinsProperties, BinsScheeme


# =============================================================================
# CONSTANTS
# =============================================================================

_R = np.linspace(0.0, 3.0, 11)
_MU = np.linspace(-1.0, 1.0, 6)
_S = np.linspace(0.0, 80.0, 10)
_SIGMA = np.linspace(0.0, 80.0, 9)
_PI = np.linspace(0.0, 80.0, 7)
_RV = np.array([1.0, 2.0, 3.0])


# =============================================================================
# BinArray
# =============================================================================


class TestBinArray:

    def test_default_values_is_none(self):
        assert BinArray().values is None

    def test_len(self):
        assert len(BinArray(_R)) == len(_R)

    def test_len_of_empty_is_zero(self):
        assert len(BinArray()) == 0

    def test_mids(self):
        np.testing.assert_allclose(
            BinArray(_R).mids, 0.5 * (_R[1:] + _R[:-1])
        )

    def test_mids_with_list_values(self):
        np.testing.assert_allclose(
            BinArray([0.0, 1.0, 3.0]).mids, [0.5, 2.0]
        )

    def test_diff(self):
        np.testing.assert_allclose(BinArray(_R).diff, np.diff(_R))

    def test_getitem(self):
        b = BinArray(_R)
        assert b[0] == _R[0]
        np.testing.assert_array_equal(b[1:3], _R[1:3])

    def test_asarray(self):
        np.testing.assert_array_equal(np.asarray(BinArray(_R)), _R)

    def test_invalid_values_raise(self):
        with pytest.raises(TypeError):
            BinArray(values=5)


class TestBinArrayEquality:

    def test_equal_values(self):
        assert BinArray(_R) == BinArray(_R.copy())

    def test_list_and_array_with_same_values_are_equal(self):
        assert BinArray([0.0, 1.0, 2.0]) == BinArray(np.array([0.0, 1.0, 2.0]))

    def test_different_values(self):
        assert BinArray(_R) != BinArray(_R + 1.0)

    def test_different_lengths(self):
        assert BinArray(_R) != BinArray(_R[:-1])

    def test_both_none_are_equal(self):
        assert BinArray() == BinArray()

    def test_none_and_values_are_not_equal(self):
        assert BinArray() != BinArray(_R)

    def test_not_equal_to_other_types(self):
        # Against np.ndarray numpy compares element-wise (via __array__),
        # so only non-array types are checked here.
        assert BinArray(_R) != list(_R)
        assert BinArray(_R) != "bins"


# =============================================================================
# BinsProperties
# =============================================================================


class TestBinsProperties:

    def test_defaults_are_none(self):
        bp = BinsProperties()
        assert bp.radius is None
        assert bp.denv is None
        assert bp.velocity is None
        assert bp.ellipticity is None

    def test_stores_bin_arrays(self):
        bp = BinsProperties(radius=BinArray(_R), denv=BinArray(_MU))
        assert bp.radius == BinArray(_R)
        assert bp.denv == BinArray(_MU)

    def test_bins_may_have_different_lengths(self):
        bp = BinsProperties(radius=BinArray(_R), denv=BinArray(_MU))
        assert len(bp.radius) != len(bp.denv)

    def test_non_bin_array_raises(self):
        with pytest.raises(TypeError):
            BinsProperties(radius=_R)

    def test_to_dict_has_only_initialized_bins(self):
        bp = BinsProperties(radius=BinArray(_R), denv=BinArray(_MU))
        assert set(bp.to_dict) == {"radius", "denv"}

    def test_to_dict_values(self):
        bp = BinsProperties(radius=BinArray(_R))
        assert bp.to_dict["radius"] is bp.radius

    def test_to_dict_of_empty_is_empty(self):
        assert BinsProperties().to_dict == {}

    def test_instances_do_not_share_bins(self):
        a = BinsProperties(radius=BinArray(_R))
        b = BinsProperties()
        assert a.radius is not b.radius


# =============================================================================
# BinsScheeme — construction
# =============================================================================


class TestBinsScheemeConstruction:

    def test_defaults_are_none(self):
        b = BinsScheeme()
        assert b.radial_bins is None
        assert b.mu_s_bins is None
        assert b.sigma_pi_bins is None
        assert b.vsf_bins is None
        assert b.vef_bins is None

    def test_stores_all_bins(self):
        b = BinsScheeme(
            radial_bins=BinArray(_R),
            mu_s_bins=(BinArray(_MU), BinArray(_S)),
            sigma_pi_bins=(BinArray(_SIGMA), BinArray(_PI)),
            vsf_bins=BinArray(_S),
            vef_bins=BinArray(_MU),
        )
        assert b.radial_bins == BinArray(_R)
        assert b.mu_s_bins == (BinArray(_MU), BinArray(_S))
        assert b.sigma_pi_bins == (BinArray(_SIGMA), BinArray(_PI))
        assert b.vsf_bins == BinArray(_S)
        assert b.vef_bins == BinArray(_MU)

    def test_pair_as_list_is_accepted(self):
        b = BinsScheeme(mu_s_bins=[BinArray(_MU), BinArray(_S)])
        assert len(b.mu_s_bins) == 2

    @pytest.mark.parametrize("field", ["radial_bins", "vsf_bins", "vef_bins"])
    def test_1d_bins_must_be_bin_array(self, field):
        with pytest.raises(TypeError):
            BinsScheeme(**{field: _R})

    @pytest.mark.parametrize("field", ["mu_s_bins", "sigma_pi_bins"])
    def test_pair_with_one_element_raises(self, field):
        with pytest.raises(ValueError):
            BinsScheeme(**{field: (BinArray(_MU),)})

    @pytest.mark.parametrize("field", ["mu_s_bins", "sigma_pi_bins"])
    def test_pair_with_three_elements_raises(self, field):
        with pytest.raises(ValueError):
            BinsScheeme(**{field: (BinArray(_MU), BinArray(_S), BinArray(_S))})

    @pytest.mark.parametrize("field", ["mu_s_bins", "sigma_pi_bins"])
    def test_pair_members_must_be_bin_array(self, field):
        with pytest.raises(TypeError):
            BinsScheeme(**{field: (_MU, BinArray(_S))})

    @pytest.mark.parametrize("field", ["mu_s_bins", "sigma_pi_bins"])
    def test_pair_must_be_tuple_or_list(self, field):
        with pytest.raises(TypeError):
            BinsScheeme(**{field: BinArray(_MU)})


# =============================================================================
# BinsScheeme — volumes
# =============================================================================


@pytest.fixture
def scheme():
    return BinsScheeme(
        radial_bins=BinArray(_R),
        mu_s_bins=(BinArray(_MU), BinArray(_S)),
        sigma_pi_bins=(BinArray(_SIGMA), BinArray(_PI)),
    )


def _expected_radial():
    return (4 / 3) * np.pi * (_R[1:] ** 3 - _R[:-1] ** 3)


def _expected_mu_s():
    return (2 / 3) * np.pi * np.outer(
        _MU[1:] - _MU[:-1], _S[1:] ** 3 - _S[:-1] ** 3
    )


def _expected_sigma_pi():
    return 2 * np.pi * np.outer(
        _SIGMA[1:] ** 2 - _SIGMA[:-1] ** 2, _PI[1:] - _PI[:-1]
    )


class TestBinsScheemeVolumes:

    def test_radial_volume(self, scheme):
        np.testing.assert_allclose(scheme.radial_volume, _expected_radial())

    def test_mu_s_volume(self, scheme):
        np.testing.assert_allclose(scheme.mu_s_volume, _expected_mu_s())

    def test_sigma_pi_volume(self, scheme):
        np.testing.assert_allclose(
            scheme.sigma_pi_volume, _expected_sigma_pi()
        )

    def test_volume_shapes(self, scheme):
        assert scheme.radial_volume.shape == (len(_R) - 1,)
        assert scheme.mu_s_volume.shape == (len(_MU) - 1, len(_S) - 1)
        assert scheme.sigma_pi_volume.shape == (len(_SIGMA) - 1, len(_PI) - 1)

    def test_radial_volume_sums_to_sphere(self, scheme):
        r_max = _R[-1]
        np.testing.assert_allclose(
            scheme.radial_volume.sum(), (4 / 3) * np.pi * r_max**3
        )

    def test_mu_s_volume_sums_to_sphere(self, scheme):
        # mu in [-1, 1] covers the full sphere of radius s_max
        s_max = _S[-1]
        np.testing.assert_allclose(
            scheme.mu_s_volume.sum(), (4 / 3) * np.pi * s_max**3
        )

    def test_rv_radial_volume(self, scheme):
        expected = np.sum(_RV[:, None] ** 3 * _expected_radial()[None], axis=0)
        np.testing.assert_allclose(scheme.rv_radial_volume(_RV), expected)

    def test_rv_mu_s_volume(self, scheme):
        expected = np.sum(
            _RV[:, None, None] ** 3 * _expected_mu_s()[None], axis=0
        )
        np.testing.assert_allclose(scheme.rv_mu_s_volume(_RV), expected)

    def test_rv_sigma_pi_volume(self, scheme):
        expected = np.sum(
            _RV[:, None, None] ** 3 * _expected_sigma_pi()[None], axis=0
        )
        np.testing.assert_allclose(scheme.rv_sigma_pi_volume(_RV), expected)

    def test_rv_volume_with_unit_radius_equals_volume(self, scheme):
        ones = np.ones(1)
        np.testing.assert_allclose(
            scheme.rv_radial_volume(ones), scheme.radial_volume
        )
        np.testing.assert_allclose(
            scheme.rv_mu_s_volume(ones), scheme.mu_s_volume
        )
        np.testing.assert_allclose(
            scheme.rv_sigma_pi_volume(ones), scheme.sigma_pi_volume
        )

    def test_volumes_are_none_without_bins(self):
        b = BinsScheeme()
        assert b.radial_volume is None
        assert b.mu_s_volume is None
        assert b.sigma_pi_volume is None
        assert b.rv_radial_volume(_RV) is None
        assert b.rv_mu_s_volume(_RV) is None
        assert b.rv_sigma_pi_volume(_RV) is None
