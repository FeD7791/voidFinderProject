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

"""Tests for voidfindertk.core.voids.stats._modes."""

# =============================================================================
# IMPORTS
# =============================================================================

import warnings

import numpy as np

import pytest

from voidfindertk.core.binning import BinArray, BinsScheeme
from voidfindertk.core.catalogue.catalogue import Box
from voidfindertk.core.voids.periodic import VoidsSingle
from voidfindertk.core.voids.properties import (
    DeltaEnv,
    GlobalProperties,
    Radius,
    Velocity,
)
from voidfindertk.core.voids.stats import _modes
from voidfindertk.core.voids.stats._modes import (
    VoidStatistics,
    VoidStatisticsResult,
    void_statistics,
)
from voidfindertk.core.voids.stats._sums import VoidSums
from voidfindertk.core.voids.stats.profiles import Profiles
from voidfindertk.utils.format_outputs import Namespace

# =============================================================================
# HELPERS
# =============================================================================

_SIZE = 100.0
_N_TRACERS = 1500
_N_VOIDS = 8
_RADIAL = BinArray(np.linspace(0, 20, 5))
_MU_S = (BinArray(np.linspace(-1, 1, 5)), BinArray(np.linspace(0, 20, 5)))
_SIGMA_PI = (BinArray(np.linspace(0, 12, 4)), BinArray(np.linspace(0, 16, 5)))


def _make_voids(seed=0, velocities=False):
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, _SIZE, (_N_TRACERS, 3))
    v = rng.normal(0, 100, (_N_TRACERS, 3)) if velocities else None
    box = Box(
        size=_SIZE,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None if v is None else v[:, 0],
        vy=None if v is None else v[:, 1],
        vz=None if v is None else v[:, 2],
        mass=None,
    )
    props = GlobalProperties()
    props.radius = Radius(rng.uniform(5, 15, _N_VOIDS))
    props.denv = DeltaEnv(rng.uniform(-1, 0, _N_VOIDS))
    return VoidsSingle(
        method="test",
        box=box,
        centers_=rng.uniform(20, _SIZE - 20, (_N_VOIDS, 3)),
        properties_=props,
    )


@pytest.fixture(scope="module")
def voids():
    return _make_voids()


@pytest.fixture(scope="module")
def bins():
    return BinsScheeme(
        radial_bins=_RADIAL, mu_s_bins=_MU_S, sigma_pi_bins=_SIGMA_PI
    )


@pytest.fixture(scope="module")
def result(voids, bins):
    return VoidStatistics(bins)(voids)


# =============================================================================
# VOID STATISTICS
# =============================================================================


def test_requires_a_bins_scheeme():
    with pytest.raises(TypeError):
        VoidStatistics(bins_scheeme={"radial_bins": [0, 1]})


def test_requires_some_bins():
    with pytest.raises(ValueError, match="needs radial_bins"):
        VoidStatistics(BinsScheeme())


def test_bins_scheeme_property(bins):
    assert VoidStatistics(bins).bins_scheeme is bins


@pytest.mark.parametrize(
    "kwargs, expected",
    [
        ({"radial_bins": _RADIAL}, 20.0),
        ({"mu_s_bins": _MU_S}, 20.0),
        ({"sigma_pi_bins": _SIGMA_PI}, 20.0),  # hypot(12, 16)
        (
            {
                "radial_bins": BinArray(np.linspace(0, 5, 3)),
                "sigma_pi_bins": _SIGMA_PI,
            },
            20.0,
        ),
        (
            {
                "radial_bins": BinArray(np.linspace(0, 30, 3)),
                "mu_s_bins": _MU_S,
            },
            30.0,
        ),
    ],
)
def test_max_scale(kwargs, expected):
    scale = VoidStatistics(BinsScheeme(**kwargs)).max_scale
    assert isinstance(scale, float)
    assert scale == pytest.approx(expected)


def test_repr(bins):
    assert "VoidStatistics" in repr(VoidStatistics(bins))


def test_call_passes_default_search_kwargs(monkeypatch, voids, bins):
    seen = {}
    original = VoidsSingle.search_batches

    def spy(self, n, **kwargs):
        seen["n"] = n
        seen.update(kwargs)
        return original(self, n, **kwargs)

    monkeypatch.setattr(VoidsSingle, "search_batches", spy)
    VoidStatistics(bins)(voids, batches=2)
    assert seen == {
        "n": 2,
        "r_min": 0.0,
        "r_max": 20.0,
        "search_type": "fixed_scale",
    }


def test_warns_when_r_max_is_too_small(voids):
    stats = VoidStatistics(BinsScheeme(radial_bins=_RADIAL))
    with pytest.warns(UserWarning, match="outer bins"):
        out = stats(voids, r_max=10.0)
    # tracers beyond r_max are not found
    assert np.all(out.sums["n_tracers"][:, 2:] == 0)


def test_no_warning_with_large_r_max(voids):
    stats = VoidStatistics(BinsScheeme(radial_bins=_RADIAL))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        stats(voids, r_max=22.0)


def test_result_context(result, voids, bins):
    assert isinstance(result, VoidStatisticsResult)
    assert result.bins_scheeme is bins
    assert len(result) == result.n_voids == len(voids)
    assert result.volume == pytest.approx(_SIZE**3)
    assert result.n_tracers == _N_TRACERS
    assert result.mean_density == pytest.approx(voids.mean_density)
    np.testing.assert_array_equal(result.catalogue_id, np.zeros(_N_VOIDS))
    assert result.properties_ is voids.properties_
    assert set(result.sums.data) == {
        "n_tracers",
        "n_tracers_mu_s",
        "n_tracers_sigma_pi",
    }


def test_result_repr(result):
    text = repr(result)
    assert text.startswith(f"<VoidStatisticsResult {_N_VOIDS}V")
    assert "n_tracers_mu_s" in text


def test_sums_match_brute_force(result, voids):
    centers = np.asarray(voids.centers_)
    xyz = np.asarray(voids.box.xyz_, dtype=float)
    for i, c in enumerate(centers):
        d = xyz - c
        d -= _SIZE * np.round(d / _SIZE)
        expected, _ = np.histogram(np.linalg.norm(d, axis=1), _RADIAL)
        np.testing.assert_array_equal(result.sums["n_tracers"][i], expected)


def test_batches_do_not_change_the_sums(voids, bins, result):
    other = VoidStatistics(bins)(voids, batches=3)
    for key, value in result.sums.data.items():
        np.testing.assert_array_equal(other.sums[key], value)


def test_progress_bar(voids, capsys):
    VoidStatistics(BinsScheeme(radial_bins=_RADIAL))(
        voids, batches=2, progress=True
    )
    err = capsys.readouterr().err
    assert "VoidStatistics" in err
    assert "2/2" in err


def test_velocity_sums_with_a_velocity_box():
    voids = _make_voids(velocities=True)
    out = VoidStatistics(BinsScheeme(radial_bins=_RADIAL))(voids)
    assert "obs_sum_rad_v" in out.sums
    single = out.single()
    assert single.obs_frame_radial_velocity.shape == (_N_VOIDS, 4)


# =============================================================================
# RESULT
# =============================================================================


def _result_with(n_voids, catalogue_id, props=None):
    sums = VoidSums(data={"n_tracers": np.ones((n_voids, 4))})
    return VoidStatisticsResult(
        bins_scheeme=BinsScheeme(radial_bins=_RADIAL),
        sums=sums,
        volume=10,
        n_tracers=5.0,
        catalogue_id=catalogue_id,
        properties_=props if props is not None else GlobalProperties(),
    )


def test_result_converters():
    res = _result_with(2, [0, 1])
    assert isinstance(res.volume, float)
    assert isinstance(res.n_tracers, int)
    assert isinstance(res.catalogue_id, np.ndarray)
    assert res.mean_density == pytest.approx(0.5)


def test_result_checks_catalogue_id_length():
    with pytest.raises(ValueError, match="catalogue_id has 3 entries"):
        _result_with(2, [0, 0, 0])


def test_single(result):
    single = result.single()
    assert isinstance(single, Profiles)
    assert single.integrated_density.shape == (_N_VOIDS, 4)
    assert single.xi_mu_s_map is None
    assert single.property_binning is None
    vol = result.bins_scheeme.radial_volume
    expected = result.sums["n_tracers"] / vol / result.mean_density - 1
    np.testing.assert_allclose(single.diff_density, expected)


def test_stack_groups(result):
    out = result.stack([[0, 1, 2], [3], []])
    assert out.integrated_density.shape == (3, 4)
    assert out.xi_mu_s_map.shape == (3, 4, 4)
    assert out.monopole_moment.shape == (3, 4)
    assert np.all(np.isnan(out.diff_density[2]))
    n = result.sums["n_tracers"][[0, 1, 2]].sum(axis=0)
    vol = result.bins_scheeme.radial_volume
    expected = n / vol / 3 / result.mean_density - 1
    np.testing.assert_allclose(out.diff_density[0], expected)


def test_stack_of_one_void_equals_single(result):
    single = result.single()
    out = result.stack([[i] for i in range(_N_VOIDS)])
    np.testing.assert_allclose(
        out.integrated_density, single.integrated_density
    )


@pytest.mark.parametrize("bad", [[-1], [_N_VOIDS], [0, _N_VOIDS + 5]])
def test_stack_rejects_out_of_range(result, bad):
    with pytest.raises(IndexError, match="out of"):
        result.stack([[0], bad])


def test_stack_with_property_binning(result):
    edges = BinArray(np.array([0.0, 10.0, 20.0]))
    out = result.stack([[0], [1]], property_binning=edges, property_name="x")
    assert out.property_binning is edges
    assert out.property_name == "x"


def test_stacked_by_dict_and_namespace(result, voids):
    edges = [5.0, 10.0, 15.0]
    a = result.stacked({"radius": edges})
    b = result.stacked(Namespace(radius=edges))
    assert list(vars(a)) == ["radius"]
    np.testing.assert_allclose(
        a.radius.integrated_density, b.radius.integrated_density
    )
    assert a.radius.property_name == "radius"
    np.testing.assert_array_equal(a.radius.property_binning.values, edges)
    groups = voids.properties_.radius.filter_by_bins(BinArray(edges))
    manual = result.stack(groups)
    np.testing.assert_allclose(
        a.radius.integrated_density, manual.integrated_density
    )


def test_stacked_rejects_bad_bins_type(result):
    with pytest.raises(TypeError):
        result.stacked([("radius", [0, 1])])


def test_stacked_unknown_property(result):
    with pytest.raises(KeyError, match="not in properties_"):
        result.stacked({"nope": [0, 1]})


def test_stacked_non_numeric_property():
    props = GlobalProperties()
    props.velocity = Velocity(np.ones((2, 3)))
    res = _result_with(2, [0, 0], props)
    with pytest.raises(TypeError, match="not numeric"):
        res.stacked({"velocity": [0, 1]})


def test_stacked_property_length_mismatch():
    props = GlobalProperties()
    props.radius = Radius(np.ones(3))
    res = _result_with(2, [0, 0], props)
    with pytest.raises(ValueError, match="has 3 entries"):
        res.stacked({"radius": [0, 1, 2]})


# =============================================================================
# VOID STATISTICS (voids.stats)
# =============================================================================


def test_void_statistics_namespace(voids):
    out = void_statistics(
        voids,
        radial_bins=_RADIAL,
        mu_s_bins=_MU_S,
        sigma_pi_bins=None,
        grid_n=2,
    )
    assert out.single.integrated_density.shape == (_N_VOIDS, 4)
    assert set(vars(out.stacked)) == set(voids.distribution.names)
    assert "radius" in vars(out.stacked)
    assert hasattr(out, "radius_denv")
    cells = out.radius_denv
    assert sorted(cells) == [1, 2, 3, 4]
    grid = voids.distribution.grid("radius", "denv", n=2)
    for key, profile in cells.items():
        assert profile.integrated_density.shape == (1, 4)
        if len(grid[key]) == 0:
            assert np.all(np.isnan(profile.integrated_density))
    assert out.radius_denv[1].xi_sigma_pi_map is None


def test_void_statistics_stacked_follows_distribution_bins():
    voids = _make_voids(seed=4)
    voids.distribution.set_bins("radius", [5.0, 10.0, 15.0])
    out = void_statistics(
        voids, radial_bins=_RADIAL, mu_s_bins=None, sigma_pi_bins=None
    )
    assert out.stacked.radius.integrated_density.shape == (2, 4)
    np.testing.assert_array_equal(
        out.stacked.radius.property_binning.values, [5.0, 10.0, 15.0]
    )


def test_void_statistics_passes_search_kwargs(monkeypatch, voids):
    seen = {}

    class _Spy(VoidStatistics):
        def __call__(self, voids, **kwargs):
            seen.update(kwargs)
            return super().__call__(voids, **kwargs)

    monkeypatch.setattr(_modes, "VoidStatistics", _Spy)
    void_statistics(
        voids,
        radial_bins=_RADIAL,
        mu_s_bins=None,
        sigma_pi_bins=None,
        batches=2,
        r_max=21.0,
    )
    assert seen == {"batches": 2, "progress": False, "r_max": 21.0}
