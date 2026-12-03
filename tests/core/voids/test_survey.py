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

"""Tests for voidfindertk.core.voids.survey (legacy Voids / SurveyVoids)."""

# =============================================================================
# IMPORTS
# =============================================================================

import pickle
import warnings

import attrs

import matplotlib.pyplot as plt

import numpy as np

import pandas as pd

import pytest

from voidfindertk.core.catalogue.catalogue import Box
from voidfindertk.core.voids import survey
from voidfindertk.core.voids.properties import GlobalProperties, Radius
from voidfindertk.utils import Bunch
from voidfindertk.utils.format_outputs import Namespace

# =============================================================================
# HELPERS
# =============================================================================

_SIZE = 200.0
_N_TRACERS = 1500
_N_VOIDS = 5


def _box(seed=0):
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, _SIZE, (_N_TRACERS, 3))
    v = rng.normal(0, 100, (_N_TRACERS, 3))
    return Box(
        size=_SIZE,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=v[:, 0],
        vy=v[:, 1],
        vz=v[:, 2],
        mass=np.ones(_N_TRACERS),
    )


def _centers():
    return np.array(
        [
            [50.0, 50.0, 50.0],
            [58.0, 50.0, 50.0],
            [150.0, 50.0, 50.0],
            [50.0, 150.0, 50.0],
            [100.0, 100.0, 150.0],
        ]
    )


def _radius():
    return np.array([10.0, 8.0, 12.0, 9.0, 11.0])


def _voids(properties_=None, extra=None, **kwargs):
    return survey.Voids(
        method="legacy",
        box=kwargs.pop("box", _box()),
        centers_=_centers(),
        extra_={"radius": _radius()} if extra is None else extra,
        properties_=(
            Namespace(radius=_radius()) if properties_ is None else properties_
        ),
        **kwargs,
    )


def _survey_voids(**kwargs):
    return survey.SurveyVoids(
        method="survey",
        box=_box(0),
        centers_=_centers(),
        extra_={},
        properties_=Namespace(radius=_radius()),
        box_randoms=_box(1),
        displacement_vector=np.zeros(3),
        catalogue=None,
        randoms=None,
        **kwargs,
    )


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


@pytest.fixture(scope="module")
def searched_survey():
    sv = _survey_voids()
    sv = sv.perform_nn_search(r_min=0, r_max=20, search_type="fixed_scale")
    return sv.perform_nn_search(
        r_min=0, r_max=20, search_type="fixed_scale", data="randoms"
    )


# =============================================================================
# SMALL UTILITIES
# =============================================================================


def test_centers_converter():
    ns = Namespace(a=1)
    assert survey._centers_converter(ns) is ns
    out = survey._centers_converter([[1, 2, 3]])
    assert isinstance(out, np.ndarray)
    assert out.shape == (1, 3)


def test_arr_filter_is_inclusive():
    out = survey._arr_filter(np.arange(10.0), min_=2, max_=5)
    np.testing.assert_array_equal(out, [2, 3, 4, 5])


def test_bunch_filter_with_bunch():
    bunch = Bunch(
        "extra",
        {
            "df": pd.DataFrame({"a": [1, 2, 3]}),
            "series": pd.Series([10, 20, 30]),
            "lst": ["x", "y", "z"],
            "arr": np.array([4.0, 5.0, 6.0]),
            "scalar": 7,
        },
    )
    out = survey._bunch_filter(bunch, [2, 0])
    assert set(out) == {"df", "series", "lst", "arr"}
    assert list(out["df"]["a"]) == [3, 1]
    assert list(out["df"].index) == [0, 1]
    np.testing.assert_array_equal(out["series"], [30, 10])
    assert out["lst"] == ["z", "x"]
    np.testing.assert_array_equal(out["arr"], [6.0, 4.0])


def test_bunch_filter_with_namespace():
    out = survey._bunch_filter(
        Namespace(arr=np.arange(4), name="keep?"), [1, 3]
    )
    assert list(out) == ["arr"]
    np.testing.assert_array_equal(out["arr"], [1, 3])


def test_bunch_filter_rejects_other_types():
    with pytest.raises(TypeError, match="Bunch or Namespace"):
        survey._bunch_filter({"a": np.arange(3)}, [0])


# =============================================================================
# CORRELATION FUNCTION TOOLS
# =============================================================================


def test_get_counts_sums_every_void():
    mu = [np.array([-0.5, 0.5]), np.array([0.5])]
    s = [np.array([1.0, 3.0]), np.array([3.5])]
    out = survey.get_counts(
        mu=mu, s=s, mu_bins=np.array([-1.0, 0.0, 1.0]), s_bins=np.arange(5.0)
    )
    assert out.shape == (4, 2)  # (s, mu)
    expected = np.zeros((4, 2))
    expected[1, 0] = 1
    expected[3, 1] = 2
    np.testing.assert_array_equal(out, expected)


def test_mu_s_correlation_func():
    dd = np.array([[2.0, 0.0], [4.0, 1.0]])
    dr = np.array([[1.0, 0.0], [2.0, 2.0]])
    out = survey.mu_s_correlation_func(dd, dr, n_data=10, n_ran=20)
    # xi = dd n_ran / (dr n_data) - 1; empty dr gives -1
    np.testing.assert_allclose(out, [[3.0, -1.0], [3.0, 0.0]])


def test_xi_s_multipoles_of_a_constant_map():
    mu = np.linspace(-0.9, 0.9, 10)
    s = np.array([1.0, 2.0, 3.0, 4.0])
    xi = np.full((len(mu), len(s)), 0.5)
    mono, s_out = survey._xi_s_multipoles(xi=xi, mu=mu, s=s, n=0)
    np.testing.assert_allclose(mono, 0.5, rtol=1e-6)
    assert s_out is s
    dip, _ = survey._xi_s_multipoles(xi=xi, mu=mu, s=s, n=1)
    np.testing.assert_allclose(dip, 0.0, atol=1e-8)


def test_xi_s_multipoles_of_a_linear_map():
    mu = np.linspace(-0.9, 0.9, 10)
    s = np.array([1.0, 2.0, 3.0, 4.0])
    xi = np.repeat(mu[:, None], len(s), axis=1)
    dip, _ = survey._xi_s_multipoles(xi=xi, mu=mu, s=s, n=1)
    # xi = mu = P_1(mu): dipole 1 (the cubic interpolation extrapolates
    # the line exactly)
    np.testing.assert_allclose(dip, 1.0, rtol=1e-6)


def test_vgcf_interface_with_proportional_counts():
    rng = np.random.default_rng(2)
    mu = [rng.uniform(-1, 1, 200)]
    s = [rng.uniform(0, 20, 200)]
    out = survey.vgcf_interface(
        dd_mu=mu,
        dd_s=s,
        dr_mu=mu,
        dr_s=s,
        mu_bins=np.linspace(-1, 1, 5),
        s_bins=np.linspace(0, 20, 5),
        n_data=1,
        n_ran=1,
    )
    assert isinstance(out, survey.SurveyCorrFunc)
    np.testing.assert_allclose(out.s, [2.5, 7.5, 12.5, 17.5])
    np.testing.assert_allclose(out.monopole, 0.0, atol=1e-8)
    np.testing.assert_allclose(out.dipole, 0.0, atol=1e-8)
    np.testing.assert_allclose(out.quadrupole, 0.0, atol=1e-8)


# =============================================================================
# SURVEY CORRFUNC
# =============================================================================


def test_survey_corrfunc_properties_and_plots():
    s = np.array([1.0, 2.0, 3.0])
    cf = survey.SurveyCorrFunc(
        s=s,
        monopole=np.array([1.0, 0.5, 0.0]),
        dipole=np.zeros(3),
        quadrupole=np.array([-1.0, 0.0, 1.0]),
    )
    assert cf.s is s
    np.testing.assert_array_equal(cf.dipole, 0.0)
    assert isinstance(cf.plot, survey.CorrFuncPlotter)
    for name in ("monopole", "dipole", "quadrupole"):
        _, ax = plt.subplots()
        out = getattr(cf.plot, name)(ax=ax)
        assert out is ax
        np.testing.assert_array_equal(ax.lines[0].get_xdata(), s)
        np.testing.assert_array_equal(
            ax.lines[0].get_ydata(), getattr(cf, name)
        )
    plt.figure()
    assert cf.plot.monopole() is plt.gca()


# =============================================================================
# LOS HANDLER
# =============================================================================


def test_los_handler():
    disp = np.array([1.0, 0.0, 0.0])
    centers = np.array([[4.0, 0.0, 0.0], [1.0, 3.0, 0.0]])
    xyz = [np.array([[0.0, 2.0, 0.0]]), np.array([[0.0, 0.0, 4.0]])]
    los = survey.LosHandler(
        disp_vector=disp, voids_centers=centers, counts_xyz=xyz
    )
    assert los.disp_vector is disp
    assert los.voids_centers is centers
    assert los.counts_xyz is xyz
    np.testing.assert_allclose(
        los.los("void_centers"), [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
    )
    mid = los.los("midpoint")
    # void 0: center (3, 0, 0) + (0, 1, 0); void 1: (0, 3, 0) + (0, 0, 2)
    np.testing.assert_allclose(mid[0], [[3.0, 1.0, 0.0]] / np.sqrt(10))
    np.testing.assert_allclose(mid[1], [[0.0, 3.0, 2.0]] / np.sqrt(13))
    with pytest.raises(ValueError):
        los.los("other")


# =============================================================================
# VOIDS
# =============================================================================


def test_voids_basics():
    voids = _voids()
    assert len(voids) == _N_VOIDS
    assert repr(voids) == f"<Voids 'legacy' {_N_VOIDS}V, {_N_TRACERS}T>"
    assert voids.framework == "No Framework"
    assert voids.counts_ is None
    assert isinstance(voids.extra_, Bunch)
    assert isinstance(voids.plot, survey.VoidPlotter)


def test_voids_is_frozen():
    with pytest.raises(attrs.exceptions.FrozenInstanceError):
        _voids().method = "x"


def test_get_radius_from_properties():
    voids = _voids(extra={})
    np.testing.assert_array_equal(voids._get_radius, _radius())


def test_get_radius_falls_back_to_extra(capsys):
    voids = _voids(properties_=Namespace())
    np.testing.assert_array_equal(voids._get_radius, _radius())
    assert "falling back" in capsys.readouterr().out


def test_get_radius_missing():
    with pytest.raises(ValueError, match="radius should be available"):
        _voids(properties_=Namespace(), extra={})._get_radius


@pytest.mark.xfail(
    reason="survey.py:485 calls vars() on GlobalProperties, which has "
    "slots and no __dict__",
    strict=True,
)
def test_get_radius_with_global_properties():
    props = GlobalProperties()
    props.radius = Radius(_radius())
    voids = _voids(properties_=props)
    np.testing.assert_array_equal(voids._get_radius, _radius())


@pytest.mark.xfail(
    reason="survey.py:460 'framework = str = attrs.field()' also creates "
    "a spurious 'str' field",
    strict=True,
)
def test_no_spurious_str_field():
    assert "str" not in [f.name for f in attrs.fields(survey.Voids)]


def test_filter_by():
    voids = _voids()
    out = voids.filter_by(_radius(), min_=9.0, max_=11.0)
    np.testing.assert_array_equal(out, [0, 3, 4])


def test_to_dict_and_copy():
    voids = _voids()
    d = voids.to_dict()
    assert "plot" not in d
    assert d["method"] == "legacy"
    other = voids.copy(method="other")
    assert other.method == "other"
    assert other is not voids
    np.testing.assert_array_equal(other.centers_, voids.centers_)


def test_copy_moves_unknown_keys_to_properties():
    voids = _voids()
    out = voids.copy(volume=np.arange(_N_VOIDS))
    assert isinstance(out.properties_, Namespace)
    np.testing.assert_array_equal(out.properties_.volume, np.arange(5))
    np.testing.assert_array_equal(out.properties_.radius, _radius())


def test_filter_by_index_with_global_properties():
    props = GlobalProperties()
    props.radius = Radius(_radius())
    voids = _voids(
        properties_=props,
        tracers_in_voids_=[np.arange(i + 1) for i in range(_N_VOIDS)],
    )
    out = voids.filter_by_index([4, 1])
    assert len(out) == 2
    np.testing.assert_array_equal(out.centers_, _centers()[[4, 1]])
    np.testing.assert_array_equal(out.properties_.radius, _radius()[[4, 1]])
    np.testing.assert_array_equal(out.extra_.radius, _radius()[[4, 1]])
    np.testing.assert_array_equal(out.tracers_in_voids_[0], np.arange(5))
    assert out.counts_ is None


def test_filter_by_index_without_tracers():
    voids = _voids(properties_=GlobalProperties(), tracers_in_voids_=None)
    assert voids.filter_by_index([0]).tracers_in_voids_ is None
    voids = _voids(properties_=GlobalProperties())
    assert voids.filter_by_index([0]).tracers_in_voids_ is None


def test_filter_by_index_filters_counts():
    voids = _voids(properties_=GlobalProperties()).perform_nn_search(
        r_min=0, r_max=15, search_type="fixed_scale"
    )
    out = voids.filter_by_index([2, 0])
    assert len(out.counts_.dist) == 2
    np.testing.assert_array_equal(out.counts_.dist[0], voids.counts_.dist[2])


def test_to_pickle(tmp_path):
    voids = _voids()
    path = tmp_path / "voids.pkl"
    voids.to_pickle(path)
    with open(path, "rb") as f:
        loaded = pickle.load(f)
    assert isinstance(loaded, survey.Voids)
    np.testing.assert_array_equal(loaded.centers_, voids.centers_)


def test_void_size_function():
    voids = _voids()
    out = voids.void_size_function(bins=np.array([7.0, 10.0, 13.0]))
    # the bins are mapped to log-spaced bins and the output is log10
    edges = np.logspace(np.log10(7.0), np.log10(13.0), 3)
    np.testing.assert_allclose(
        out.radius, np.log10(edges[:-1] + edges[1:]) - np.log10(2)
    )
    counts = np.array([2, 3])  # radii 8, 9 | 10, 11, 12
    expected = counts / (_SIZE**3 * np.diff(np.log10(edges)))
    np.testing.assert_allclose(out.vsf, np.log10(expected))
    assert voids.vsf == voids.void_size_function


def test_clean_overlap():
    props = GlobalProperties()
    props.radius = Radius(_radius())
    voids = _voids(properties_=props)
    out = voids.clean("overlap", radius=_radius())
    # voids 0 and 1 overlap: the larger one (0) is kept
    assert len(out) == 4
    np.testing.assert_array_equal(out.centers_, _centers()[[0, 2, 3, 4]])


def test_find_radius_from_extra(capsys):
    voids = _voids(properties_=Namespace())
    voids.find_radius(radius_method="extra")
    np.testing.assert_array_equal(voids.properties_.radius, _radius())
    assert "Saved property 'radius'" in capsys.readouterr().out


# =============================================================================
# VOIDS: NN SEARCH AND PROFILES
# =============================================================================


def test_perform_nn_search_fixed_scale(capsys):
    voids = _voids()
    out = voids.perform_nn_search(
        r_min=0, r_max=15.0, search_type="fixed_scale"
    )
    assert voids.counts_ is None
    assert len(out.counts_.dist) == _N_VOIDS
    assert "counts_" in capsys.readouterr().out
    xyz = np.asarray(voids.box.xyz_, dtype=float)
    for c, dist in zip(_centers(), out.counts_.dist):
        d = np.linalg.norm(xyz - c, axis=1)
        assert len(dist) == np.sum(d <= 15.0)
        assert np.all(np.asarray(dist) <= 15.0)


def test_perform_nn_search_shell():
    voids = _voids()
    out = voids.perform_nn_search(
        r_min=5.0,
        r_max=15.0,
        search_type="fixed_scale",
        nn_search_method="grispy_shell",
    )
    for dist in out.counts_.dist:
        assert np.all((np.asarray(dist) >= 5.0) & (np.asarray(dist) <= 15))


@pytest.mark.filterwarnings("ignore:WARNING. max_rad value too high")
def test_perform_nn_search_scaled_radius():
    voids = _voids(properties_=Namespace(radius=Radius(_radius())))
    out = voids.perform_nn_search(
        r_min=0.0,
        r_max=1.0,
        nn_search_method="kdtree_point_bubble",
    )
    for r, dist in zip(_radius(), out.counts_.dist):
        assert np.all(np.asarray(dist) <= r)


def test_perform_nn_search_scaled_radius_warns_for_large_radius():
    voids = _voids(properties_=Namespace(radius=Radius(_radius())))
    with pytest.warns(UserWarning, match="max_rad value too high"):
        voids.perform_nn_search(r_min=0.0, r_max=5.0)


@pytest.mark.xfail(
    reason="survey.py:799 (and 1056) the size warning multiplies the "
    "already scaled r_max by the radius again: it warns for small searches",
    strict=True,
)
def test_perform_nn_search_scaled_radius_small_search_does_not_warn():
    voids = _voids(properties_=Namespace(radius=Radius(_radius())))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        voids.perform_nn_search(
            r_min=0.0, r_max=1.0, nn_search_method="kdtree_point_bubble"
        )


def test_perform_nn_search_tree_bubble_needs_fixed_scale():
    voids = _voids(properties_=Namespace(radius=Radius(_radius())))
    with pytest.raises(ValueError, match="kdtree_tree_bubble"):
        voids.perform_nn_search(
            r_min=0.0, r_max=1.0, nn_search_method="kdtree_tree_bubble"
        )


@pytest.mark.parametrize(
    "kwargs",
    [
        {"search_type": "other"},
        {"nn_search_method": "other", "search_type": "fixed_scale"},
    ],
)
def test_perform_nn_search_validates_options(kwargs):
    with pytest.raises(ValueError):
        _voids().perform_nn_search(r_min=0, r_max=1, **kwargs)


def test_perform_nn_search_validates_r_type():
    with pytest.raises(TypeError):
        _voids().perform_nn_search(
            r_min="0", r_max=1, search_type="fixed_scale"
        )


@pytest.mark.xfail(
    reason="survey.py:784 uses '_get_radius.property', which fails when "
    "the radius comes from extra_ (a plain array)",
    strict=True,
)
def test_perform_nn_search_scaled_radius_from_extra():
    voids = _voids(properties_=Namespace())
    out = voids.perform_nn_search(
        r_min=0.0, r_max=1.0, nn_search_method="kdtree_point_bubble"
    )
    assert len(out.counts_.dist) == _N_VOIDS


def test_profiles_need_counts():
    voids = _voids()
    with pytest.raises(AttributeError, match="Set counts"):
        voids.void_density_profile()
    with pytest.raises(AttributeError, match="Set counts"):
        voids.void_velocity_profile()


def test_void_density_profile():
    voids = _voids().perform_nn_search(
        r_min=0, r_max=20.0, search_type="fixed_scale"
    )
    out = voids.vdp()
    assert hasattr(out, "integrated")
    assert hasattr(out, "differential")


def test_voids_velocity():
    voids = _voids().perform_nn_search(
        r_min=0, r_max=20.0, search_type="fixed_scale"
    )
    with pytest.warns(UserWarning):
        voids.voids_velocity(void_radius_range=[0.5, 1.5])
    velocity = voids.properties_.velocity
    assert velocity is not None


def test_void_representation(capsys):
    voids = _voids().perform_nn_search(
        r_min=0, r_max=20.0, search_type="fixed_scale"
    )
    voids.void_representation()
    assert hasattr(voids.properties_, "void_repr")
    assert "void_repr" in capsys.readouterr().out


@pytest.mark.xfail(
    reason="survey.py:664 vgccf passes counts without 'mu_s' to "
    "correlation_function.interface",
    strict=True,
)
def test_vgccf():
    voids = _voids().perform_nn_search(
        r_min=0, r_max=20.0, search_type="fixed_scale"
    )
    voids.vgccf()
    assert hasattr(voids.properties_, "vgccf")


@pytest.mark.xfail(
    reason="survey.py:733 void_velocity_profile relies on "
    "counter_tools.radial_velocity, which no longer exists",
    strict=True,
)
def test_void_velocity_profile():
    voids = _voids().perform_nn_search(
        r_min=0, r_max=20.0, search_type="fixed_scale"
    )
    voids.vvp()
    assert hasattr(voids.properties_, "vvp")


# =============================================================================
# VOID PLOTTER
# =============================================================================


def test_plotter_repr_and_default_kind():
    plotter = _voids().plot
    assert plotter._default_kind == "void_size_function"
    assert "VoidPlotter" in repr(plotter)


def test_plot_void_size_function():
    _, ax = plt.subplots()
    out = _voids().plot.void_size_function(
        bins=np.array([7.0, 10.0, 13.0]), ax=ax, label="mine"
    )
    assert out is ax
    assert ax.get_title().startswith("Void Size Function")
    expected = _voids().void_size_function(bins=np.array([7.0, 10.0, 13.0]))
    np.testing.assert_allclose(ax.lines[0].get_xdata(), expected.radius)
    np.testing.assert_allclose(ax.lines[0].get_ydata(), expected.vsf)
    assert ax.get_legend().get_texts()[0].get_text() == "mine"


@pytest.mark.xfail(
    reason="survey.py:322 VoidPlotter.void reads voids.tracers and "
    "voids.centers, which do not exist (tracers_in_voids_, centers_)",
    strict=True,
)
def test_plot_void():
    voids = _voids(tracers_in_voids_=[np.arange(10)] * _N_VOIDS)
    ax = voids.plot.void(0)
    assert len(ax) == 2


# =============================================================================
# SURVEY VOIDS
# =============================================================================


def test_survey_voids_nn_search_catalogue_and_randoms(searched_survey):
    assert len(searched_survey.counts_.dist) == _N_VOIDS
    assert len(searched_survey.counts_ran_.dist) == _N_VOIDS
    sv = _survey_voids()
    assert sv.counts_ran_ is None
    assert sv.box_randoms is not sv.box


def test_survey_voids_rejects_unknown_data():
    with pytest.raises(ValueError, match="'catalogue' or 'randoms'"):
        _survey_voids().perform_nn_search(r_min=0, r_max=10, data="x")


@pytest.mark.parametrize(
    "kwargs",
    [
        {"search_type": "other"},
        {"nn_search_method": "other", "search_type": "fixed_scale"},
    ],
)
def test_survey_voids_validates_options(kwargs):
    with pytest.raises(ValueError):
        _survey_voids().perform_nn_search(r_min=0, r_max=1, **kwargs)


def test_survey_voids_tree_bubble_needs_fixed_scale():
    with pytest.raises(ValueError, match="kdtree_tree_bubble"):
        _survey_voids().perform_nn_search(
            r_min=0, r_max=1, nn_search_method="kdtree_tree_bubble"
        )


def test_survey_voids_shell_search():
    out = _survey_voids().perform_nn_search(
        r_min=2.0,
        r_max=10.0,
        search_type="fixed_scale",
        nn_search_method="grispy_shell",
    )
    for dist in out.counts_.dist:
        assert np.all(np.asarray(dist) >= 2.0)


@pytest.mark.filterwarnings("ignore:WARNING. max_rad value too high")
def test_survey_voids_scaled_radius():
    out = _survey_voids().perform_nn_search(
        r_min=0, r_max=1.5, nn_search_method="kdtree_point_bubble"
    )
    assert len(out.counts_.dist) == _N_VOIDS
    for r, dist in zip(_radius(), out.counts_.dist):
        assert np.all(np.asarray(dist) <= 1.5 * r)


def test_survey_voids_filter_by_index(searched_survey):
    out = searched_survey.filter_by_index([3, 1])
    assert isinstance(out, survey.SurveyVoids)
    assert len(out) == 2
    np.testing.assert_array_equal(out.centers_, _centers()[[3, 1]])
    np.testing.assert_array_equal(out.properties_.radius, _radius()[[3, 1]])
    np.testing.assert_array_equal(
        out.counts_ran_.dist[0], searched_survey.counts_ran_.dist[3]
    )
    assert out.tracers_in_voids_ is None


def test_survey_voids_filter_by_index_without_counts():
    sv = _survey_voids(tracers_in_voids_=[np.arange(3)] * _N_VOIDS)
    out = sv.filter_by_index([0, 4])
    assert out.counts_ is None and out.counts_ran_ is None
    assert len(out.tracers_in_voids_) == 2


@pytest.mark.parametrize("los", ["void_centers", "midpoint"])
def test_survey_voids_vgcf(searched_survey, los):
    out = searched_survey.vgcf(
        mu_bins=np.linspace(-1, 1, 5), s_bins=np.linspace(0, 20, 5), los=los
    )
    assert isinstance(out, survey.SurveyCorrFunc)
    np.testing.assert_allclose(out.s, [2.5, 7.5, 12.5, 17.5])
    for name in ("monopole", "dipole", "quadrupole"):
        values = getattr(out, name)
        assert values.shape == (4,)
        assert np.all(np.isfinite(values))
    # same number of data and random tracers, both uniform
    assert np.all(np.abs(out.monopole[1:]) < 1.0)
