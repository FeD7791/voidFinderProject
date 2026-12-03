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

"""Tests for voidfindertk.io.

Legacy helpers (to_pickle, load_from_pickle, read_table) and the ensemble
I/O: RawSource, read_centers, raw_ensemble, save_ensemble and read_ensemble.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import json
import pathlib

import attrs

import numpy as np

import pandas as pd

import pytest

from voidfindertk import io
from voidfindertk.core.catalogue import Catalogue, VFTKCosmology
from voidfindertk.core.frameworks.strategies.denv import EntropyAnalysis
from voidfindertk.core.frameworks.strategies.geometry import sphere_geometry
from voidfindertk.core.voids.framework_info import FrameworkInfo
from voidfindertk.core.voids.periodic import VoidsEnsemble, VoidsSingle
from voidfindertk.core.voids.properties import (
    DeltaEnv,
    Radius,
    Tracers,
    Velocity,
)
from voidfindertk.core.voids.properties.geometry import Geometry

# =============================================================================
# FIXTURES
# =============================================================================

SPEC = [(100.0, 300, 6), (200.0, 400, 4), (150.0, 200, 5)]


@pytest.fixture(scope="module")
def cosmo():
    return VFTKCosmology.from_dict(
        {
            "Om0": 0.285,
            "Ode0": 0.715,
            "H0": 69.5,
            "sigma8": 0.828,
            "ns": 0.9632,
            "Ob0": 0.045,
        }
    )


@pytest.fixture
def raw_files(tmp_path):
    """Tracers (x y z vx vy vz, tab separated) and centers (csv) per box."""
    rng = np.random.default_rng(0)
    tracers, centers, data = [], [], []
    for i, (size, n_tracers, n_voids) in enumerate(SPEC):
        tr = np.column_stack(
            [
                rng.uniform(0, size, (n_tracers, 3)),
                rng.normal(0, 300, (n_tracers, 3)),
            ]
        )
        ce = rng.uniform(0, size, (n_voids, 3))
        np.savetxt(tmp_path / f"tracers_{i}.txt", tr, delimiter="\t")
        np.savetxt(
            tmp_path / f"centers_{i}.csv", ce, delimiter=",", header="x,y,z"
        )
        tracers.append(tmp_path / f"tracers_{i}.txt")
        centers.append(tmp_path / f"centers_{i}.csv")
        data.append((tr, ce))
    return tracers, centers, data


@pytest.fixture
def source_kwargs():
    return {"v_xyz": (3, 4, 5), "tracers_kwargs": {"sep": "\t"}}


@pytest.fixture
def ensemble(raw_files, cosmo, source_kwargs):
    tracers, centers, _ = raw_files
    return io.raw_ensemble(
        tracers,
        centers,
        box_size=[s[0] for s in SPEC],
        cosmo=cosmo,
        method="test",
        **source_kwargs,
    )


# =============================================================================
# read_centers
# =============================================================================


def test_read_centers_csv_with_comment_header(raw_files):
    _, centers, data = raw_files
    np.testing.assert_allclose(io.read_centers(centers[0]), data[0][1])


def test_read_centers_whitespace_and_usecols(tmp_path):
    arr = np.arange(12.0).reshape(3, 4)
    np.savetxt(tmp_path / "c.txt", arr)
    np.testing.assert_allclose(io.read_centers(tmp_path / "c.txt"), arr[:, :3])
    np.testing.assert_allclose(
        io.read_centers(tmp_path / "c.txt", usecols=[1, 2, 3]), arr[:, 1:]
    )


def test_read_centers_wrong_columns(tmp_path):
    np.savetxt(tmp_path / "c.txt", np.ones((3, 2)))
    with pytest.raises(ValueError):
        io.read_centers(tmp_path / "c.txt")


# =============================================================================
# RawSource
# =============================================================================


def test_raw_source_load(raw_files, cosmo, source_kwargs):
    tracers, centers, data = raw_files
    src = io.RawSource(
        tracers=tracers[1],
        centers=centers[1],
        box_size=200,
        cosmo=cosmo,
        method="zobov",
        **source_kwargs,
    )
    voids = src.load()
    assert isinstance(voids, VoidsSingle)
    assert voids.method == "zobov"
    assert voids.box.size == 200.0  # int box_size stored as float
    assert voids.n_tracers == 400
    np.testing.assert_allclose(voids.box.xyz_, data[1][0][:, :3])
    np.testing.assert_allclose(voids.box.v_xyz_, data[1][0][:, 3:])
    np.testing.assert_allclose(voids.centers_, data[1][1])
    assert voids.framework.name == "DefaultFramework"
    assert np.isnan(np.asarray(voids.properties_.radius)).all()
    assert len(voids.extra_.to_dict) == 0  # no extra_columns requested
    assert src.tracers.is_absolute()


@pytest.mark.parametrize(
    "kwargs, error",
    [
        ({"box_size": 0}, ValueError),
        ({"cosmo": "planck"}, TypeError),
        ({"xyz": (0, 1)}, ValueError),
        ({"v_xyz": (3, 4)}, ValueError),
        ({"tracers_kwargs": {"header": 0}}, ValueError),
    ],
)
def test_raw_source_validation(raw_files, cosmo, kwargs, error):
    tracers, centers, _ = raw_files
    params = {
        "tracers": tracers[0],
        "centers": centers[0],
        "box_size": 100.0,
        "cosmo": cosmo,
    }
    params.update(kwargs)
    with pytest.raises(error):
        io.RawSource(**params)


def test_raw_source_manifest_roundtrip(raw_files, cosmo, source_kwargs):
    tracers, centers, _ = raw_files
    src = io.RawSource(
        tracers=tracers[0],
        centers=centers[0],
        box_size=100.0,
        cosmo=cosmo,
        **source_kwargs,
    )
    data = json.loads(json.dumps(src.to_manifest()))
    assert "cosmo" not in data
    assert io.RawSource.from_manifest(data, cosmo=cosmo) == src


def test_raw_source_manifest_not_serialisable(raw_files, cosmo):
    tracers, centers, _ = raw_files
    src = io.RawSource(
        tracers=tracers[0],
        centers=centers[0],
        box_size=100.0,
        cosmo=cosmo,
        tracers_kwargs={"dtype": np.float32},
    )
    with pytest.raises(TypeError):
        src.to_manifest()


def test_raw_source_from_manifest_unknown_kind(cosmo):
    with pytest.raises(ValueError):
        io.RawSource.from_manifest({"kind": "pickle"}, cosmo=cosmo)


# =============================================================================
# raw_ensemble
# =============================================================================


def test_raw_ensemble(ensemble, raw_files):
    _, _, data = raw_files
    assert isinstance(ensemble, VoidsEnsemble)
    assert len(ensemble) == sum(s[2] for s in SPEC)
    assert ensemble.volume == sum(s[0] ** 3 for s in SPEC)
    assert ensemble.n_tracers == sum(s[1] for s in SPEC)
    np.testing.assert_allclose(ensemble.load_member(2).centers_, data[2][1])


def test_raw_ensemble_scalar_box_size(raw_files, cosmo, source_kwargs):
    tracers, centers, _ = raw_files
    ens = io.raw_ensemble(
        tracers, centers, box_size=500.0, cosmo=cosmo, **source_kwargs
    )
    assert ens.volume == 3 * 500.0**3


def test_raw_ensemble_errors(raw_files, cosmo):
    tracers, centers, _ = raw_files
    with pytest.raises(ValueError):
        io.raw_ensemble(tracers, centers[:2], box_size=1.0, cosmo=cosmo)
    with pytest.raises(ValueError):
        io.raw_ensemble(tracers, centers, box_size=[1.0, 2.0], cosmo=cosmo)


# =============================================================================
# save_ensemble / read_ensemble
# =============================================================================


def test_save_and_read_roundtrip(ensemble, cosmo, tmp_path):
    radius = np.linspace(5, 10, len(ensemble))
    ensemble.properties_.radius = Radius(radius=radius)
    filtered = ensemble.filter_by_index([10, 2, 7, 0])

    directory = io.save_ensemble(filtered, tmp_path / "ens")
    assert sorted(p.name for p in directory.iterdir()) == [
        io.ARRAYS_NAME,
        io.MANIFEST_NAME,
    ]
    loaded = io.read_ensemble(tmp_path / "ens", cosmo=cosmo)

    assert loaded.info == filtered.info
    assert loaded.sources == filtered.sources
    for a, b in zip(loaded.selection, filtered.selection):
        np.testing.assert_array_equal(a, b)
    assert isinstance(loaded.properties_.radius, Radius)
    np.testing.assert_array_equal(
        np.asarray(loaded.properties_.radius),
        np.asarray(filtered.properties_.radius),
    )
    np.testing.assert_allclose(
        loaded.load_member(2).centers_, filtered.load_member(2).centers_
    )


def test_read_ensemble_loads_no_box(ensemble, cosmo, tmp_path, monkeypatch):
    io.save_ensemble(ensemble, tmp_path / "ens")

    def fail(self):
        raise AssertionError("read_ensemble must not load members")

    monkeypatch.setattr(io.RawSource, "load", fail)
    loaded = io.read_ensemble(tmp_path / "ens", cosmo=cosmo)
    assert len(loaded) == len(ensemble)


def test_save_ensemble_errors(ensemble, tmp_path):
    with pytest.raises(TypeError):
        io.save_ensemble(ensemble.load_member(0), tmp_path / "x")

    @attrs.define
    class MemorySource:
        voids: VoidsSingle

        def load(self):
            return self.voids

    in_memory = VoidsEnsemble.from_sources(
        [MemorySource(ensemble.load_member(0))]
    )
    with pytest.raises(TypeError):
        io.save_ensemble(in_memory, tmp_path / "x")

    ensemble.properties_.tracers = Tracers(
        tracers=[np.array(["not", "numeric"])] * len(ensemble)
    )
    with pytest.raises(TypeError):
        io.save_ensemble(ensemble, tmp_path / "x")


def test_save_and_read_tracers(ensemble, cosmo, tmp_path):
    rows = [np.arange(i, dtype=np.int64) for i in range(len(ensemble))]
    rows[2] = []  # empty rows (also plain lists) are allowed
    ensemble.properties_.tracers = Tracers(tracers=rows)
    io.save_ensemble(ensemble, tmp_path / "ens")
    loaded = io.read_ensemble(tmp_path / "ens", cosmo=cosmo)

    tracers = loaded.properties_.tracers.tracers
    assert isinstance(loaded.properties_.tracers, Tracers)
    assert len(tracers) == len(rows)
    for got, expected in zip(tracers, rows):
        np.testing.assert_array_equal(got, expected)
        assert got.dtype == np.int64
    # members get their own slice
    member = loaded.load_member(1)
    np.testing.assert_array_equal(
        member.properties_.tracers.tracers[0], rows[SPEC[0][2]]
    )


def test_save_and_read_velocity(ensemble, cosmo, tmp_path):
    values = np.arange(3 * len(ensemble), dtype=float).reshape(-1, 3)
    values[1] = np.nan
    ensemble.properties_.velocity = Velocity(velocity=values)
    io.save_ensemble(ensemble, tmp_path / "ens")
    loaded = io.read_ensemble(tmp_path / "ens", cosmo=cosmo)

    assert isinstance(loaded.properties_.velocity, Velocity)
    np.testing.assert_array_equal(
        np.asarray(loaded.properties_.velocity), values
    )
    member = loaded.load_member(1)
    np.testing.assert_array_equal(
        np.asarray(member.properties_.velocity)[0], values[SPEC[0][2]]
    )


def test_save_and_read_geometry(ensemble, cosmo, tmp_path):
    radius = np.linspace(5, 9, len(ensemble))
    radius[1] = np.nan  # no geometry for this void
    vertices, faces = sphere_geometry(radius)
    ensemble.properties_.geometry = Geometry(vertices=vertices, faces=faces)
    io.save_ensemble(ensemble, tmp_path / "ens")
    loaded = io.read_ensemble(tmp_path / "ens", cosmo=cosmo).properties_

    assert isinstance(loaded.geometry, Geometry)
    for got, expected in zip(loaded.geometry.vertices, vertices):
        np.testing.assert_array_equal(got, expected)
        assert got.shape[1:] == (3,)
    for got, expected in zip(loaded.geometry.faces, faces):
        np.testing.assert_array_equal(got, expected)
    np.testing.assert_array_equal(
        np.isnan(loaded.geometry.volume()), np.isnan(radius)
    )


def test_save_and_read_framework(ensemble, cosmo, tmp_path):
    info = FrameworkInfo(name="SomeFramework", parameters={"delta": -0.8})
    processed = attrs.evolve(ensemble, framework=info)
    io.save_ensemble(processed, tmp_path / "ens")
    loaded = io.read_ensemble(tmp_path / "ens", cosmo=cosmo)
    assert loaded.framework == info
    assert loaded.load_member(0).framework == info


def test_raw_ensemble_has_default_framework(ensemble):
    assert ensemble.framework == FrameworkInfo(name="DefaultFramework")
    assert ensemble.load_member(0).framework.name == "DefaultFramework"


def test_read_ensemble_rejects_bad_manifest(ensemble, cosmo, tmp_path):
    directory = io.save_ensemble(ensemble, tmp_path / "ens")
    manifest_path = directory / io.MANIFEST_NAME
    manifest = json.loads(manifest_path.read_text())

    for key, value in (("format", "other"), ("version", 99)):
        bad = {**manifest, key: value}
        manifest_path.write_text(json.dumps(bad))
        with pytest.raises(ValueError):
            io.read_ensemble(directory, cosmo=cosmo)


def test_read_ensemble_refuses_foreign_property_module(
    ensemble, cosmo, tmp_path
):
    ensemble.properties_.radius = Radius(radius=np.ones(len(ensemble)))
    directory = io.save_ensemble(ensemble, tmp_path / "ens")
    manifest_path = directory / io.MANIFEST_NAME
    manifest = json.loads(manifest_path.read_text())
    manifest["properties"]["radius"]["module"] = "os"
    manifest_path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError):
        io.read_ensemble(directory, cosmo=cosmo)


# =============================================================================
# extra_columns
# =============================================================================


@pytest.fixture
def centers_with_extra(tmp_path):
    rng = np.random.default_rng(3)
    table = np.column_stack(
        [
            rng.uniform(0, 100, (5, 3)),
            rng.uniform(5, 10, 5),
            np.arange(5.0),
        ]
    )
    np.savetxt(tmp_path / "centers_extra.txt", table)
    return tmp_path / "centers_extra.txt", table


def test_read_columns(centers_with_extra):
    path, table = centers_with_extra
    out = io.read_columns(path, {"radius": 3, "rank": 4})
    np.testing.assert_allclose(out["radius"], table[:, 3])
    np.testing.assert_allclose(out["rank"], table[:, 4])
    assert io.read_columns(path, {}) == {}


def test_raw_source_extra_columns(raw_files, cosmo, centers_with_extra):
    tracers, _, _ = raw_files
    path, table = centers_with_extra
    src = io.RawSource(
        tracers=tracers[0],
        centers=path,
        box_size=100.0,
        cosmo=cosmo,
        tracers_kwargs={"sep": "\t"},
        extra_columns={"radius": 3, "rank": 4},
    )
    voids = src.load()
    np.testing.assert_allclose(voids.centers_, table[:, :3])
    np.testing.assert_allclose(voids.extra_.rank, table[:, 4])
    # named like a framework property -> becomes the property
    np.testing.assert_allclose(
        np.asarray(voids.properties_.radius), table[:, 3]
    )
    assert (
        io.RawSource.from_manifest(
            json.loads(json.dumps(src.to_manifest())), cosmo=cosmo
        )
        == src
    )


def test_raw_source_extra_columns_names(raw_files, cosmo, centers_with_extra):
    tracers, _, _ = raw_files
    path, _ = centers_with_extra
    with pytest.raises(ValueError):
        io.RawSource(
            tracers=tracers[0],
            centers=path,
            box_size=100.0,
            cosmo=cosmo,
            extra_columns={"not valid": 3},
        )


def test_raw_ensemble_with_extra_radius(raw_files, cosmo, centers_with_extra):
    tracers, _, _ = raw_files
    path, table = centers_with_extra
    ens = io.raw_ensemble(
        tracers[:2],
        [path, path],
        box_size=[100.0, 200.0],
        cosmo=cosmo,
        tracers_kwargs={"sep": "\t"},
        extra_columns={"radius": 3},
    )
    np.testing.assert_allclose(
        np.asarray(ens.properties_.radius), np.tile(table[:, 3], 2)
    )


def test_save_and_read_entropy_analysis(ensemble, cosmo, tmp_path):
    n, n_bins = len(ensemble), 6
    rng = np.random.default_rng(0)
    dist = np.linspace(1, 11, n_bins)
    analysis = EntropyAnalysis(
        kmax=1.5,
        entropymax=2.0,
        entropy=rng.random(4),
        k_bins=np.linspace(1, 2, 4),
        discretization_bins=np.linspace(-1, 1, 5),
        threshold_radius=rng.uniform(4, 6, n),
        integrated_delta=-1 + np.cumsum(rng.random((n, n_bins)), axis=1) / 3,
        dist=dist,
    )
    ensemble.properties_.denv = DeltaEnv(
        denv=rng.random(n), entropy_analysis=analysis
    )
    io.save_ensemble(ensemble, tmp_path / "ens")
    loaded = io.read_ensemble(tmp_path / "ens", cosmo=cosmo)

    got = loaded.properties_.denv.entropy_analysis
    assert isinstance(got, EntropyAnalysis)
    assert got.kmax == 1.5 and got.entropymax == 2.0
    for name in (
        "entropy",
        "k_bins",
        "discretization_bins",
        "threshold_radius",
        "integrated_delta",
        "dist",
    ):
        np.testing.assert_allclose(getattr(got, name), getattr(analysis, name))
    # the interpolations are rebuilt from the saved profiles and binning
    x = dist / got.threshold_radius[0]
    np.testing.assert_allclose(
        got.norm_profiles[0](x), analysis.integrated_delta[0]
    )


def test_save_and_read_denv_without_analysis(ensemble, cosmo, tmp_path):
    io.save_ensemble(ensemble, tmp_path / "ens")
    loaded = io.read_ensemble(tmp_path / "ens", cosmo=cosmo)
    assert loaded.properties_.denv.entropy_analysis is None


# =============================================================================
# LEGACY HELPERS: to_pickle / load_from_pickle / read_table
# =============================================================================


def test_to_pickle_to_path_and_load(tmp_path):
    obj = {"a": np.arange(3), "b": "text"}
    path = tmp_path / "obj.pkl"
    io.to_pickle(obj, path)
    loaded = io.load_from_pickle(path)
    np.testing.assert_array_equal(loaded["a"], obj["a"])
    assert loaded["b"] == "text"

    io.to_pickle([1, 2], str(tmp_path / "list.pkl"))
    assert io.load_from_pickle(tmp_path / "list.pkl") == [1, 2]


def test_to_pickle_flag_uses_class_name(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    io.to_pickle({"x": 1}, True)
    assert (tmp_path / "dict.pkl").is_file()
    assert io.load_from_pickle(tmp_path / "dict.pkl") == {"x": 1}


@pytest.fixture
def table(tmp_path):
    rng = np.random.default_rng(11)
    data = rng.uniform(0, 50, (20, 6))
    path = tmp_path / "tracers.txt"
    np.savetxt(path, data)
    return path, data


def test_read_table_from_path(table, cosmo):
    path, data = table
    for source in (path, str(path)):
        cat = io.read_table(source, name="cat", cosmo=cosmo)
        assert isinstance(cat, Catalogue)
        assert cat.name == "cat"
        np.testing.assert_allclose(cat.data.to_numpy(), data)
        assert list(cat.data.columns) == list(range(6))


def test_read_table_kwargs(tmp_path, cosmo):
    path = tmp_path / "t.csv"
    path.write_text("id,x,y,z\n0,1.0,2.0,3.0\n1,4.0,5.0,6.0\n")
    cat = io.read_table(
        path,
        name="csv",
        cosmo=cosmo,
        sep=",",
        skiprows=1,
        usecols=[1, 2, 3],
        names=["x", "y", "z"],
    )
    assert list(cat.data.columns) == ["x", "y", "z"]
    np.testing.assert_allclose(cat.data["z"], [3.0, 6.0])


def test_read_table_from_dataframe_is_copied(cosmo):
    df = pd.DataFrame({"x": [1.0, 2.0], "y": [3.0, 4.0], "z": [5.0, 6.0]})
    cat = io.read_table(df, name="df", cosmo=cosmo)
    pd.testing.assert_frame_equal(cat.data, df)
    df.loc[0, "x"] = 99.0
    assert cat.data.loc[0, "x"] == 1.0


@pytest.mark.parametrize(
    "kwargs, match",
    [
        ({"path_or_buffer": 3, "name": "a"}, "path_or_buffer"),
        ({"path_or_buffer": "f", "name": 1}, "name"),
    ],
)
def test_read_table_type_errors(kwargs, match, cosmo):
    with pytest.raises(TypeError, match=match):
        io.read_table(cosmo=cosmo, **kwargs)


def test_read_table_cosmo_type_error():
    with pytest.raises(TypeError, match="cosmo"):
        io.read_table(pd.DataFrame(), name="a", cosmo={"H0": 70})


# =============================================================================
# PRIVATE HELPERS
# =============================================================================


def test_converters(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert io._path_converter("rel.txt") == tmp_path.resolve() / "rel.txt"
    assert io._path_converter("~").is_absolute()
    assert io._optional_columns(None) is None
    assert io._optional_columns([1, 2, 3]) == (1, 2, 3)
    assert io._dict_converter(None) == {}
    assert io._dict_converter([("a", 1)]) == {"a": 1}


@pytest.mark.parametrize(
    "value, expected",
    [
        (None, True),
        (True, True),
        (1, True),
        (1.5, True),
        ("s", True),
        ([1], False),
        (np.arange(2), False),
        ({"a": 1}, False),
    ],
)
def test_is_json_scalar(value, expected):
    assert io._is_json_scalar(value) is expected


def test_as_ragged():
    rows = io._as_ragged([[1, 2, 3], [], np.array([4])])
    assert [r.tolist() for r in rows] == [[1, 2, 3], [], [4]]
    assert all(r.dtype == rows[0].dtype for r in rows)
    assert rows[0].dtype.kind == "i"

    rows = io._as_ragged((np.zeros((2, 3)), np.ones((5, 3))))
    assert [r.shape for r in rows] == [(2, 3), (5, 3)]

    # only empty rows: int64
    rows = io._as_ragged([[], []])
    assert all(r.dtype == np.int64 for r in rows)


@pytest.mark.parametrize(
    "value",
    [
        np.arange(3),  # not a list/tuple
        [np.array(["a", "b"])],  # not numeric
        [np.zeros((2, 3)), np.zeros((2, 2))],  # inconsistent trailing axes
        [1, 2],  # 0-d rows
    ],
)
def test_as_ragged_rejects(value):
    assert io._as_ragged(value) is None


def test_object_to_manifest_rejects_foreign_class():
    @attrs.define
    class Foreign:
        a: int = 1

    with pytest.raises(TypeError, match="not a voidfindertk attrs class"):
        io._object_to_manifest(Foreign(), "p", {}, "foreign")
    with pytest.raises(TypeError, match="not a voidfindertk attrs class"):
        io._object_to_manifest(pathlib.Path("."), "p", {}, "path")


def test_object_to_manifest_rejects_unsupported_field():
    radius = Radius(radius=np.ones(3))
    field = attrs.fields(Radius)[0].name
    object.__setattr__(radius, field, {"a": 1})
    with pytest.raises(TypeError, match="cannot be saved"):
        io._object_to_manifest(radius, "p", {}, "radius")


def test_object_manifest_roundtrip_scalars_and_arrays():
    arrays = {}
    radius = Radius(radius=np.array([1.0, 2.0, 3.0]))
    meta = io._property_to_manifest("radius", radius, arrays)
    assert meta["module"].startswith("voidfindertk.")
    assert meta["class"] == "Radius"
    assert meta["arrays"] == {"radius": "property_radius_radius"}
    np.testing.assert_array_equal(arrays["property_radius_radius"], [1, 2, 3])
    back = io._property_from_manifest(meta, arrays)
    assert isinstance(back, Radius)
    np.testing.assert_array_equal(back.radius, radius.radius)


def test_object_from_manifest_errors():
    arrays = {}
    meta = {
        "module": "voidfindertk.io",
        "class": "read_table",
        "arrays": {},
        "scalars": {},
    }
    with pytest.raises(TypeError, match="not a voidfindertk attrs class"):
        io._object_from_manifest(meta, arrays)

    meta["class"] = "RawSource"  # attrs class, but not a property
    with pytest.raises(TypeError, match="not a void property class"):
        io._property_from_manifest(meta, arrays)

    meta["module"] = "json"
    with pytest.raises(ValueError, match="Refusing to import"):
        io._object_from_manifest(meta, arrays)
