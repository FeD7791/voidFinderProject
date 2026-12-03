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

"""Tests for voidfindertk.avism._postprocessing."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pytest

from voidfindertk.avism import _postprocessing as pp

# =============================================================================
# DATA
# =============================================================================

CATALOGUE = """\
2 0 1 4 4 4 100.0
0 10 2 0 0.25 1.0
7 -25.0 -25.0 -25.0 -24.0 -24.0 -24.0 4188.79 10.0 0.2 0.1 0.9 0 0.0 1.0E+12
9 25.0 25.0 25.0 24.0 24.0 24.0 523.6 5.0 0.3 0.2 0.8 0 0.0 2.0E+11
1 30 1 2 0.05 1.0
3 -20.0 -20.0 -20.0 -20.0 -20.0 -20.0 33.5 2.0 0.1 0.1 0.9 7 10.0 1.0E+10
"""


# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture
def outputs(tmp_path):
    (tmp_path / "voids00001").write_text(CATALOGUE)
    marca0 = np.zeros((4, 4, 4), np.int32)
    marca0[0, 0, 0] = 7
    marca0[3, 3, 3] = 9
    marca1 = np.zeros((8, 8, 8), np.int32)
    with open(tmp_path / "map00001", "wb") as f:
        for marca in (marca0, marca1):
            marca.flatten(order="F").tofile(f)
            np.full(marca.shape, -0.5, np.float32).flatten("F").tofile(f)
            np.zeros(marca.shape, np.float32).flatten("F").tofile(f)
    return tmp_path, marca0


# =============================================================================
# TESTS
# =============================================================================


def test_read_voids_catalogue(outputs):
    path, _ = outputs
    details, levels, voids = pp.read_voids_catalogue(path / "voids00001")
    assert details == {
        "nlev": 2,
        "levmin": 0,
        "levmax": 1,
        "nx": 4,
        "ny": 4,
        "nz": 4,
        "lado0": 100.0,
    }
    assert levels["nvoids"].tolist() == [2, 1]
    assert voids["id"].tolist() == [7, 9, 3]
    assert voids["level"].tolist() == [0, 0, 1]
    assert voids["id_parent"].tolist() == [0, 0, 7]
    assert voids["mass"].iloc[0] == pytest.approx(1e12)
    assert voids["id"].dtype.kind == "i"


def test_read_map(outputs):
    path, marca0 = outputs
    details, _, _ = pp.read_voids_catalogue(path / "voids00001")
    out = pp.read_map(path / "map00001", details, fields=("marca", "delta"))
    assert [m.shape for m in out["marca"]] == [(4, 4, 4), (8, 8, 8)]
    np.testing.assert_array_equal(out["marca"][0], marca0)
    assert (out["delta"][1] == -0.5).all()
    with pytest.raises(ValueError):
        pp.read_map(path / "map00001", details, fields=("foo",))


def test_tracers_in_voids_from_marca(outputs):
    _, marca0 = outputs
    # cell size 25: cell (0,0,0) = [-50,-25), cell (3,3,3) = [25, 50)
    xyz = np.array(
        [
            [-40.0, -40.0, -40.0],  # void 7
            [40.0, 40.0, 40.0],  # void 9
            [0.0, 0.0, 0.0],  # no void
            [-30.0, -49.0, -26.0],  # void 7
            [50.0, 50.0, 50.0],  # clipped to last cell -> void 9
        ]
    )
    out = pp.tracers_in_voids_from_marca(xyz, marca0, [9, 7, 5], 100.0)
    assert [o.tolist() for o in out] == [[1, 4], [0, 3], []]


def test_read_voids_catalogue_values(outputs):
    path, _ = outputs
    _, levels, voids = pp.read_voids_catalogue(path / "voids00001")
    assert list(levels.columns) == [
        "level",
        "ncubes",
        "nvoids",
        "nparents",
        "filling_fraction",
        "mean_density",
    ]
    assert levels["level"].tolist() == [0, 1]
    assert levels["ncubes"].tolist() == [10, 30]
    assert levels["nparents"].tolist() == [0, 2]
    np.testing.assert_allclose(levels["filling_fraction"], [0.25, 0.05])
    assert list(voids.columns) == [*pp.VOID_COLUMNS, "level"]
    np.testing.assert_allclose(voids["radius"], [10.0, 5.0, 2.0])
    np.testing.assert_allclose(voids["x"], [-25.0, 25.0, -20.0])
    np.testing.assert_allclose(voids["radius_parent"], [0.0, 0.0, 10.0])
    assert voids["id_parent"].dtype.kind == "i"
    assert voids["radius"].dtype.kind == "f"


def test_read_voids_catalogue_empty(tmp_path):
    path = tmp_path / "voids00001"
    path.write_text("1 0 0 2 2 2 10.0\n0 8 0 0 0.0 1.0\n")
    details, levels, voids = pp.read_voids_catalogue(path)
    assert details["nlev"] == 1
    assert details["lado0"] == 10.0
    assert len(levels) == 1
    assert len(voids) == 0
    assert list(voids.columns) == [*pp.VOID_COLUMNS, "level"]


@pytest.mark.parametrize(
    "ilev, shape", [(0, (4, 2, 3)), (1, (8, 4, 6)), (3, (32, 16, 24))]
)
def test_level_shape(ilev, shape):
    details = {"nx": 4, "ny": 2, "nz": 3}
    assert pp.level_shape(details, ilev) == shape


def test_read_map_all_fields_fortran_order(tmp_path):
    # anisotropic grid to check the Fortran (x fastest) ordering
    details = {"nlev": 1, "nx": 2, "ny": 3, "nz": 4}
    rng = np.random.default_rng(1)
    marca = rng.integers(0, 5, (2, 3, 4)).astype(np.int32)
    delta = rng.normal(size=(2, 3, 4)).astype(np.float32)
    div = rng.normal(size=(2, 3, 4)).astype(np.float32)
    with open(tmp_path / "map", "wb") as f:
        for arr in (marca, delta, div):
            arr.flatten(order="F").tofile(f)

    out = pp.read_map(tmp_path / "map", details, fields=pp.MAP_FIELDS)
    assert set(out) == set(pp.MAP_FIELDS)
    np.testing.assert_array_equal(out["marca"][0], marca)
    np.testing.assert_array_equal(out["delta"][0], delta)
    np.testing.assert_array_equal(out["divergence"][0], div)
    assert out["marca"][0].dtype == np.int32
    assert out["delta"][0].dtype == np.float32

    # only one field: the other ones are skipped
    only_div = pp.read_map(tmp_path / "map", details, fields=["divergence"])
    assert list(only_div) == ["divergence"]
    np.testing.assert_array_equal(only_div["divergence"][0], div)


def test_read_map_default_marca(outputs):
    path, marca0 = outputs
    details, _, _ = pp.read_voids_catalogue(path / "voids00001")
    out = pp.read_map(path / "map00001", details)
    assert list(out) == ["marca"]
    np.testing.assert_array_equal(out["marca"][0], marca0)
    assert not out["marca"][1].any()


def test_read_map_truncated(tmp_path):
    details = {"nlev": 1, "nx": 2, "ny": 2, "nz": 2}
    np.zeros(8, np.int32).tofile(tmp_path / "map")  # marca only
    with pytest.raises(ValueError, match="truncated map"):
        pp.read_map(tmp_path / "map", details, fields=("delta",))
    with pytest.raises(ValueError, match="truncated map"):
        pp.read_map(tmp_path / "map", {**details, "nx": 4})


def test_tracers_cells():
    xyz = np.array(
        [
            [-50.0, -50.0, -50.0],  # lower corner -> first cell
            [-25.0, 0.0, 24.999],  # cell edges
            [49.999, 49.999, 49.999],  # last cell
            [50.0, 60.0, -70.0],  # outside: clipped
        ]
    )
    cells = pp.tracers_cells(xyz, (4, 4, 4), 100.0)
    assert cells.dtype == np.int64
    np.testing.assert_array_equal(
        cells, [[0, 0, 0], [1, 2, 2], [3, 3, 3], [3, 3, 0]]
    )


def test_tracers_cells_anisotropic_shape():
    xyz = np.array([[10.0, 10.0, 10.0]])
    # cell sizes 50, 25, 12.5
    cells = pp.tracers_cells(xyz, (2, 4, 8), 100.0)
    np.testing.assert_array_equal(cells, [[1, 2, 4]])


def test_tracers_in_voids_from_marca_random():
    rng = np.random.default_rng(42)
    lado0 = 64.0
    marca = rng.integers(0, 4, (8, 8, 8)).astype(np.int32)
    xyz = rng.uniform(-lado0 / 2, lado0 / 2, (500, 3))
    out = pp.tracers_in_voids_from_marca(xyz, marca, [1, 2, 3], lado0)
    cells = np.floor((xyz + lado0 / 2) / 8.0).astype(int)
    owner = marca[cells[:, 0], cells[:, 1], cells[:, 2]]
    for vid, idx in zip([1, 2, 3], out):
        np.testing.assert_array_equal(idx, np.flatnonzero(owner == vid))
    # every tracer of a void belongs to a single void
    assert sum(len(o) for o in out) == np.count_nonzero(owner)
