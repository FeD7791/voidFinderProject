#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

"""Test suite for avism._postprocessing."""

import numpy as np

import pytest

from voidfindertk.avism import _postprocessing as pp

CATALOGUE = """\
2 0 1 4 4 4 100.0
0 10 2 0 0.25 1.0
7 -25.0 -25.0 -25.0 -24.0 -24.0 -24.0 4188.79 10.0 0.2 0.1 0.9 0 0.0 1.0E+12
9 25.0 25.0 25.0 24.0 24.0 24.0 523.6 5.0 0.3 0.2 0.8 0 0.0 2.0E+11
1 30 1 2 0.05 1.0
3 -20.0 -20.0 -20.0 -20.0 -20.0 -20.0 33.5 2.0 0.1 0.1 0.9 7 10.0 1.0E+10
"""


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


def test_read_voids_catalogue(outputs):
    path, _ = outputs
    details, levels, voids = pp.read_voids_catalogue(path / "voids00001")
    assert details == {"nlev": 2, "levmin": 0, "levmax": 1, "nx": 4,
                       "ny": 4, "nz": 4, "lado0": 100.0}
    assert levels["nvoids"].tolist() == [2, 1]
    assert voids["id"].tolist() == [7, 9, 3]
    assert voids["level"].tolist() == [0, 0, 1]
    assert voids["id_parent"].tolist() == [0, 0, 7]
    assert voids["mass"].iloc[0] == pytest.approx(1e12)
    assert voids["id"].dtype.kind == "i"


def test_read_map(outputs):
    path, marca0 = outputs
    details, _, _ = pp.read_voids_catalogue(path / "voids00001")
    out = pp.read_map(path / "map00001", details,
                      fields=("marca", "delta"))
    assert [m.shape for m in out["marca"]] == [(4, 4, 4), (8, 8, 8)]
    np.testing.assert_array_equal(out["marca"][0], marca0)
    assert (out["delta"][1] == -0.5).all()
    with pytest.raises(ValueError):
        pp.read_map(path / "map00001", details, fields=("foo",))


def test_tracers_in_voids_from_marca(outputs):
    _, marca0 = outputs
    # cell size 25: cell (0,0,0) = [-50,-25), cell (3,3,3) = [25, 50)
    xyz = np.array([
        [-40.0, -40.0, -40.0],  # void 7
        [40.0, 40.0, 40.0],     # void 9
        [0.0, 0.0, 0.0],        # no void
        [-30.0, -49.0, -26.0],  # void 7
        [50.0, 50.0, 50.0],     # clipped to last cell -> void 9
    ])
    out = pp.tracers_in_voids_from_marca(xyz, marca0, [9, 7, 5], 100.0)
    assert [o.tolist() for o in out] == [[1, 4], [0, 3], []]
