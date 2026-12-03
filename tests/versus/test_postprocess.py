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

"""Tests for voidfindertk.versus._postprocess."""

# =============================================================================
# IMPORTS
# =============================================================================

import json
import shutil
import textwrap

import numpy as np

import pandas as pd

import pytest

from voidfindertk.environments import Apptainer, FileImages
from voidfindertk.versus import _postprocess as postprocess

# =============================================================================
# HELPERS
# =============================================================================

needs_versus_image = pytest.mark.skipif(
    shutil.which("apptainer") is None
    or not FileImages.versus_001.filepath.is_file(),
    reason="Apptainer or the VERSUS image not available",
)

# Paints the VERSUS density mesh (box mode, NGP) inside the image
MESH_SCRIPT = textwrap.dedent("""
    import json
    import pathlib
    import sys

    import numpy as np

    from VERSUS.meshbuilder import DensityMesh

    workdir = pathlib.Path(sys.argv[1])
    params = json.loads((workdir / "params.json").read_text())
    positions = np.load(workdir / "positions.npy")
    for cellsize in params["cellsizes"]:
        mesh = DensityMesh(
            data_positions=positions,
            boxsize=[params["boxsize"]] * 3,
            boxcenter=[params["boxsize"] / 2] * 3,
            threads=1,
        )
        mesh.create_mesh(cellsize=cellsize)
        np.save(workdir / f"delta_{cellsize}.npy", np.asarray(mesh.delta))
    """)

# =============================================================================
# TESTS
# =============================================================================


def test_read_voids(tmp_path):
    data = np.array(
        [
            [3.0, 10.0, 20.0, 30.0, 5.5],
            [7.0, 1.0, 2.0, 3.0, 12.0],
        ]
    )
    np.save(tmp_path / "voids.npy", data)
    props = postprocess.read_voids(tmp_path / "voids.npy")
    assert isinstance(props, pd.DataFrame)
    assert list(props.columns) == ["id", "x", "y", "z", "radius"]
    assert props["id"].dtype == np.int64
    assert props["id"].tolist() == [3, 7]
    np.testing.assert_array_equal(
        props[["x", "y", "z"]].to_numpy(), data[:, 1:4]
    )
    np.testing.assert_array_equal(props["radius"], [5.5, 12.0])


@pytest.mark.parametrize("shape", [(0,), (0, 5)])
def test_read_voids_empty(tmp_path, shape):
    np.save(tmp_path / "voids.npy", np.empty(shape))
    props = postprocess.read_voids(tmp_path / "voids.npy")
    assert len(props) == 0
    assert list(props.columns) == ["id", "x", "y", "z", "radius"]


def test_read_voids_single_row(tmp_path):
    # a single void saved as a flat array is still one row
    np.save(tmp_path / "voids.npy", np.array([1.0, 2.0, 3.0, 4.0, 5.0]))
    props = postprocess.read_voids(tmp_path / "voids.npy")
    assert len(props) == 1
    assert props["id"].iloc[0] == 1
    assert props["radius"].iloc[0] == 5.0


def test_tracers_cells_ngp_centres():
    # 4 cells of size 1: cell i is centred at i, so [i - 0.5, i + 0.5)
    xyz = np.array(
        [
            [0.0, 1.0, 2.0],
            [0.49, 0.5, 0.51],
            [3.49, 3.5, 3.99],  # 3.5 and above wrap to cell 0
            [1.5, 2.5, 3.0],
        ]
    )
    cells = postprocess.tracers_cells(xyz, (4, 4, 4), 4.0, 0.0)
    assert cells.dtype == np.int64
    np.testing.assert_array_equal(
        cells, [[0, 1, 2], [0, 1, 1], [3, 0, 0], [2, 3, 3]]
    )


def test_tracers_cells_origin_and_anisotropic_shape():
    xyz = np.array([[100.0, 100.0, 100.0], [110.0, 104.0, 101.0]])
    # cell sizes 10, 5, 2.5 in a box [100, 120)
    cells = postprocess.tracers_cells(xyz, (2, 4, 8), 20.0, 100.0)
    np.testing.assert_array_equal(cells, [[0, 0, 0], [1, 1, 0]])


def test_tracers_cells_in_range():
    rng = np.random.default_rng(7)
    xyz = rng.uniform(0, 50, (1000, 3))
    cells = postprocess.tracers_cells(xyz, (6, 6, 6), 50.0, 0.0)
    assert cells.shape == (1000, 3)
    assert (cells >= 0).all() and (cells < 6).all()


def test_tracers_cells_float32_rounding():
    # VERSUS paints in float32: a position just below the cell edge in
    # float64 rounds up to the edge in float32 and goes to the next cell.
    edge = 0.5
    x64 = np.nextafter(edge, 0.0)
    assert np.float32(x64) == np.float32(edge)
    cells = postprocess.tracers_cells([[x64, 0.0, 0.0]], (4, 4, 4), 4.0, 0.0)
    np.testing.assert_array_equal(cells, [[1, 0, 0]])


def test_tracers_in_voids():
    # 4^3 mesh in a box of 4: cell i centred at i (NGP), periodic
    membership = np.zeros((4, 4, 4), dtype=np.int64)
    membership[1, 1, 1] = 7
    membership[0, 0, 0] = 3
    xyz = np.array(
        [
            [1.2, 0.9, 1.4],  # cell (1, 1, 1)
            [3.7, 3.9, 0.2],  # cell (0, 0, 0) through periodicity
            [2.0, 2.0, 2.0],  # no void
            [0.1, 0.4, 0.3],  # cell (0, 0, 0)
        ]
    )
    tracers = postprocess.tracers_in_voids(
        xyz, membership, [7, 3, 9], boxsize=4.0, origin=0.0
    )
    assert isinstance(tracers, tuple)
    np.testing.assert_array_equal(tracers[0], [0])
    np.testing.assert_array_equal(tracers[1], [1, 3])
    assert len(tracers[2]) == 0


def test_tracers_in_voids_random_membership():
    rng = np.random.default_rng(11)
    membership = rng.integers(0, 4, (5, 5, 5))
    xyz = rng.uniform(0, 10, (400, 3))
    out = postprocess.tracers_in_voids(xyz, membership, [3, 1, 2], 10.0, 0.0)
    cells = np.floor(xyz / 2.0 + 0.5).astype(int) % 5
    labels = membership[cells[:, 0], cells[:, 1], cells[:, 2]]
    for vid, idx in zip([3, 1, 2], out):
        np.testing.assert_array_equal(idx, np.flatnonzero(labels == vid))


@needs_versus_image
@pytest.mark.parametrize("cellsize", [4.0, 3.3])
def test_tracers_cells_match_versus_mesh(tmp_path, cellsize):
    """The toolkit NGP mapping reproduces the mesh painted by VERSUS."""
    boxsize = 100.0
    rng = np.random.default_rng(0)
    xyz = rng.uniform(0, boxsize, (3000, 3))
    # tracers on the box borders: at 0 and just below L
    below = np.nextafter(boxsize, 0.0)
    xyz = np.r_[
        xyz,
        [
            [0.0, 0.0, 0.0],
            [below, below, below],
            [boxsize - 1e-4, 0.0, boxsize - 1e-6],
            [0.0, boxsize - 1e-3, 50.0],
        ],
    ]
    np.save(tmp_path / "positions.npy", xyz)
    (tmp_path / "params.json").write_text(
        json.dumps({"boxsize": boxsize, "cellsizes": [cellsize]})
    )
    script = tmp_path / "paint_mesh.py"
    script.write_text(MESH_SCRIPT)

    env = Apptainer(image=FileImages.versus_001)
    env.python(exe=str(script), args=[str(tmp_path)], working_dir=tmp_path)

    delta = np.load(tmp_path / f"delta_{cellsize}.npy")
    # box mode: boxsize // cellsize cells, rounded down to an even number
    nmesh = int(boxsize // cellsize // 2 * 2)
    assert delta.shape == (nmesh,) * 3
    counts = np.rint((delta + 1) * len(xyz) / delta.size).astype(np.int64)
    assert counts.sum() == len(xyz)

    cells = postprocess.tracers_cells(xyz, delta.shape, boxsize, 0.0)
    ours = np.zeros(delta.shape, dtype=np.int64)
    np.add.at(ours, tuple(cells.T), 1)
    np.testing.assert_array_equal(ours, counts)
