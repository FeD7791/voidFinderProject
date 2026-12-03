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

"""Tests for voidfindertk.core.voids.accessors.void_representation.\
voronoi_representation."""

# =============================================================================
# IMPORTS
# =============================================================================

import itertools
import warnings
from types import SimpleNamespace

import numpy as np

import pytest

import pyvista as pv

from scipy.spatial import ConvexHull

from voidfindertk.core.voids.accessors import void_representation
from voidfindertk.core.voids.accessors.void_representation import (
    voronoi_representation as vr,
)

# =============================================================================
# FIXTURES
# =============================================================================

_BOX_SIZE = 100.0
_VOID_RADIUS = 12.0
_N_COUNTS = 200


def _counts_for(points, centers, n):
    xyz, dist, index = [], [], []
    for c in centers:
        d = np.linalg.norm(points - c, axis=1)
        idx = np.argsort(d)[:n]
        index.append(idx)
        xyz.append(points[idx] - c)
        dist.append(d[idx])
    return SimpleNamespace(xyz=xyz, dist=dist, index=index)


@pytest.fixture(scope="module")
def setup():
    rng = np.random.default_rng(321)
    points = rng.uniform(0.0, _BOX_SIZE, size=(3000, 3))
    centers = np.array(
        [[50.0, 50.0, 50.0], [30.0, 30.0, 70.0], [70.0, 60.0, 20.0]]
    )
    tracers = [
        np.where(np.linalg.norm(points - c, axis=1) < _VOID_RADIUS)[0]
        for c in centers
    ]
    counts = _counts_for(points, centers, _N_COUNTS)
    box = SimpleNamespace(
        xyz_=points,
        size=_BOX_SIZE,
        min_=np.min(np.floor(points)),
        max_=np.max(np.ceil(points)),
    )
    rep = vr.VoidRepresentation(
        box=box, counts=counts, tracers=tracers, centers=centers
    )
    return SimpleNamespace(
        rep=rep, box=box, counts=counts, tracers=tracers, centers=centers
    )


def _cube_vertices(lo=0.0, hi=1.0):
    return np.array(list(itertools.product([lo, hi], repeat=3)), dtype=float)


# =============================================================================
# CLASS
# =============================================================================


def test_interface_and_properties(setup):
    rep = vr.interface(
        box=setup.box,
        counts=setup.counts,
        tracers=setup.tracers,
        centers=setup.centers,
    )
    assert isinstance(rep, vr.VoidRepresentation)
    assert void_representation.interface is vr.interface
    assert rep.box is setup.box
    assert rep.counts is setup.counts
    assert rep.tracers is setup.tracers
    assert rep.centers is setup.centers
    assert repr(rep).startswith("<VoidRepresentation")


def test_no_tracers_warns(setup):
    with pytest.warns(UserWarning, match="no void tracers"):
        vr.VoidRepresentation(
            box=setup.box, counts=setup.counts, tracers=[], centers=[]
        )
    with pytest.warns(UserWarning, match="no void tracers"):
        vr.VoidRepresentation(
            box=setup.box,
            counts=setup.counts,
            tracers=[np.array([1, 2]), np.array([], dtype=int)],
            centers=setup.centers[:2],
        )


def test_no_warning_with_tracers(setup):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        vr.VoidRepresentation(
            box=setup.box,
            counts=setup.counts,
            tracers=setup.tracers,
            centers=setup.centers,
        )


def test_flag(setup):
    flags = setup.rep.flag([0, 2])
    np.testing.assert_array_equal(flags, [False, False])


def test_flag_builder_detects_wrapped_void():
    xyz = np.array([[1.0, 50.0, 50.0], [99.0, 50.0, 50.0], [50.0, 50.0, 50.0]])
    box = SimpleNamespace(xyz_=xyz, size=100.0)
    flags = vr._flag_builder(
        [np.array([0, 1]), np.array([2])],
        box,
        [np.array([0.5, 50.0, 50.0]), np.array([50.0, 50.0, 51.0])],
    )
    np.testing.assert_array_equal(flags, [True, False])


def test_filter_voids(setup):
    np.testing.assert_array_equal(
        setup.rep.filter_voids(z_range=[0, 100]), [0, 1, 2]
    )
    np.testing.assert_array_equal(
        setup.rep.filter_voids(z_range=[40, 80]), [0, 1]
    )
    np.testing.assert_array_equal(
        setup.rep.filter_voids(z_range=[60, 80]), [1]
    )


def test_index_manager(setup):
    rep = setup.rep
    np.testing.assert_array_equal(
        rep.index_manager(void_index=None, z_range=[0, 100]), [0, 1, 2]
    )
    np.testing.assert_array_equal(
        rep.index_manager(void_index=[0, 2], z_range=[40, 80]), [0]
    )
    assert rep.index_manager(void_index=[-1], z_range=[0, 100]) == [0, 2]
    # Mixed positive and negative: only negatives are used
    assert rep.index_manager(void_index=[2, -2], z_range=[0, 100]) == [0, 1]
    with pytest.raises(ValueError, match="Wrong void_index"):
        rep.index_manager(void_index=3, z_range=[0, 100])


def test_build_void_box(setup):
    vb = setup.rep.build_void_box(index=0, n_neighbors=30)
    n_tracers = len(setup.tracers[0])
    assert vb.box_void_xyz.shape == (n_tracers + 30, 3)
    np.testing.assert_array_equal(vb.void_tracers_index, np.arange(n_tracers))
    # The first n_tracers points are exactly the void tracers
    expected = setup.box.xyz_[setup.tracers[0]]
    got = vb.box_void_xyz[:n_tracers]
    assert {tuple(np.round(p, 8)) for p in got} == {
        tuple(np.round(p, 8)) for p in expected
    }


def test_build_void_box_helper():
    counts = SimpleNamespace(
        xyz=[np.array([[3.0, 0, 0], [1.0, 0, 0], [2.0, 0, 0]])],
        dist=[np.array([3.0, 1.0, 2.0])],
    )
    out = vr._build_void_box(
        counts=counts,
        void_idx=0,
        n_neighbors=1,
        n_tracers=1,
        centers=np.array([[10.0, 10.0, 10.0]]),
    )
    np.testing.assert_allclose(
        out.box_void_xyz, [[11.0, 10.0, 10.0], [12.0, 10.0, 10.0]]
    )
    np.testing.assert_array_equal(out.void_tracers_index, [0])


@pytest.mark.xfail(
    reason=(
        "build_void_box warns when counts are too few but then returns an "
        "unbound variable (UnboundLocalError)"
    ),
    strict=True,
)
def test_build_void_box_not_enough_counts(setup):
    counts = _counts_for(setup.box.xyz_, setup.centers, 5)
    rep = vr.VoidRepresentation(
        box=setup.box,
        counts=counts,
        tracers=setup.tracers,
        centers=setup.centers,
    )
    with pytest.warns(UserWarning, match="increase max_rad"):
        assert rep.build_void_box(index=0, n_neighbors=10) is None


def test_single_intersection_with_plane(setup):
    polys = setup.rep.single_intersection_with_plane(
        n_neighbors=150, index=0, z_plane=50.0
    )
    assert len(polys) > 0
    for poly in polys:
        assert poly.ndim == 2
        assert poly.shape[1] == 2
        assert len(poly) >= 3
    # Cells of void tracers cut by the plane surround the void center
    allpts = np.vstack(polys)
    assert allpts[:, 0].min() < 50.0 < allpts[:, 0].max()
    assert allpts[:, 1].min() < 50.0 < allpts[:, 1].max()


def test_single_shadow_voronoi(setup):
    boundary = setup.rep.single_shadow_voronoi(n_neighbors=150, index=1)
    assert boundary.ndim == 2
    assert boundary.shape[1] == 2
    hull = ConvexHull(boundary)
    # The boundary is its own convex hull
    assert len(hull.vertices) == len(boundary)
    # The projected region contains the void center
    cx, cy = setup.centers[1][:2]
    assert boundary[:, 0].min() < cx < boundary[:, 0].max()
    assert boundary[:, 1].min() < cy < boundary[:, 1].max()


# =============================================================================
# HELPERS
# =============================================================================


def test_order_polygon():
    square = np.array([[1.0, 1.0], [-1.0, -1.0], [1.0, -1.0], [-1.0, 1.0]])
    ordered = vr._order_polygon(square)
    np.testing.assert_allclose(
        ordered, [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]]
    )


def test_filter_tracers():
    xyz = np.array([[0.0, 0.0, 0.0], [1.0, 1.0, 1.0], [2.0, 0.5, 3.0]])
    out = vr._filter_tracers(xyz, mins=[0.5, 0.5, 0.5], maxs=[2.0, 2.0, 3.0])
    np.testing.assert_array_equal(out.index, [1, 2])
    np.testing.assert_allclose(out.xyz, xyz[[1, 2]])


def test_get_3d_voronoi_vertices():
    rng = np.random.default_rng(1)
    pts = rng.uniform(-1.0, 1.0, size=(200, 3))
    pts[0] = 0.0  # interior point
    hull_point = int(ConvexHull(pts).vertices[0])
    out = vr._get_3d_voronoi_vertices(
        points=pts, void_tracers_indexes=[0, hull_point]
    )
    assert len(out) == 2
    assert out[0].ndim == 2
    assert out[0].shape[1] == 3
    # The interior point's cell contains the point itself
    lo, hi = out[0].min(axis=0), out[0].max(axis=0)
    assert np.all(lo < 0.0) and np.all(hi > 0.0)
    # Hull points have unbounded cells
    assert out[1] is None


def test_convex_hull_3d_pyvista_mesh():
    cube = _cube_vertices()
    meshes = vr._convex_hull_3d_pyvista_mesh([None, cube, None])
    assert len(meshes) == 1
    mesh = meshes[0]
    assert isinstance(mesh, pv.PolyData)
    assert mesh.n_points == 8
    assert mesh.n_cells == 12
    np.testing.assert_allclose(mesh.bounds, [0, 1, 0, 1, 0, 1])


def test_mesh_slice():
    cube = vr._convex_hull_3d_pyvista_mesh([_cube_vertices()])[0]
    far = vr._convex_hull_3d_pyvista_mesh([_cube_vertices(5.0, 6.0)])[0]
    bounds = (-1.0, 2.0, -1.0, 2.0, -1.0, 2.0)
    out = vr._mesh_slice([None, cube, far], bounds=bounds, z_plane=0.5)
    # Only the unit cube is in bounds and cut by the plane
    assert len(out) == 1
    section = out[0]
    assert section.shape[1] == 2
    assert section[:, 0].min() == pytest.approx(0.0)
    assert section[:, 0].max() == pytest.approx(1.0)
    # Plane that misses the cube
    assert vr._mesh_slice([cube], bounds=bounds, z_plane=1.5) == []


def test_intersection_with_plane_pipeline():
    rng = np.random.default_rng(5)
    pts = rng.uniform(-1.0, 1.0, size=(300, 3))
    pts[0] = 0.0
    polys = vr.intersection_with_plane(
        void_box_xyz=pts,
        void_box_bounds=(-1, 1, -1, 1, -1, 1),
        z_plane=0.0,
        void_tracers_indexes=[0],
    )
    assert len(polys) == 1
    poly = polys[0]
    angles = np.arctan2(
        poly[:, 1] - poly[:, 1].mean(), poly[:, 0] - poly[:, 0].mean()
    )
    assert np.all(np.diff(angles) >= 0)


def test_shadow_voronoi_projection_pipeline():
    rng = np.random.default_rng(6)
    pts = rng.uniform(-1.0, 1.0, size=(300, 3))
    pts[0] = 0.0
    boundary = vr.shadow_voronoi_projection(
        void_box_xyz=pts, void_tracer_indexes=[0]
    )
    verts = vr._get_3d_voronoi_vertices(pts, [0])[0][:, :2]
    hull = ConvexHull(verts)
    np.testing.assert_allclose(boundary, verts[hull.vertices])
