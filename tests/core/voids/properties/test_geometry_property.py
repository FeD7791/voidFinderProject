#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.
# =============================================================================
# =============================================================================
# DOCS
# =============================================================================

"""Tests for the Geometry property and its mesh functions."""

# =============================================================================
# IMPORTS
# =============================================================================

import itertools

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402

import numpy as np  # noqa: E402

import pytest  # noqa: E402

from scipy.spatial import Voronoi  # noqa: E402

from voidfindertk.core.catalogue import Box  # noqa: E402
from voidfindertk.core.frameworks.strategies.geometry import (  # noqa: E402
    sphere_geometry,
    voronoi_hull,
)
from voidfindertk.core.voids.periodic import VoidsSingle  # noqa: E402
from voidfindertk.core.voids.properties import (  # noqa: E402
    GlobalProperties,
    Tracers,
)
from voidfindertk.core.voids.properties.geometry import (
    Geometry,
    empty_geometry,
)
from voidfindertk.core.voids.properties.geometry import mesh
from voidfindertk.core.voids.properties.geometry import plots as geometry_plots
from voidfindertk.core.voids.properties.geometry.plots import (
    periodic_images,
    slab_sections,
)
from voidfindertk.core.voids.properties.plot import voids_in_slab
from voidfindertk.utils.plot_utils import slab_frame


# =============================================================================
# HELPERS
# =============================================================================


def cube_mesh(side=2.0):
    corners = np.array(
        [[x, y, z] for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)]
    )
    return mesh.convex_hull_mesh(corners * side / 2)


def ellipsoid_mesh(axes=(30.0, 20.0, 12.0), n=4000, seed=0):
    """Hull of points on a rotated ellipsoid surface, and the rotation."""
    rng = np.random.default_rng(seed)
    u = rng.normal(size=(n, 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    return mesh.convex_hull_mesh((u * axes) @ rotation.T), rotation


@pytest.fixture
def geometry():
    """Cube, a void without geometry and a sphere of radius 10."""
    cube = cube_mesh()
    sphere_v, sphere_f = sphere_geometry([10.0])
    empty = empty_geometry(1)
    return Geometry(
        vertices=[cube[0], empty.vertices[0], sphere_v[0]],
        faces=[cube[1], empty.faces[0], sphere_f[0]],
    )


# =============================================================================
# MESH
# =============================================================================


class TestMesh:

    def test_cube_volume_and_axes(self):
        vertices, faces = cube_mesh(side=2.0)
        assert mesh.mesh_volume(vertices, faces) == pytest.approx(8.0)
        lengths, _ = mesh.principal_axes(vertices, faces)
        # uniform cube of side 2: variance 1/3 per axis -> sqrt(5/3)
        np.testing.assert_allclose(lengths, np.sqrt(5 / 3))

    def test_faces_point_outwards(self):
        vertices, faces = cube_mesh()
        normals, offsets = mesh.face_planes(vertices, faces)
        assert np.all(offsets > 0)  # the center is inside every face

    def test_ellipsoid_axes_and_directions(self):
        (vertices, faces), rotation = ellipsoid_mesh()
        lengths, directions = mesh.principal_axes(vertices, faces)
        np.testing.assert_allclose(lengths, [30, 20, 12], rtol=0.02)
        for axis in range(3):
            assert abs(directions[axis] @ rotation[:, axis]) == pytest.approx(
                1, abs=1e-3
            )

    def test_contains(self):
        vertices, faces = cube_mesh(side=2.0)
        inside = mesh.convex_contains(
            vertices, faces, [[0, 0, 0], [0.99, -0.99, 0.5], [1.01, 0, 0]]
        )
        np.testing.assert_array_equal(inside, [True, True, False])

    def test_random_points_are_uniform_inside(self):
        (vertices, faces), _ = ellipsoid_mesh()
        points = mesh.random_points(
            vertices, faces, 20000, np.random.default_rng(1)
        )
        assert mesh.convex_contains(vertices, faces, points).all()
        covariance = np.cov(points.T)
        lengths = np.sqrt(5 * np.sort(np.linalg.eigvalsh(covariance))[::-1])
        exact, _ = mesh.principal_axes(vertices, faces)
        np.testing.assert_allclose(lengths, exact, rtol=0.03)


# =============================================================================
# GEOMETRY
# =============================================================================


class TestGeometry:

    def test_volume_and_effective_radius(self, geometry):
        volume = geometry.volume()
        assert volume[0] == pytest.approx(8.0)
        assert np.isnan(volume[1])
        sphere = 4 / 3 * np.pi * 1000
        assert volume[2] == pytest.approx(0.9704 * sphere, rel=1e-3)
        np.testing.assert_allclose(
            geometry.effective_radius(), np.cbrt(3 * volume / (4 * np.pi))
        )

    def test_axes(self, geometry):
        axes = geometry.axes()
        assert axes.shape == (3, 3)
        assert np.isnan(axes[1]).all()
        np.testing.assert_allclose(axes[2], 10, rtol=0.02)
        assert geometry.axes_directions().shape == (3, 3, 3)

    def test_contains_and_random(self, geometry):
        points = [np.array([[0.5, 0, 0], [2, 0, 0]])] * 3
        inside = geometry.contains(points)
        assert [m.tolist() for m in inside] == [
            [True, False], [False, False], [True, True]
        ]
        samples = geometry.random(50, seed=0)
        assert [s.shape for s in samples] == [(50, 3), (0, 3), (50, 3)]

    def test_filter_and_update_keep_vertices_and_faces_together(
        self, geometry
    ):
        filtered = geometry.filter_by_index(np.array([2, 0]))
        np.testing.assert_allclose(
            filtered.volume(), geometry.volume()[[2, 0]]
        )
        filtered.update(geometry)
        assert len(filtered) == len(filtered.faces) == 5


def test_sphere_geometry_shares_faces_and_skips_nan_radius():
    vertices, faces = sphere_geometry([5.0, np.nan, 7.0], n_points=100)
    assert faces[0] is faces[2]
    assert vertices[1].shape == (0, 3) and faces[1].shape == (0, 3)
    np.testing.assert_allclose(
        np.linalg.norm(vertices[2], axis=1), 7.0, rtol=1e-6
    )


# =============================================================================
# SECTIONS AND PLOTS
# =============================================================================


class TestSlices:

    @pytest.mark.parametrize("height", [0.0, 6.0, 9.0])
    def test_sphere_section_is_a_circle(self, height):
        vertices, faces = sphere_geometry([10.0], n_points=2000)
        section = mesh.mesh_slice(vertices[0], faces[0], height)
        radius = np.linalg.norm(section, axis=1)
        np.testing.assert_allclose(
            radius, np.sqrt(100 - height ** 2), rtol=0.02
        )

    def test_cube_section_and_no_section(self):
        vertices, faces = cube_mesh(side=2.0)
        section = mesh.mesh_slice(vertices, faces, 0.3)
        np.testing.assert_allclose(np.abs(section).max(axis=0), [1, 1])
        assert mesh.mesh_slice(vertices, faces, 1.5).shape == (0, 2)

    def test_voids_in_slab_by_center(self):
        centers = np.array([[0, 0, 99.9], [0, 0, 100], [0, 0, 109.9],
                            [0, 0, 110]])
        np.testing.assert_array_equal(
            voids_in_slab(centers, 100, 110, slab_frame("z")), [1, 2]
        )

    def test_slab_sections_in_box_coordinates(self):
        vertices, faces = sphere_geometry([5.0, 5.0], n_points=500)
        geometry = Geometry(vertices=vertices, faces=faces)
        centers = np.array([[50.0, 60.0, 105.0], [50.0, 60.0, 300.0]])
        (section,) = slab_sections(
            geometry, centers, 100, 110, slab_frame("z")
        )
        np.testing.assert_allclose(section.mean(axis=0), [50, 60], atol=0.1)

    def test_periodic_images(self):
        inside = np.array([[10.0, 10.0], [20.0, 10.0], [15.0, 20.0]])
        assert len(periodic_images(inside, 100.0)) == 1
        corner = np.array([[-5.0, -5.0], [5.0, -5.0], [0.0, 5.0]])
        images = periodic_images(corner, 100.0)
        assert len(images) == 4
        np.testing.assert_allclose(images[-1][0], [95.0, 95.0])

    def test_plot_slice(self):
        vertices, faces = sphere_geometry([5.0, 5.0, 5.0], n_points=200)
        geometry = Geometry(vertices=vertices, faces=faces)
        centers = np.array(
            [[50.0, 50.0, 105.0], [2.0, 50.0, 104.0], [50.0, 50.0, 20.0]]
        )
        fig, ax = plt.subplots()
        out = geometry_plots.slice(
            geometry, centers, 100, 110, ax=ax, box_size=100.0
        )
        assert out is ax
        assert len(ax.patches) == 3  # one void + one wrapped twice
        assert ax.patches[0].get_alpha() == 0.2 and ax.patches[0].get_fill()
        assert ax.get_xlim() == (0, 100.0)
        plt.close(fig)

    def test_slab_sections_along_x(self):
        vertices, faces = sphere_geometry([5.0], n_points=500)
        geometry = Geometry(vertices=vertices, faces=faces)
        centers = np.array([[105.0, 20.0, 60.0]])
        (section,) = slab_sections(
            geometry, centers, 100, 110, slab_frame("x")
        )
        # plot axes for "x": (y, z)
        np.testing.assert_allclose(section.mean(axis=0), [20, 60], atol=0.1)

    def test_plot_slice_oblique_direction_is_not_periodic(self):
        vertices, faces = sphere_geometry([5.0], n_points=500)
        geometry = Geometry(vertices=vertices, faces=faces)
        n = np.array([0.0, 1.0, 1.0]) / np.sqrt(2)
        centers = np.array([[50.0, 0.0, 0.0]]) + 105.0 * n
        fig, ax = plt.subplots()
        geometry_plots.slice(
            geometry, centers, 100, 110, ax=ax, direction=(0, 1, 1),
            box_size=100.0,
        )
        (patch,) = ax.patches  # no periodic copies
        corners = patch.get_xy()[:-1]
        # the center, in the axes (u, w) = ((0, -1, 1) / sqrt(2), x)
        np.testing.assert_allclose(corners.mean(axis=0), [0, 50], atol=0.5)
        # the mesh is inscribed in the sphere: the section is a bit smaller
        radius = np.linalg.norm(corners - [0, 50], axis=1)
        assert np.all((radius > 4.5) & (radius <= 5.0 + 1e-9))
        plt.close(fig)


# =============================================================================
# VORONOI HULL STRATEGY
# =============================================================================


def _voids_with_member_tracers(seed=5, size=40.0, n_tracers=2000):
    """Uniform box; each void's tracers are those within 6 of its center
    (one void sits at a corner, one has no tracers)."""
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, size, (n_tracers, 3))
    centers = np.array([[20.0, 20.0, 20.0], [1.0, 39.0, 0.5], [10, 10, 10]])
    members = []
    for c in centers[:2]:
        d = xyz - c
        d -= size * np.round(d / size)
        members.append(np.flatnonzero(np.linalg.norm(d, axis=1) < 6))
    members.append(np.empty(0, dtype=np.int64))
    box = Box(
        size=size, x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2],
        vx=None, vy=None, vz=None, mass=None,
    )
    props = GlobalProperties()
    props.tracers = Tracers(tracers=members)
    voids = VoidsSingle(
        method="t", box=box, centers_=centers, properties_=props
    )
    return voids, xyz, members


def _full_periodic_hull(xyz, size, center, members):
    """Reference: hull of the member cells of the tessellation of the box
    with its 26 periodic images (every cell exact)."""
    shifts = np.array(list(itertools.product((-size, 0, size), repeat=3)))
    tessellation = Voronoi(np.vstack([xyz + s for s in shifts]))
    offset = np.flatnonzero((shifts == 0).all(axis=1))[0] * len(xyz)
    cells = [
        tessellation.vertices[
            tessellation.regions[tessellation.point_region[offset + k]]
        ]
        for k in members
    ]
    points = np.vstack(cells) - center
    points -= size * np.round(points / size)
    return mesh.convex_hull_mesh(points)


class TestVoronoiHull:

    def test_matches_the_full_periodic_tessellation(self):
        voids, xyz, members = _voids_with_member_tracers()
        with pytest.warns(UserWarning, match="1 of 3 voids"):
            geometry = voronoi_hull(voids, batches=2)
        for i in (0, 1):  # void 1 crosses three edges of the box
            reference = _full_periodic_hull(
                xyz, 40.0, voids.centers_[i], members[i]
            )
            assert geometry.volume()[i] == pytest.approx(
                mesh.mesh_volume(*reference), rel=1e-6
            )
        assert np.isnan(geometry.volume()[2])  # no tracers: no geometry

    def test_too_small_margin_leaves_voids_without_geometry(self):
        voids, _, _ = _voids_with_member_tracers()
        with pytest.warns(UserWarning, match="3 of 3 voids"):
            geometry = voronoi_hull(voids, buffer_separations=0.05)
        assert all(v.shape == (0, 3) for v in geometry.vertices)
        assert all(f.shape == (0, 3) for f in geometry.faces)
