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

"""Voronoi representation of voids in 2D space."""


# =============================================================================
# IMPORTS
# =============================================================================
import warnings
from collections.abc import Iterable

import attrs
from scipy.spatial import Voronoi, ConvexHull
import pyvista as pv
import numpy as np
from types import SimpleNamespace
from scipy.spatial.distance import cdist

from . import plot_voronoi
from .....utils import format_outputs, accabc


# =============================================================================
# Voronoi representation
# =============================================================================
@attrs.define(auto_attribs=True, slots=False)
class VoidVoronoiRepresentation:
    _box:object = attrs.field()
    _counts:object = attrs.field()
    _tracers:list = attrs.field()
    _centers:np.ndarray = attrs.field()

    plot: plot_voronoi.VoronoiPlotter = attrs.field(
        init=False,
        default=attrs.Factory(plot_voronoi.VoronoiPlotter, takes_self=True),
    )

    @property
    def box(self):
        return self._box
    @property
    def counts(self):
        return self._counts
    @property
    def tracers(self):
        return self._tracers
    @property
    def centers(self):
        return self._centers


    def __attrs_post_init__(self):
        if len(self._tracers)==0:
            warnings.warn(
                "There are no void tracers! Voronoi methods wont work without\
                    void tracers!")
        if len(self._tracers)>0:
            min_n_trac = np.min(list(map(len, self._tracers)))
            if min_n_trac == 0:
                warnings.warn(
                "There are no void tracers! Voronoi methods wont work without\
                    void tracers!")

    def __repr__(self):
        return format_outputs.repr(self_class=self)
    
    def flag(self, index):
        tracers=[]
        centers=[]
        for idx in index:
            tracers.append(self._tracers[idx])
            centers.append(self._centers[idx])
        return _flag_builder(tracers, self._box, centers)
    
    def filter_voids(self, z_range):
        """Filters voids that are within a z_range"""
        min_box = self._box.min_
        max_box = self._box.max_
        index = self._filter_voids(
            max_region=[max_box, max_box, z_range[1]],
            min_region=[min_box, min_box, z_range[0]]
            )
        return index
    
    def _filter_voids(self, min_region, max_region):
        filter_out = _filter_tracers(
            xyz=self._centers,
            mins=min_region,
            maxs=max_region
        )
        return filter_out.index
    

    def index_manager(self, void_index:Iterable, z_range:list):
        """
        Filter void indices according to a redshift range and an index \
        selection rule.

        This method returns the indices of voids within the specified `z_range`,
        optionally filtered according to the values provided in `void_index`.

        The filtering behavior is:

        - If `void_index` is None, all void indices within `z_range` are
        returned.
        - If `void_index` contains only positive integers, only those indices
        that are both in `void_index` and within `z_range` are returned.
        - If `void_index` contains any negative integers, these values are
        treated as exclusions and all indices within `z_range` except the
        corresponding positive indices are returned. If both positive and
        negative values are present, only the negative values are considered.

        Parameters
        ----------
        void_index : Iterable of int or None
            Iterable specifying which void indices to include or exclude.

            * If positive integers are provided, they represent indices to
            select.
            * If negative integers are provided, their absolute values
            represent
            indices to exclude.
            * If both positive and negative integers are present, only the
            negative integers are used for exclusion.
            * If None, all indices within `z_range` are returned.

        z_range : list of float
            Redshift interval used to filter voids before applying index
            selection. The list should contain two values defining the lower
            and upper bounds of the redshift range.

        Returns
        -------
        numpy.ndarray or list of int
            Indices of voids satisfying the redshift and index selection
            criteria.

        Raises
        ------
        ValueError
            If `void_index` is provided but is not an iterable.

        Notes
        -----
        The initial set of candidate indices is obtained from
        ``self.filter_voids(z_range=z_range)``. The selection rules described
        above are applied afterward to produce the final set of indices.
        """

        # index_ contains indexes of voids within z_range
        index_ = self.filter_voids(z_range=z_range)

        if void_index is None:
            # If void_index not provided return the whole index_ values.
            return index_
        elif isinstance(void_index, Iterable):
            # But if void_index provided as iterable then look if there are
            # any negative values.
            # If a mix of negative and positive values, then positive will
            # be ignored
            void_index_ = list(filter(lambda x: x < 0, void_index))

            if len(void_index_) > 0:
                # If there are effectively negative values, then we will
                # remove this values from the set of indexes.
                index = (-1)*np.array(void_index_)
                filtered_indexes = index_[~np.isin(index_, index)]
                return list(filtered_indexes)
            else:
                # If indexes are positive, then filter the indexes that are
                # within the z_range
                index = np.array(void_index)
                filtered_indexes = index_[np.isin(index_, index)]
                return filtered_indexes
        else:
            raise ValueError("Wrong void_index value!")



    def build_void_box(self, index, n_neighbors):

        """Builds box of tracers around a particular void of index."""
        if self._counts.xyz[index].shape[0] < len(self._tracers[index]):
            warnings.warn(
                f"The following voids require increase max_rad of counts to be\
                    represented {index}"
            )
        else:
            void_box = _build_void_box(
            counts=self._counts,
            void_idx=index,
            n_neighbors=n_neighbors,
            n_tracers=len(self._tracers[index]),
            centers=self._centers,
            )
            # void_box = _build_void_box(
            # counts=self._counts,
            # void_idx=index,
            # n_neighbors=n_neighbors,
            # tracers_xyz=self._box.xyz_[self._tracers[index]],
            # centers=self._centers,
            # tracers_idx=self._tracers[index]
            # )
        return void_box
    
    def single_intersection_with_plane(
            self, n_neighbors, index, z_plane:float):


        void_box = self.build_void_box(index=index, n_neighbors=n_neighbors)

        min_ = np.floor(np.min(void_box.box_void_xyz))
        max_ = np.ceil(np.max(void_box.box_void_xyz))


        vertices_2d = intersection_with_plane(
            void_box_xyz=void_box.box_void_xyz,
            void_box_bounds=(min_, max_, min_, max_, min_, max_),
            z_plane=z_plane,
            void_tracers_indexes=void_box.void_tracers_index
            )

            
        return vertices_2d




    def single_shadow_voronoi(self, n_neighbors, index):

        void_box = self.build_void_box(index=index, n_neighbors=n_neighbors)

        vertices_2d = shadow_voronoi_projection(
                void_box_xyz=void_box.box_void_xyz,
                void_tracer_indexes=void_box.void_tracers_index
                )
        return vertices_2d











# =============================================================================
# INTERFACE
# =============================================================================

def interface(box, counts, tracers, centers):
    return VoidVoronoiRepresentation(
        box=box,
        counts=counts,
        tracers=tracers,
        centers=centers
    )

# =============================================================================
# PIPELINES
# =============================================================================

def intersection_with_plane(void_box_xyz, void_box_bounds, z_plane, void_tracers_indexes):
    """Pipeline for calculating the intersection of Voronoi cells with a plane
    at a given z-coordinate.
    """
    vertices = _get_3d_voronoi_vertices(
        points=void_box_xyz, void_tracers_indexes=void_tracers_indexes)

    meshes = _convex_hull_3d_pyvista_mesh(vertices)

    section_2d = _mesh_slice(meshes=meshes, bounds=void_box_bounds, z_plane=z_plane)

    ordered = [_order_polygon(pts) for pts in section_2d]

    return ordered


def shadow_voronoi_projection(void_box_xyz, void_tracer_indexes):
    """Calculates the convex hull of a set of 3D vertices projected onto the\
    XY plane.

    Parameters
    ----------
    void_box : ndarray, shape (N, 3)
        Array of shape (N, 3) containing the coordinates of the points. This
        is a set of (x,y,z) tracers positions of points among withc the void
        tracers are contained.
    void_tracer_indexes : list or ndarray
        List or array of shape (M,) containing the indexes of the void tracers
        in the `points` array. Each index corresponds to a position in `points`
        that identifies a void tracer.

    Returns
    -------
    Boundary : ndarray, shape (L, 2)
        An array of shape (L, 2) containing the coordinates of the vertices
        that form the convex hull boundary of the projected Voronoi vertices
        for the void tracers. The vertices are ordered along the boundary of
        the convex hull.
    """
    # 1. Get 3D Voronoi vertices
    vertices = _get_3d_voronoi_vertices(
        points=void_box_xyz, void_tracers_indexes=void_tracer_indexes)

    # 2. stack ALL vertices
    all_vertices = np.vstack(
        [v for v in vertices if v is not None]
    )

    # 3. project to plane (normal = z)
    pts2d = all_vertices[:, :2]

    # 4. single convex hull
    hull = ConvexHull(pts2d)

    boundary = pts2d[hull.vertices]

    return boundary


# =============================================================================
# METHODS
# =============================================================================

def _order_polygon(points2d):
    """
    Order 2D polygon vertices by polar angle around their centroid.

    This function takes an unordered set of 2D points assumed to form
    a convex polygon and returns them ordered along the polygon boundary.
    The ordering is obtained by computing the polar angle of each point
    relative to the centroid and sorting by that angle.

    Parameters
    ----------
    points2d : ndarray of shape (N, 2)
        Array containing the 2D coordinates of the polygon vertices.
        Each row corresponds to one point as [x, y].

    Returns
    -------
    ordered_points : ndarray of shape (N, 2)
        Array of vertices ordered by increasing polar angle around the
        centroid (typically counterclockwise ordering).
    """
    c = points2d.mean(axis=0)
    angles = np.arctan2(points2d[:,1]-c[1],
                        points2d[:,0]-c[0])
    return points2d[np.argsort(angles)]


def _filter_tracers(xyz, mins, maxs):
    # Here mins = [minx, miny, minz] ; maxs = [maxx, maxy, maxz]
    mins = np.array(mins)
    maxs = np.array(maxs)
    boolean_mask = np.all((xyz >= mins) & (xyz <= maxs), axis=1)

    filtered = xyz[boolean_mask]
    index = np.where(boolean_mask)[0]
    return SimpleNamespace(
        xyz=filtered,
        index=index
    )


def _flag_builder(tracers_index, box, centers):

    threshold_lenght = 0.5*box.size

    flag = []

    for tracer, center in zip(tracers_index, centers):
        xyz = box.xyz_[tracer] - center
        dist = np.max(np.linalg.norm(xyz, axis=1))
        # dist = np.max(cdist(xyz, xyz))
        flag.append(~(dist < threshold_lenght))
    return np.array(flag)


def _build_void_box(counts, void_idx, n_neighbors, n_tracers, centers):

    # n_tracers here are the tracers that are within the void
    # n_neighbors are the additional neighbors that you want to include

    # Get the tracers clustered postions
    # First n_tracers closests tracers are the tracers within void.

    # Build void box as the n_neighbors plus the tracers within void

    void_box_idx = np.argsort(
        counts.dist[void_idx])[:(n_tracers + n_neighbors)]
    void_box = counts.xyz[void_idx][void_box_idx] + centers[void_idx]

    # void_tracers_idx are indexes regarding to void_box_idx, you know they
    # will be the first n_tracers
    return format_outputs.Namespace(
        box_void_xyz=void_box,
        void_tracers_index=np.arange(0, n_tracers, 1),
    )



# def _build_void_box(counts, void_idx, n_neighbors, tracers_xyz, centers, tracers_idx):

#     # n_tracers here are the tracers that are within the void
#     # n_neighbors are the additional neighbors that you want to include

#     # Get the tracers clustered postions
#     # First n_tracers closests tracers are the tracers within void.

#     # Build void box as the n_neighbors plus the tracers within void
#     dist = counts.dist[void_idx]

#     max_rad = np.max(np.linalg.norm(tracers_xyz - centers[void_idx], axis=1))

#     idx = np.where(dist < 1.5*max_rad)[0]

#     void_box = counts.xyz[void_idx][idx] + centers[void_idx]

#     # void_box_idx = np.argsort(
#     #     counts.dist[void_idx])[:(n_tracers + n_neighbors)]
#     # void_box = counts.xyz[void_idx][void_box_idx] + centers[void_idx]

#     # void_tracers_idx are indexes regarding to void_box_idx, you know they
#     # will be the first n_tracers
#     if (len(void_box) < len(tracers_idx)):
#         import ipdb; ipdb.set_trace()

#     return format_outputs.Namespace(
#         box_void_xyz=void_box,
#         void_tracers_index=tracers_idx,
#     )




def _get_3d_voronoi_vertices(points, void_tracers_indexes):

    """
    Computes voronoi vertices for the voronoi cells associated to the void\
    tracers.

    Parameters
    ----------
    points : ndarray
        Array of shape (N, 3) containing the coordinates of the points. This
        is a set of (x,y,z) tracers positions of points among withc the void
        tracers are contained.

    void_tracers_indexes : list or ndarray
        List or array of shape (M,) containing the indexes of the void tracers
        in the `points` array. Each index corresponds to a position in `points`
        that identifies a void tracer.

    Returns
    -------
    vertices : list of ndarrays or None
        A list of length M, where each element is either an ndarray of shape
        (K, 3) containing the coordinates of the Voronoi vertices for the
        corresponding void tracer, or None if the Voronoi cell is unbounded.
    """

    # 1. Compute the Voronoi diagram for the given points, which includes the
    # void tracers.
    vor = Voronoi(points)
    # 2. We calculate the vertices for void tracers only.
    vertices = []
    for region_index in vor.point_region[void_tracers_indexes]:

        region = vor.regions[region_index]

    
        # Remove vertices at infinity (indicated by -1) and empty regions
        if -1 in region or len(region) == 0:
            vertices.append(None)
        else:
            vertices.append(vor.vertices[region])

    
    return vertices



def _convex_hull_3d_pyvista_mesh(vertices:list):

    """Calculates the convex hull of a set of 3D vertices and returns a list\
    of PyVista PolyData meshes.

    Parameters
    ----------
    vertices : list of ndarrays or None
        A list of length M, where each element is either an ndarray of shape
        (K, 3) containing the coordinates of the Voronoi vertices for the
        corresponding void tracer, or None if the Voronoi cell is unbounded.

    Returns
    -------
    cells : list of pyvista.PolyData
        A list of PyVista PolyData meshes, where each mesh corresponds to the
        convex hull of the Voronoi vertices for a void tracer. Unbounded cells
        (where vertices is None) are skipped and not included in the output
        list.
    """

    cells = []
    for vertex in vertices:

        if vertex is None:
            continue

        else:
            hull = ConvexHull(vertex)

            faces = []
            for tri in hull.simplices:
                faces.append([3, tri[0], tri[1], tri[2]])

            faces_flat = np.hstack(faces)

            # Build mesh on pyvista
            mesh = pv.PolyData(vertex, faces_flat)

            cells.append(mesh)

    return cells




def _mesh_slice(meshes:list, bounds:tuple, z_plane:float):

    """Transform pyvista meshes into 2D sections at a given z-plane.

    Parameters
    ----------
    meshes : list of pyvista PolyData
        List of Voronoi cell meshes.
    bounds : tuple
        Bounding box for clipping the meshes (
            xmin, xmax, ymin, ymax, zmin, zmax).
    z_plane : float
        Z-coordinate of the slicing plane.

    Returns
    -------
    list of np.ndarray
        List of 2D point arrays for each Voronoi cell section.
    """

    section_2d_points = []
    for mesh in meshes:
        if mesh is None:
            continue

        mesh = mesh.clip_box(bounds, invert=False)

        if mesh.n_points == 0:
            continue

        section = mesh.slice(
            origin=(0, 0, z_plane),
            normal=(0, 0, 1)
        )
        if section.n_points >= 3:
            section_2d_points.append(section.points[:, :2])

    return section_2d_points

