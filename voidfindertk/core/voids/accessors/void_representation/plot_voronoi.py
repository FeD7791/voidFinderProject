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

"""Voronoi representation plotter."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs
from scipy.spatial import Voronoi, ConvexHull
import pyvista as pv
import numpy as np
from matplotlib.patches import Polygon
import matplotlib.pyplot as plt
from types import SimpleNamespace
from scipy.spatial.distance import cdist

from .....utils import accabc

# =============================================================================
# PLOT
# =============================================================================

@attrs.define
class VoronoiPlotter(accabc.AccessorABC):
    _default_kind = "voronoi"
    _voronoi_representation = attrs.field()


    def shadow_voronoi(
            self, z_range, n_neighbors, void_index=None, ax=None, **plt_kws):


        ax = plt.gca() if ax is None else ax
        
        vr = self._voronoi_representation
        index = vr.index_manager(void_index=void_index, z_range=z_range)

        vertices_2d = []
        for idx in index:
            vertices_2d.append(
                vr.single_shadow_voronoi(n_neighbors=n_neighbors, index=idx)
                )
            
        for vertices, flag in zip(vertices_2d, vr.flag(index=index)):
            plot_wrapper(
                section_2d_points=vertices,
                periodicity_flag=flag,
                box_min=vr._box.min_,
                box_max=vr._box.max_,
                plotter=_single_shadow_plotter,
                ax=ax,
                **plt_kws
                )
            
        ax.set_xlim(vr._box.min_, vr._box.max_)
        ax.set_ylim(vr._box.min_, vr._box.max_)
            
        return ax
    

    def intersection_with_plane(
            self, n_neighbors, z_range:tuple, z_plane:float, void_index=None, ax=None, **plt_kws):
        
        ax = plt.gca() if ax is None else ax
        
        vr = self._voronoi_representation
        index = vr.index_manager(void_index=void_index, z_range=z_range)

        vertices_2d = []
        for idx in index:
            vertices_2d.append(
                vr.single_intersection_with_plane(
                    n_neighbors=n_neighbors, index=idx, z_plane=z_plane)
            )


        for vertices, flag in zip(vertices_2d, vr.flag(index=index)):
            plot_wrapper(
                section_2d_points=vertices,
                periodicity_flag=flag,
                box_min=vr._box.min_,
                box_max=vr._box.max_,
                plotter=_single_voronoi_slice_plotter,
                ax=ax,
                **plt_kws
                )
        
        ax.set_xlim((vr._box.min_, vr._box.max_))
        ax.set_ylim((vr._box.min_, vr._box.max_))
        return ax


    
    def box(self, z_range, ax, **plt_kws):

        ax = plt.gca() if ax is None else ax

        vr = self._voronoi_representation

        min_box = vr._box.min_
        max_box = vr._box.max_


        ax = vr._box.plot.slice(
            axis="z",
            axis_range=(z_range[0], z_range[1]),
            square_range=[min_box, max_box],
            map="shade",
            ax=ax,
            **plt_kws
            )
        
        return ax
    
    def shadow_radius(
            self, z_range, radius, void_index=None, ax=None, **plt_kws):

        ax = plt.gca() if ax is None else ax

        vr = self._voronoi_representation
        index = vr.index_manager(void_index=void_index, z_range=z_range)

        for idx in index:
            _plot_circle(
                center=vr._centers[idx],
                radius=radius[idx],
                ax=ax,
                box_min=vr._box.min_,
                box_max=vr._box.max_,
                **plt_kws)
        
        ax.set_xlim((vr._box.min_, vr._box.max_))
        ax.set_ylim((vr._box.min_, vr._box.max_))
        return ax
    
    def intersection_with_plane_radius(
            self, z_range, radius, z_plane:float, void_index=None, ax=None, **plt_kws):
        ax = plt.gca() if ax is None else ax

        vr = self._voronoi_representation
        index = vr.index_manager(void_index=void_index, z_range=z_range)

        for idx in index:
            
            d = abs(vr._centers[idx][2] - z_plane)

            if d > radius[idx]:
                continue

            r_slice = np.sqrt(max(radius[idx]**2 - d**2, 0))


            _plot_circle(
                center=vr._centers[idx],
                radius=r_slice,
                ax=ax,
                box_min=vr._box.min_,
                box_max=vr._box.max_,
                **plt_kws)
        
        ax.set_xlim((vr._box.min_, vr._box.max_))
        ax.set_ylim((vr._box.min_, vr._box.max_))
        return ax
    
    def centers(self, z_range, ax=None, labels=None, void_index=None, **plt_kws):

        plt_kws.setdefault("marker", "x")

        ax = plt.gca() if ax is None else ax

        vr = self._voronoi_representation
        index = vr.index_manager(void_index=void_index, z_range=z_range)
        centers_xyz = vr._centers

        for idx in index:
            center = centers_xyz[idx]
            _plot_center(
                center_xyz=center,
                index=idx,
                ax=ax,
                label=labels,
                **plt_kws
                )

        ax.set_xlim((vr._box.min_, vr._box.max_))
        ax.set_ylim((vr._box.min_, vr._box.max_))
        return ax


    def tracers(self, z_range, ax=None, void_index=None, **plt_kws):

        ax = plt.gca() if ax is None else ax

        vr = self._voronoi_representation
        index = vr.index_manager(void_index=void_index, z_range=z_range)
        xyz = vr._box.xyz_
        tracers = vr._tracers


        for idx in index:
            ax.scatter(
                xyz[tracers[idx]][:,0], xyz[tracers[idx]][:,1], **plt_kws
                )

        return ax





# =============================================================================
# UTILS
# =============================================================================
def _plot_center(center_xyz, index, ax, label, **plot_kws):
    ax.scatter(center_xyz[0], center_xyz[1], **plot_kws)
    if label==True:
        ax.annotate(
            str(index),
            (center_xyz[0], center_xyz[1]),
            xytext=(5,5),
            textcoords="offset points"
            )
        return ax
    else:
        return ax


def _plot_circle(center, radius, box_min, box_max, ax, **plt_kws):
    plt_kws.setdefault("fill", False)

    centers_ = _void_box_2d_traslation(
        void_box_2d=center[:2], box_min=box_min, box_max=box_max)

    for center in centers_:
        circle = plt.Circle((center[0], center[1]), radius, **plt_kws)
        ax.add_patch(circle)

    return ax




def plot_wrapper(
        section_2d_points,
        periodicity_flag,
        box_min, box_max,
        plotter, # Any of below methods
        ax=None,
        **plt_kws
        ):
    ax = plt.gca() if ax is None else ax

    if periodicity_flag==True:
        if isinstance(section_2d_points, np.ndarray):
            traslations = _void_box_2d_traslation(
                section_2d_points, box_min, box_max)
        elif isinstance(section_2d_points, list):
                traslations = []
                for section in section_2d_points:
                    traslations.append(_void_box_2d_traslation(
                        section, box_min, box_max))
        else:
            raise ValueError("section_2d_points must be a numpy array or a list of numpy arrays.")

        for section in traslations:
            ax = plotter(vertices_2d=section, ax=ax, **plt_kws)
    else:
        ax = plotter(vertices_2d=section_2d_points, ax=ax, **plt_kws)
    return ax


def _void_box_2d_traslation(void_box_2d, box_min, box_max):
    L = box_max - box_min

    translation_vectors = [
        np.array([ L,  0]),
        np.array([-L,  0]),
        np.array([ 0,  L]),
        np.array([ 0, -L]),
        np.array([ L,  L]),
        np.array([-L,  L]),
        np.array([ L, -L]),
        np.array([-L, -L]),
    ]

    translations = [void_box_2d]
    for vec in translation_vectors:
        translations.append(void_box_2d + vec)

    return translations


def _single_voronoi_slice_plotter(*, vertices_2d, ax, **plt_kws):

    """Adds patches to the given matplotlib axis for each Voronoi cell section.
    """

    plt_kws.setdefault("alpha", 0.5)
    plt_kws.setdefault("facecolor", "cyan")
    plt_kws.setdefault("edgecolor", "black")


    for pts2d in vertices_2d:

        poly = Polygon(pts2d, **plt_kws)

        ax.add_patch(poly)

    return ax


def _single_shadow_plotter(*, vertices_2d, ax, **plt_kws):

    plt_kws.setdefault("alpha", 0.5)
    plt_kws.setdefault("facecolor", "cyan")
    plt_kws.setdefault("edgecolor", "cyan")

    ax = plt.gca() if ax is None else ax

    poly = Polygon(vertices_2d, **plt_kws)

    ax.add_patch(poly)
    return ax
