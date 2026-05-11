#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================
"""Void Class."""

# =============================================================================
# IMPORTS
# =============================================================================
from collections.abc import Iterable
import pickle
import warnings

import attrs

import numpy as np

import pandas as pd

from . import plot as void_plotter
from .accessors import center_finder
from .accessors import density_profile
from .accessors import radius_finder
from .accessors import correlation_function
from .accessors import velocity_profile
from .accessors import vsf
from .accessors.cleaner import cleaners
from .accessors import environment_analyzer, void_stacking, void_velocity, void_representation
from .counters import counter_tools, counters
from ..box import Box
from ...utils import (
    Bunch,
    format_outputs,
    validators,
    coordinates
)


# =============================================================================
# CONVERTERS
# =============================================================================


def _centers_converter(centers):
    if isinstance(centers, format_outputs.Namespace):
        centers_ = centers
    else:
        centers_ = np.array(centers)
    return centers_




# =============================================================================
# VOID CLASS
# =============================================================================


@attrs.define(frozen=True, repr=False)
class Voids:
    """
    A class to represent and manage voids in a system of particles.

    This class provides methods to analyze voids and the particles within them,
    including retrieving the method used to find the voids, accessing the box
    properties, and finding specific voids associated with tracer particles.

    Parameters
    ----------
    method : str
        The name of the method used to find the voids.
    box : Box
        The Box object containing properties of the box.
    tracers_in_voids : tuple of numpy.ndarray
        A tuple of arrays, where each array contains the IDs of particles
        inside a void.
    centers : array-like
        Coordinates of the centers of the voids.
    extra : dict
        Additional results and information of the run.

    """

    # came from finde and data
    method: str = attrs.field(converter=str)
    box: Box = attrs.field()

    # if end with "_" is calculated
    tracers_in_voids_: tuple = attrs.field(converter=tuple)
    centers_: np.ndarray = attrs.field(converter=_centers_converter)
    extra_: Bunch = attrs.field(converter=lambda e: Bunch("extra", e))
    counts_ = attrs.field(default=None)

    # plot accessor
    plot: void_plotter.VoidPlotter = attrs.field(
        init=False,
        default=attrs.Factory(void_plotter.VoidPlotter, takes_self=True),
    )

    def __attrs_post_init__(self):
        """Post init method."""
        if len(self.box) <= len(self.tracers_in_voids_):
            raise ValueError(
                "Number of voids can never outnumber number of tracers"
            )



    @property
    def e_(self):
        """dict: Holds extra results and information of the run."""
        return self.extra_

    @property
    def tracers(self):
        """Returns the tracers that belong to a void."""
        return self.tracers_in_voids_

    @property
    def centers(self):
        """Returns the center/s of void/s."""
        return self.centers_

    @property
    def void_mean_velocity(self):
        """Calculate mean velocity of void catalog."""
        v_xyz = self.box.v_xyz_
        return [np.mean(v_xyz[idx], axis=0) for idx in self.tracers_in_voids_]

    @property
    def counts(self):
        """Counts with values dist, xyz, and index for each void."""
        return self.counts_.copy()
    

    def __len__(self):
        """int: Number of voids."""
        return len(self.centers_)

    # REPR ====================================================================
    def __repr__(self):
        """Representation method."""
        return (
            f"<Voids '{self.method}' "
            f"{len(self)}V, {len(self.box)}T>"
        )


    # utilities ===============================================================

    def mean_velocity(self, range=[0.8, 1.2]):
        """
        Calculate mean velocity of tracers within a specified radial range.

        Parameters
        ----------
        range : list, default=[0, 1]
            Radial range as fractions of void radius.

        Returns
        -------
        numpy.ndarray
            Array of mean velocity vectors for each void.
        """
        v_xyz = self.box.v_xyz_
        index = self.counts_.index
        dist = self.counts_.dist
        radius = self.extra_.radius

        range_ = np.array([[range[0] * rv, range[1] * rv] for rv in radius])
        v_mean = [
            np.mean(
                v_xyz[idx][np.where((d_ > ran[0]) & (d_ <= ran[1]))[0]], axis=0
            )
            for d_, ran, idx in zip(dist, range_, index)
        ]
        return np.array(v_mean)

    def filter_by(self, parameter, **kwargs):
        """Filter for Void Properties.

        Parameters
        ----------
            parameter : str, ['radius','volume', 'mean_density']
            Allowed values min_, max_ for filtering.
        Return
        ------
            index : numpy.ndarray
                Index values of the objects used in the classification.
        """
        index = _arr_filter(arr=self.extra_[parameter], **kwargs)
        return index

    def filter_by_index(self, index):
        """Filter Voids based on Index."""
        index = np.array(index)

        parameters = {
            "method": self.method,
            "box": self.box,
            "tracers_in_voids_": tuple(
                np.array(self.tracers_in_voids_, dtype=object)[index]
            ),
            "centers_": self.centers_[index],
            "counts_": (
                self.counts_.filter_by_index(index=index)
                if self.counts_ is not None
                else None
            ),
        }
        extra = dict(self.extra_.to_dict())
        popkeys = []
        for key, value in extra.items():
            # Keep only iterables
            if isinstance(value, pd.DataFrame):
                # Reseting index since when doing prop.index could give
                # indexes outs of range.
                extra[key] = (value.iloc[index]).reset_index(drop=True)
            elif isinstance(value, pd.Series):
                extra[key] = value.to_numpy()[index]
            elif isinstance(value, list):
                extra[key] = [value[idx] for idx in index]
            elif isinstance(value, np.ndarray):
                extra[key] = np.array(value)[index]
            else:
                popkeys.append(key)


        if len(popkeys) > 0:
            for key in popkeys:
                extra.pop(key)


        parameters["extra_"] = extra

        return self.copy(**parameters)


    def void_of(self, tracer):
        """
        Return indices of voids containing a specific tracer particle.

        Parameters
        ----------
        tracer : int
            ID of the tracer particle to search for in voids.

        Returns
        -------
        numpy.ndarray
            Array of indices of voids containing the tracer particle.

        """
        voids_w_tracer = []
        for idx, void in enumerate(self.tracers_in_voids_):
            if tracer in void:
                voids_w_tracer.append(idx)
        return np.array(voids_w_tracer)

    def radius_analysis(self, delta, n_neighbors, n_cells=64):
        """
        Triggers radius analysis based on spherical density mapping.

        Parameters
        ----------
            delta : float
                Density contrast threshold.
            n_neighbors : int
                Number of neighbors for density estimation.
            n_cells : int, default=64
                Number of cells for spatial partitioning.
        Returns
        -------
        eradius: voidfindertk.voids.accesors.radius_finder._EffectiveRadius
        errors : list of float
        List of errors associated with each void, posble values are:
        0 : No error
        1 : Local overdensity, maybe related to two near underdensities.
        2 : Densitie map over the threshold density minima. Probably not a void
        3 : Densitie map under the threshold density minima. Increase the
        number of nearest neighbors used to perform the search.
        radius : list of float
        List of effective radii for each void.
        tracers : tuple of numpy.ndarray
        Tuple where each element is an array containing the IDs of the tracers
        within the corresponding void.
        densities : list of float
        List of densities for each void.
        """
        eradius = radius_finder.spherical_density_mapping(
            centers=self.centers_,
            box=self.box,
            delta=delta,
            n_neighbors=n_neighbors,
            n_cells=n_cells,
        )
        return eradius

    def void_size_function(self, bins=20, shot_noise_radius=False, **kwargs):
        """
        Calculate void size function.

        Parameters
        ----------
        bins : int, default=20
            Number of bins for the size function.
        shot_noise_radius : bool, default=False
            If True, calculate shot noise radius.
        **kwargs : dict
            Additional arguments for shot noise calculation.

        Returns
        -------
        types.SimpleNamespace
            Namespace with radius and void size function data.

        Raises
        ------
        ValueError
            If radius parameter is missing from extra data.
        """
        if "radius" not in self.extra_.keys():
            raise ValueError("Missing radius parameter for this void catalgue")
        rad, v_size_f = vsf.simple_vsf(
            radius=self.extra_.radius, boxsize=self.box.size, bins=bins
        )

        if shot_noise_radius and isinstance(shot_noise_radius, bool):
            out = vsf.find_shot_noise_radius(
                vsf=v_size_f, radius=rad, **kwargs
            )
        else:
            out = format_outputs.Namespace(radius=rad, vsf=v_size_f)
        return out

    vsf = void_size_function

    def _cleaner(
        self,
        cleaner_method="overlap",
        **kwargs,
    ):
        """
        Clean voids based on a cleaner method and given radius.

        This method uses the specified cleaner method to clean the voids and
        applies a filtering process based on the given radius.

        Parameters
        ----------
        cleaner_method : {'overlap', 'cbl'}, default='overlap'
            The method used to clean the voids.
        rad_min_max : list, optional
            A list containing the minimum and maximum radius for filtering
            voids. Default is [0.0, 100.0].
        **kwargs : keyword arguments
            Additional keyword arguments passed to the cleaner method.

        Returns
        -------
        Voids
            A new instance of the Voids class with cleaned voids.
        """
        cleaner = cleaners.get_cleaner(cleaner_method=cleaner_method)
        index = cleaner(**kwargs)
        return index
    
    def clean(self, cleaner_method, **cleaner_kwargs):
        cleaner_kwargs.setdefault("center", self.centers_)
        cleaner_kwargs.setdefault("radius", self.extra_.radius)
        cleaner_kwargs.setdefault("boxsize", self.box.size)
        index = self._cleaner(cleaner_method=cleaner_method, **cleaner_kwargs)
        return self.filter_by_index(index=index)



    @classmethod
    def _create_new_instance(cls, parameters):
        """
        Create a new instance of the Voids class with the given parameters.

        Parameters
        ----------
        parameters : dict
            A dictionary containing the parameters to initialize the new Voids
            object.

        Returns
        -------
        Voids
            A new instance of the Voids class initialized with the given
            parameters.
        """
        return cls(
            method=parameters["method"],
            box=parameters["box"],
            counts_=parameters["counts_"],
            tracers_in_voids_=parameters["tracers_in_voids_"],
            centers_=parameters["centers_"],
            extra_=parameters["extra_"],
        )

    def find_radius(self, radius_method="density", **kwargs):
        """
        Find the radius of voids using the specified methods.

        This method calculates the effective radius of voids using the
        specified radius method, applies a cleaning process, and returns a new
        instance of the Voids class with cleaned voids.

        Parameters
        ----------
        radius_method : str, {'density','extra','volume'}
            The method to use for calculating the effective radius. Default is
            "default".
        **kwargs : keyword arguments
            Additional keyword arguments passed to the effective radius and
            cleaner methods.

        Returns
        -------
        Voids
            A new instance of the Voids class with calculated radii.
        """
        # 1) Find radius by method radius_method
        rad_method = radius_finder.get_radius_searcher(method=radius_method)
        radius = rad_method(
            centers=self.centers_, box=self.box, extra=self.extra_, **kwargs
        )

        # Append to extra:
        edict = dict(self.extra_.to_dict())
        edict["radius"] = radius

        return self.copy(extra_=edict)

    def find_centers(
        self,
        n_neighbors=3,
        threshold=0.8,
        n_tracers_threshold=[0, 1000],
        n_jobs=1,
        batch_size=10,
    ):
        """
        Find and calculates the centers of voids.

        This method computes the centers of the voids based on a set of tracers
        that are inside voids.

        Parameters
        ----------
        n_neighbors : int
            Number of nearest neighbors to consider for local density
            estimation.

        threshold : float
            Fraction of box size used to determine periodic boundary handling.
            Tracers beyond `threshold * box_size` are shifted.

        n_tracers_threshold : list, array
            Couple of values to pre-filter voids, where n_tracers_threshold[0],
            n_tracers_threshold[0] are the lowest , max tracers values within
            a void.

        n_jobs : int
            Number of parallel jobs to use for computation.

        batch_size : int
            Number of voids to process in each parallel batch.
            Voids are grouped by similar tracer count for efficiency.

        Returns
        -------
        Voids
            A new instance of the Voids class with the new centers, the
            tracers inside each void are the same.
        """
        # Get number of tracers in each void
        n_tracers = np.array(list(map(len, self.tracers_in_voids_)))

        # Filter centers by number of tracers
        idx = np.where(
            (n_tracers > n_tracers_threshold[0])
            & (n_tracers < n_tracers_threshold[1])
        )[0]

        # Briefly map tracers to numpy array to perform filter
        _tracers = tuple([self.tracers_in_voids_[i] for i in idx])

        new_centers = center_finder.center_calculator(
            box=self.box,
            tracers_in_voids=_tracers,
            n_neighbors=n_neighbors,
            threshold=threshold,
            n_jobs=n_jobs,
            batch_size=batch_size,
        )
        # Build new void
        parameters = {
            "method": self.method,
            "box": self.box,
            "tracers_in_voids_": _tracers,
            "centers_": new_centers,
            "extra_": {},
            "counts_":self.counts_
        }
        return self._create_new_instance(parameters=parameters)
    
    def vgccf(self):
        return correlation_function.interface(
            counts=self.counts_.copy(),
            box=self.box,
            void_radius=self.extra_.radius
            )


    def to_pickle(self, filename, **kwargs):
        """Save Void to pickle.

        Parameters
        ----------
            filename: pathlike object, str.
                Directory where the object is saved.
        Notes
        -----
            filename = path/to/dir/void.pkl
        """
        with open(filename, "wb") as f:
            pickle.dump(self, f, **kwargs)

    def void_density_profile(self):
        """
        Calculate void density profile.

        Parameters
        ----------
        profile_type : {'fixed_scale', 'scaled_radius'}, default='fixed_scale'
            Type of density profile to calculate.

        Returns
        -------
        object
            Density profile results.

        Raises
        ------
        AttributeError
            If counts property is not set.
        """
        if self.counts_ is None:
            raise AttributeError("Set counts property first.")

        return density_profile.interface(
            counts=self.counts_.copy(),
            box=self.box,
            radius=self.extra_.radius,

        )
    vdp = void_density_profile

    def void_velocity_profile(
        self, vel_range=[0.8, 1.2]):
        """
        Calculate void density profile.

        Parameters
        ----------
        profile_type : {'fixed_scale', 'scaled_radius'}, default='fixed_scale'
            Type of density profile to calculate.

        Returns
        -------
        object
            Density profile results.

        Raises
        ------
        AttributeError
            If counts property is not set.
        """
        if self.counts_ is None:
            raise AttributeError("Set counts property first.")
        
        return velocity_profile.interface(
            counts=self.counts_.copy(),
            box=self.box,
            range=vel_range,
            radius=self.extra_.radius,
        )
    vvp = void_velocity_profile


    def perform_nn_search(
        self,
        *,
        search_type="scaled_radius",
        min_image_conv=True,
        filter_unique=True,
        nn_search_method="grispy_bubble",
        **search_method_kwargs
    ):
        """
        Perform nearest neighbor search around void centers.

        Parameters
        ----------
        max_rad : float
            Maximum search radius.
        search_type : {'scaled_radius', 'fixed_scale'}, default='scaled_radius'
            Type of search to perform.
        min_image_conv : bool, default=True
            Whether to use minimum image convention.
        radial : bool, default=True
            Whether to perform radial search.
        nn_search_method : callable, default='grispy_bubble'
            Methods: {"grispy_bubble", "grispy_shell", "kdtree_point_bubble",\
            "kdtree_tree_bubble"}
            Method for nearest neighbor search.
        to_pickle : bool or str, default=True
            If True, save counts to pickle. If string, use as filename.

        Returns
        -------
        object
            Counts results from nearest neighbor search.

        Raises
        ------
        ValueError
            If search_type is not recognized.
        """

        # VALIDATORS AND WARNINGS

        validators.string_options_validator(
            str_value=search_type, str_options=["fixed_scale", "scaled_radius"]
        )
        validators.string_options_validator(
            str_value=nn_search_method,
            str_options=[
            "grispy_bubble",
            "grispy_shell",
            "kdtree_point_bubble",
            "kdtree_tree_bubble",
            ]
        )
        search_method_kwargs.setdefault("r_min",2)
        search_method_kwargs.setdefault("r_max",3)
        search_method_kwargs.setdefault("max_rad",3)

        validators.isinstance_of(
            value=search_method_kwargs["max_rad"], obj=(int, float))
        validators.isinstance_of(
            value=search_method_kwargs["r_min"], obj=(int, float))
        validators.isinstance_of(
            value=search_method_kwargs["r_max"], obj=(int, float))
        
        if search_type=="scaled_radius":
            search_method_kwargs[
                "max_rad"
                ] = search_method_kwargs["max_rad"] * self.extra_.radius
            search_method_kwargs[
                "r_min"
                ] = search_method_kwargs["r_min"]*self.extra_.radius
            search_method_kwargs[
                "r_max"] = search_method_kwargs["r_max"]*self.extra_.radius


        if nn_search_method=="grispy_shell":
            search_method_kwargs.pop("max_rad")
        else:
            search_method_kwargs.pop("r_min")
            search_method_kwargs.pop("r_max")


        # This warning is important cause kdtree_tree_bubble does not work with
        # r values (max_rad) that are not float.
        # if (
        #     search_type=="scaled_radius") and (
        #         nn_search_method=="kdtree_tree_bubble"):
        #     raise ValueError(
        #         "'kdtree_tree_bubble' not available with search_type: \
        #         'scaled radius' use 'kdtree_point_bubble' or 'grispy_bubble'\
        #         instead")

        # if (search_type == "scaled_radius"
        #     ) and (
        #         self.box.size/4. <= search_method_kwargs[
        #             "max_rad"]*np.max(self.extra_.radius)):
        #     warnings.warn(
        #     f"WARNING: max_rad value too high for search_type 'scaled_radius'\
        #     computing search for radius bigger/eq than {self.box.size/4}"
        #     )

        # --------------------------------------------------------------------

        nn_search_method_ = counters.select_counter(
            name=nn_search_method)
        counter = nn_search_method_(
            tracers=self.box, centers=self.centers)
        


        counts = counter.get_counts(
                min_image_conv=min_image_conv,
                radial=True, # Always compute void centric xyz coordinates
                filter_unique=filter_unique,
                **search_method_kwargs
            )
        print(f"Saved output in counts_ attribute")
        return self.copy(counts_=counts)

    def to_dict(self):
        """Transform the class Void to a dictionary.

        Returns
        -------
            dict
        """
        return attrs.asdict(self, filter=lambda a, _: a.init, recurse=False)

    def copy(self, **kwargs):
        """Perform a deep copy of the class Voids.

        Parameters
        ----------
        **kwargs : dict
            Keyword arguments to update the Box parameters.

        Retruns
        -------
            Box object with a copy of Box Parameters.
        """
        cls = type(self)

        data = self.to_dict()



        # If there is any parameters that are not in main Void attributes, then
        # they will be added to extra.
        _extra = {}
        _pop_keys = []
        for key, value in kwargs.items():
            if key not in [f.name for f in attrs.fields(type(self))]:
                _extra[key] = value
                _pop_keys.append(key)
        

        # In case there are parameters to be added to extra, we update extra
        if len(_extra.keys()) > 0:
            for key in _pop_keys:
                kwargs.pop(key)
            extra_ = dict(data["extra_"].to_dict())
            extra_.update(_extra)
            data.pop("extra_")
            data["extra_"] = extra_

        # Update remaining parameters
        data.update(kwargs)

        return cls(**data)

    def grid(
            self,
            void_radius_bins,
            mean_density_bins,
            mean_dens_void_radius_range=[2,3],
            mean_dens_n_examination_bins=10,
            vdp_profile_type="integrated"
            ):

        grid =  environment_analyzer.grid_interface(
            void_radius_bins=void_radius_bins,
            mean_density_bins=mean_density_bins,
            vdp=self.vdp(),
            void_radius=self.extra_.radius,
            mean_dens_void_radius_range=mean_dens_void_radius_range,
            mean_dens_n_examination_bins=mean_dens_n_examination_bins,
            profile_type=vdp_profile_type
        )
        print("Grid registered to extra under name: 'grid' ")
        return self.copy(grid=grid)

    def voids_velocity(self, void_radius_range=[0.8, 1.2]):
        """Computes Velocities in all frames.

        Parameters
        ----------
        void_radius_range : list, default=[0.8, 1.2]
            Radial range as fractions of void radius for velocity calculation.
        """
        velocity =  void_velocity.VoidVelocity(
            box=self.box,
            counts=self.counts_,
            radius=np.array(self.extra_.radius)
        )
        vel = velocity.pipeline(void_radius_range=void_radius_range)

        print("Velocities registered to extra under name: 'velocity' ")
        return self.copy(velocity=vel)

    
    def void_representation(self):
        return void_representation.voronoi_representation.VoidVoronoiRepresentation(
            box=self.box,
            counts=self.counts_,
            tracers=self.tracers,
            centers=self.centers
        )




# =============================================================================
# UTILITIES
# =============================================================================



def _arr_filter(arr, min_, max_):
    index = np.where((arr >= min_) & (arr <= max_))[0]
    return index
