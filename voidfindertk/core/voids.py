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
import pickle

import attrs

import numpy as np

from . import center_finder
from . import density_profile
from . import plot_acc, vsf
from . import radius_finder
from . import velocity_profile
from .box import Box
from ..core import cleaners, vgcf, s_r_class
from ..utils import Bunch, box_to_grid, counters

from voidfindertk.utils import format_outputs


def _centers_converter(centers):
    if isinstance(centers, format_outputs.Namespace):
        centers_ = centers
    else:
        centers_ = np.array(centers)
    return centers_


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

    # plot accessor
    plot: plot_acc.VoidPlotter = attrs.field(
        init=False,
        default=attrs.Factory(plot_acc.VoidPlotter, takes_self=True),
    )

    def __attrs_post_init__(self):
        """Post init method."""
        if len(self.box) <= len(self.tracers_in_voids_):
            raise ValueError(
                "Number of voids can never outnumber number of tracers"
            )

    @property
    def numbers_of_voids_(self):
        """int: Number of voids."""
        return len(self.tracers_in_voids_)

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
        v_xyz = self.box.v_xyz_
        return [np.mean(v_xyz[idx], axis=0) for idx in self.tracers_in_voids_]

    # REPR ====================================================================
    def __repr__(self):
        """Representation method."""
        return (
            f"<Voids '{self.method}' "
            f"{self.numbers_of_voids_}V, {len(self.box)}T>"
        )

    # utilities ===============================================================

    def density_class(
            self,
            bins,
            search_range=[2,3],
            density_profile=None,
            classify_by="tertiles",
            **kwargs
            ):
        """Performs classification of voids based on differential density \
        profiles.

        Parametes
        ---------
            bins : iterable, int
                Bins used to calculate the profile
            range : iterable of lenght 2.
                radial interval used to calculate the profile.
            density_profile : object
                voidfindertk density profile object.
            classify_by : str ; {"tertiles", "percentile"}
                Satatistic classification intervals.
        Returns
        -------
            types.SimpleNameSpace:
                Output of the aforementioned interval with two values:
                -density_class : types.SimplenameSpace kind of output with the
                classified values.
                -density_profile: Density profile object used to make the
                classification.
        """
        classification_kwargs = format_outputs.kwargs_filter(
            kwargs=kwargs,
            filter_values=["percentile"]
            )
        vdp_kwargs = format_outputs.kwargs_filter(
            kwargs=kwargs,
            filter_values=[
            "counts",
            "profile_type",
            "max_rad",
            "min_image_conv",
            "radial",
            "nn_search_method"
            ])



        if density_profile is None:
            density_profile = self.void_density_profile(**vdp_kwargs)

        rs_class = s_r_class.interface(method=classify_by)
        density_class =  rs_class(
            n_bins=bins,
            search_range=search_range,
            density_profile=density_profile,
            **classification_kwargs
            )
        
        return format_outputs.Namespace(
            density_class=density_class,
            density_profile=density_profile
            )


    def mean_velocity(self, range=[0,1], counts=None):
        v_xyz = self.box.v_xyz_
        index = counts.index
        dist = counts.dist
        radius = self.extra_.radius

        range_ = np.array([[range[0]*rv, range[1]*rv] for rv in radius])
        v_mean = [np.mean(v_xyz[idx][np.where((d_>ran[0])&(d_<= ran[1]))[0]], axis=0) for d_,ran, idx in zip(dist, range_, index)]
        return np.array(v_mean)



    def filter_by(self, parameter, **kwargs):
        """Filter for Void Properties.
        Parameters
        ----------
            parameter : str, ['radius','volume']
            Allowed values min_, max_ for filtering.
        Return
        ------
            Voids.
                Void with the remaining elements.
        """
        filter_ = _filter_selector(kind_=parameter)
        index = filter_(arr=self.extra_[parameter], **kwargs)
        return self.filter_by_index(index=index)

    def filter_by_index(self, index):
        """Filters Voids based on Index."""
        index = np.array(index)
        parameters = {
            "method": self.method,
            "box": self.box,
            "tracers_in_voids_": tuple(
                np.array(self.tracers_in_voids_, dtype=object)[index]
            ),
            "centers_": self.centers_[index],
        }
        extra_params = ["radius", "volume"]
        parameters["extra_"] = {}
        for param in extra_params:
            if param in self.extra_.keys():
                parameters["extra_"].update(
                    {param: np.array(self.extra_[param])[index]}
                )
        return self._create_new_instance(parameters=parameters)

    def void_of(self, tracer):
        """
        Returns indices of voids containing a specific tracer particle.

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

    def effective_radius(self, method="density", **kwargs):
        """
        Computes the effective radius of voids using the given method.

        Parameters
        ----------
        method : {'density', 'extra', 'volume'}, default='density'
            The method used to calculate the effective radius.
        **kwargs : keyword arguments
            Additional keyword arguments passed to the method used to calculate
            the effective radius.

        Returns
        -------
        numpy.ndarray
            An array containing the calculated effective radii of the voids.
        """
        rad_method = radius_finder.get_radius_searcher(method=method)
        return rad_method(
            centers=self.centers_, box=self.box, extra=self.extra_, **kwargs
        )

    def void_size_function(self, bins=20):
        # Radius validator
        if "radius" not in self.extra_.keys():
            raise ValueError("Missing radius parameter for this void catalgue")
        return vsf.simple_vsf(
            radius=self.extra_.radius, boxsize=self.box.size(), bins=bins
        )

    def _cleaner(
        self,
        cleaner_method="overlap",
        rad_min_max=[0.0, 100.0],
        **kwargs,
    ):
        """
        Cleans voids based on a cleaner method and given radius.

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
        centers_, radius_ = cleaner(**kwargs)

        # Find the tracers within each void.
        grid = box_to_grid.get_grispy_grid_from_box(box=self.box)
        b_distdist, b_indx = grid.bubble_neighbors(
            centers_, distance_upper_bound=radius_
        )

        # Post cleaning
        idx = np.where(
            (radius_ < rad_min_max[1]) & (radius_ > rad_min_max[0])
        )[0]

        # Build new void
        parameters = {
            "method": self.method,
            "box": self.box,
            "tracers_in_voids_": tuple([b_indx[i] for i in idx]),
            "centers_": centers_[idx],
            "extra_": {"radius": radius_[idx]},
        }
        return self._create_new_instance(parameters=parameters)

    @classmethod
    def _create_new_instance(cls, parameters):
        """
        Creates a new instance of the Voids class with the given parameters.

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
            tracers_in_voids_=parameters["tracers_in_voids_"],
            centers_=parameters["centers_"],
            extra_=parameters["extra_"],
        )

    def find_radius_and_clean(
        self, cleaner_method="overlap", radius_method="density", **kwargs
    ):
        """
        Finds the radius of voids and cleans them using the specified methods.

        This method calculates the effective radius of voids using the
        specified radius method, applies a cleaning process, and returns a new
        instance of the Voids class with cleaned voids.

        Parameters
        ----------
        cleaner_method : str, {'overlap','cbl'}, default='overlap'
            The cleaner method to use.
        radius_method : str, {'density','extra','volume'}
            The method to use for calculating the effective radius. Default is
            "default".
        **kwargs : keyword arguments
            Additional keyword arguments passed to the effective radius and
            cleaner methods.

        Returns
        -------
        Voids
            A new instance of the Voids class with cleaned voids and calculated
            radii.
        """
        # 1) Find radius by method radius_method
        radius = self.effective_radius(method=radius_method, **kwargs)

        # 2) Clean found radius
        # 2.1) Pre cleaning
        idx = np.where(radius > 0)[0]
        radius = radius[idx]
        centers = self.centers_[idx]

        # Set default params
        kwargs.setdefault("box", self.box)
        kwargs.setdefault("extra", self.extra_)
        kwargs["center"] = centers
        kwargs["radius"] = radius

        # 2.2) Use class cleaner method
        new_void = self._cleaner(cleaner_method=cleaner_method, **kwargs)
        return new_void

    def find_centers(
        self,
        n_neighbors=3,
        threshold=0.8,
        n_tracers_threshold=[0, 1000],
        n_jobs=1,
        batch_size=10,
    ):
        """
        Finds and calculates the centers of voids.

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
        }
        return self._create_new_instance(parameters=parameters)

    def void_galaxy_corr(self, counts=None, profile_type="fixed_scale", **counts_kwargs):
        if counts is None:
            counts = self.perform_nn_search(**counts_kwargs)
        return vgcf.interface(counts=counts, radius=self.extra_.radius, box=self.box, profile_type=profile_type)
        

    def to_pickle(self, filename, **kwargs):
        """Saves Void to pickle.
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

    def void_density_profile(self, counts=None, profile_type="fixed_scale", **counts_kwargs):

        if counts is None:
            counts = self.perform_nn_search(**counts_kwargs)

        return density_profile.interface(counts=counts, box=self.box, radius=self.extra_.radius, profile_type=profile_type)

    def void_velocity_profile(self, counts=None, profile_type="fixed_scale", vel_range=[0.8,1.2], **counts_kwargs):

        if counts is None:
            counts = self.perform_nn_search(**counts_kwargs)

        return velocity_profile.interface(
            profile_type=profile_type,
            counts=counts,
            v_xyz=self.box.v_xyz_,
            radius=self.extra_.radius,
            range=vel_range
            )
    
    def perform_nn_search(self, *, max_rad, min_image_conv=True, radial=True, nn_search_method=counters.GrispyBubbleCounter):
        counter = nn_search_method(
                tracers = self.box,
                centers = self.centers
            )
        counts = counter.get_counts(max_rad=max_rad*self.extra_.radius, min_image_conv=min_image_conv, radial=radial)
        return counts



# =============================================================================
# UTILITIES
# =============================================================================


def _filter_selector(kind_):
    if kind_ == "radius":
        return _arr_filter
    if kind_ == "volume":
        return _arr_filter
    else:
        raise ValueError("The parameter is not available!")


def _arr_filter(arr, min_, max_):
    index = np.where((arr >= min_) & (arr <= max_))[0]
    return index
