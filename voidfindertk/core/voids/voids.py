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

import pandas as pd

from . import plot as void_plotter
from .accessors import center_finder
from .accessors import density_profile
from .accessors import radius_finder
from .accessors import s_r_class
from .accessors import velocity_profile
from .accessors import vgcf
from .accessors import vsf
from .accessors.cleaner import cleaners
from .counters import counter_tools, counters
from ..box import Box
from ...utils import (
    Bunch,
    format_outputs,
    validators,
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


def _counts_converter(counts):
    if isinstance(counts, format_outputs.Namespace):
        counts_ = counter_tools.CountsWrapper(counts)
    elif isinstance(counts, counter_tools.CountsWrapper):
        counts_ = counts
    elif isinstance(counts, type(None)):
        counts_ = None
    else:
        raise ValueError("Invalid counts format.")
    return counts_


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
    counts_ = attrs.field(default=None, converter=_counts_converter)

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
        """Calculate mean velocity of void catalog."""
        v_xyz = self.box.v_xyz_
        return [np.mean(v_xyz[idx], axis=0) for idx in self.tracers_in_voids_]

    @property
    def counts(self):
        """Counts with values dist, xyz, and index for each void."""
        return self.counts_.copy()

    # REPR ====================================================================
    def __repr__(self):
        """Representation method."""
        return (
            f"<Voids '{self.method}' "
            f"{self.numbers_of_voids_}V, {len(self.box)}T>"
        )

    # utilities ===============================================================

    def environment_classification(self, percentiles):
        delta = self.extra_.mean_density
        perc_values = np.percentile(delta, percentiles)
        percentile_indices = np.digitize(delta, bins=perc_values)
        values = {
            f"a{idx}": np.where(percentile_indices == idx)[0]
            for idx in np.unique(percentile_indices)
        }
        values["perc_vals"] = perc_values
        return format_outputs.Namespace(**values)


    # def density_class(
    #     self,
    #     bins,
    #     search_range=[2, 3],
    #     density_profile=None,
    #     classify_by="tertiles",
    #     **kwargs,
    # ):
    #     """Perform classification of voids based on differential density \
    #     profiles.

    #     Parametes
    #     ---------
    #         bins : iterable, int
    #             Bins used to calculate the profile
    #         range : iterable of lenght 2.
    #             radial interval used to calculate the profile.
    #         density_profile : object
    #             voidfindertk density profile object.
    #         classify_by : str ; {"tertiles", "percentile"}
    #             Satatistic classification intervals.
    #     Returns
    #     -------
    #         types.SimpleNameSpace:
    #             Output of the aforementioned interval with two values:
    #             -density_class : types.SimplenameSpace kind of output with the
    #             classified values.
    #             -density_profile: Density profile object used to make the
    #             classification.
    #     """
    #     classification_kwargs = format_outputs.kwargs_filter(
    #         kwargs=kwargs, filter_values=["percentile"]
    #     )
    #     vdp_kwargs = format_outputs.kwargs_filter(
    #         kwargs=kwargs,
    #         filter_values=[
    #             "profile_type",
    #             "max_rad",
    #             "min_image_conv",
    #             "radial",
    #             "nn_search_method",
    #         ],
    #     )

    #     if density_profile is None:
    #         density_profile = self.void_density_profile(
    #             counts=self.counts_, **vdp_kwargs
    #         )

    #     rs_class = s_r_class.interface(method=classify_by)
    #     density_class = rs_class(
    #         n_bins=bins,
    #         search_range=search_range,
    #         density_profile=density_profile,
    #         **classification_kwargs,
    #     )

    #     perc_vals = density_class.perc_vals
    #     delattr(density_class, "perc_vals")

    #     return format_outputs.Namespace(
    #         density_class=density_class,
    #         density_profile=density_profile,
    #         percentile_values=perc_vals,
    #     )

    def mean_velocity(self, range=[0, 1]):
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
        filter_ = _filter_selector(kind_=parameter)
        index = filter_(arr=self.extra_[parameter], **kwargs)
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
        extra_params = [
            "radius",
            "volume",
            "mean_density",
            "properties",
            "spheres",
            "voids",
        ]
        parameters["extra_"] = {}
        for param in extra_params:
            if param in self.extra_.keys():
                if isinstance(self.extra_[param], pd.DataFrame):
                    parameters["extra_"].update(
                        {param: self.extra_[param].iloc[index]}
                    )
                else:
                    parameters["extra_"].update(
                        {param: np.array(self.extra_[param])[index]}
                    )
        return self._create_new_instance(parameters=parameters)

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
            radius=self.extra_.radius, boxsize=self.box.size(), bins=bins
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

    def find_radius_and_clean(
        self, cleaner_method="overlap", radius_method="density", **kwargs
    ):
        """
        Find the radius of voids and cleans them using the specified methods.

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
        rad_method = radius_finder.get_radius_searcher(method=radius_method)
        radius = rad_method(
            centers=self.centers_, box=self.box, extra=self.extra_, **kwargs
        )

        # Append to extra:
        edict = dict(self.extra_.to_dict())
        edict["radius"] = radius

        # Now you have to generate another void with extra parameter
        void0 = self.copy(extra_=edict)

        # 2) Pre cleaning, removing voids with flagged as errors.
        idx = np.where(radius > 0)[0]
        voids_ = void0.filter_by_index(index=idx)

        # 3) Overlap cleaning
        if cleaner_method is not None:
            idx_ = voids_._cleaner(
                cleaner_method=cleaner_method,
                center=voids_.centers_,
                radius=voids_.extra_.radius,
                **kwargs,
            )

            voids_ = voids_.filter_by_index(index=idx_)

        return voids_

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

    def void_galaxy_corr(self, profile_type="fixed_scale"):
        """
        Calculate void-galaxy correlation function.

        Parameters
        ----------
        profile_type : {'fixed_scale', 'scaled_radius'}, default='fixed_scale'
            Type of profile to calculate.

        Returns
        -------
        object
            Void-galaxy correlation function results.

        Raises
        ------
        AttributeError
            If counts property is not set.
        """
        if self.counts_ is None:
            raise AttributeError("Set counts property first.")

        return vgcf.interface(
            counts=self.counts_.copy(),
            radius=self.extra_.radius,
            box=self.box,
            profile_type=profile_type,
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

    def void_velocity_profile(
        self, vel_range=[0.8, 1.2]
    ):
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
            radius=self.extra_.radius
        )


    def perform_nn_search(
        self,
        *,
        max_rad,
        search_type="scaled_radius",
        min_image_conv=True,
        radial=True,
        nn_search_method=counters.GrispyBubbleCounter,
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
        nn_search_method : callable, default=counters.GrispyBubbleCounter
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
        counter = nn_search_method(tracers=self.box, centers=self.centers)
        if search_type == "scaled_radius":
            counts = counter.get_counts(
                max_rad=max_rad * self.extra_.radius,
                min_image_conv=min_image_conv,
                radial=radial,
            )
        elif search_type == "fixed_scale":
            counts = counter.get_counts(
                max_rad=max_rad, min_image_conv=min_image_conv, radial=radial
            )
        else:
            raise ValueError(
                "No search_type available option!, available options are: \
                scaled_radius, fixed_scale"
            )
        return _counts_converter(counts=counts)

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
        data.update(kwargs)

        return cls(**data)


    def set_mean_density(self, void_density_profile,
            n_examination_bins=10, rv_range=[2,3]):
        """Set mean density between range property for voids.

        Parameters
        ----------
            range : iterable, len = 2
                Range of values to calculate the profile in r void.
        Returns
        -------
            void0 : voidfindertk.Void
                New void with the mean_density appended at extra_ parameter.
        """

        validators.is_iterable(rv_range)
        validators.isinstance_of(
            value=self.counts_, obj=counter_tools.CountsWrapper
        )
        if not isinstance(
            void_density_profile, density_profile.DensityProfile):
            raise ValueError(
                "variable void_density_profile not instance of DensityProfile"
                )
        
        bins = np.linspace(rv_range[0], rv_range[1], n_examination_bins)

        vdp = void_density_profile
        out = vdp.integrated(bins=bins, rv=True)
        rho = np.array([np.mean(val) for val in out.single])

        edict = dict(self.extra_.to_dict())
        edict["mean_density"] = rho

        # Now you have to generate another void with extra parameter
        void0 = self.copy(extra_=edict)
        return void0


# =============================================================================
# UTILITIES
# =============================================================================


def _filter_selector(kind_):
    if kind_ == "radius":
        return _arr_filter
    if kind_ == "volume":
        return _arr_filter
    if kind_ == "mean_density":
        return _arr_filter
    else:
        raise ValueError("The parameter is not available!")


def _arr_filter(arr, min_, max_):
    index = np.where((arr >= min_) & (arr <= max_))[0]
    return index
