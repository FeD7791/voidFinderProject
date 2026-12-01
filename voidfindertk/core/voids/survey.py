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

"""Survey (non-periodic) void catalogues.

LEGACY: this module keeps, unchanged, the old ``Voids`` class (the void
container before ``VoidsSingle``/``VoidsEnsemble``), its survey subclass
``SurveyVoids`` and the survey tools it uses (line of sight, void-galaxy
correlation function and its multipoles). It is kept as the reference to
rebuild the survey voids on top of ``VoidsABC``; the void finders still build
these classes until they are migrated.
"""

# =============================================================================
# IMPORTS
# =============================================================================

from collections.abc import Iterable
import pickle
import warnings

import attrs

import matplotlib.pyplot as plt

import numpy as np

import pandas as pd

import scipy
from scipy.integrate import quad
from scipy.interpolate import RegularGridInterpolator

import seaborn as sns

from .accessors import correlation_function
from .accessors import density_profile
from .accessors import environment_analyzer, void_representation, void_velocity
from .accessors import radius_finder
from .accessors import velocity_profile
from .accessors import vsf
from .accessors.cleaner import cleaners
from .counters import counters
from .counters.counter_tools import min_image_convention
from .properties import GlobalProperties
from ...utils import (
    Bunch,
    accabc,
    format_outputs,
    plot_utils,
    validators,
)


# =============================================================================
# CORRFUNC
# =============================================================================

@attrs.define
class CorrFuncPlotter:
    
    _corrfunc = attrs.field()
    
    def _multipole_plotter(self, multipole, ax, **plt_kws):
        ax = plt.gca() if ax is None else ax
        sns.lineplot(x=self._corrfunc.s, y=multipole, ax=ax, **plt_kws)
        return ax
    
    def monopole(self, ax=None, **kwargs):
        return self._multipole_plotter(
            multipole=self._corrfunc._monopole, ax=ax, **kwargs
        )
        
    def dipole(self, ax=None, **kwargs):
        return self._multipole_plotter(
            multipole=self._corrfunc._dipole, ax=ax, **kwargs
        )
    
    def quadrupole(self, ax=None, **kwargs):
        return self._multipole_plotter(
            multipole=self._corrfunc._quadrupole, ax=ax, **kwargs
        )


@attrs.define
class SurveyCorrFunc:
    
    _s:np.ndarray = attrs.field()
    _monopole:np.ndarray = attrs.field()
    _dipole:np.ndarray = attrs.field()
    _quadrupole:np.ndarray = attrs.field()
    
    plot:CorrFuncPlotter = attrs.field(
        init=False,
        default=attrs.Factory(CorrFuncPlotter, takes_self=True)
    )
    
    @property
    def s(self):
        return self._s
    @property
    def monopole(self):
        return self._monopole
    @property
    def dipole(self):
        return self._dipole
    @property
    def quadrupole(self):
        return self._quadrupole
    

# =============================================================================
# LOS Handlers
# =============================================================================



@attrs.define
class LosHandler:
    _disp_vector:np.ndarray = attrs.define()
    _voids_centers:np.ndarray = attrs.define()
    _counts_xyz:list = attrs.define()


    @property
    def disp_vector(self):
        return self._disp_vector
    @property
    def voids_centers(self):
        return self._voids_centers
    @property
    def counts_xyz(self):
        return self._counts_xyz

    @property
    def los_void_center(self):
        """Returns void centre positions as LOS"""
        old_center_positions = self.voids_centers - self.disp_vector
        
        los=(
            old_center_positions / np.linalg.norm(
                old_center_positions, axis=1
                    )[:, None]
        )
        return los

    
    @property
    def midpoint(self):
        """Returns midpoint LOS between tracer and void centre."""

        void_centers = self.voids_centers - self.disp_vector
        
        los_ = []
        for center, xyz in zip(void_centers, self._counts_xyz):
            los = center + 0.5 * xyz
            los_.append(los / np.linalg.norm(los, axis=1)[:, None])

        return los_
    
    def los(self, kind):
        validators.string_options_validator(
            str_value=kind,
            str_options=["midpoint", "void_centers"]
            )

        if kind=="midpoint":
            return self.midpoint
        
        if kind=="void_centers":
            return self.los_void_center






# =============================================================================
# METHODS
# =============================================================================


def vgcf_interface(
        dd_mu:list,
        dd_s:list,
        dr_mu:list,
        dr_s:list,
        mu_bins:np.ndarray,
        s_bins:np.ndarray,
        n_data:int,
        n_ran:int
        ):
    
    dd_counts = get_counts(
        mu=dd_mu, s=dd_s, mu_bins=mu_bins, s_bins=s_bins
        )
    
    dr_counts = get_counts(
        mu=dr_mu, s=dr_s, mu_bins=mu_bins, s_bins=s_bins
    )
    
    s_mu_map = mu_s_correlation_func(
        dd_counts,
        dr_counts,
        n_data=n_data,
        n_ran=n_ran
        )

    mu_mids = (mu_bins[1:] + mu_bins[:-1]) / 2

    s_mids = (s_bins[1:] + s_bins[:-1]) / 2

    
    multipoles = {}
    multipoles["s"] = s_mids
    for i , name in enumerate(["monopole", "dipole", "quadrupole"]):
        multipole, _ = _xi_s_multipoles(
            xi=s_mu_map.T, mu=mu_mids, s=s_mids, n=i
            )
        multipoles[name] = multipole
    
    return SurveyCorrFunc(**multipoles)








def _xi_s_multipoles(xi, mu, s, n):

    xi_interp = RegularGridInterpolator(
        (mu, s),
        xi,
        method="cubic",
        bounds_error=False,
        fill_value=None,
    )

    pol =  scipy.special.legendre(n)

    xi_l_s = np.array([
        (2 * n + 1) / 2
        * quad(lambda mu_i: xi_interp((mu_i, s_i)) * pol(mu_i), -1, 1)[0]
        for s_i in s
    ])

    return xi_l_s, s




def mu_s_correlation_func(dd_counts, dr_counts, n_data, n_ran):
    
    """Calculates correlation function as DD/DR -1. The method casts
    nan elements to zero for interpolation safety in posterior steps.

    """
    
    dd = (dd_counts * n_ran)
    dr = (dr_counts * n_data)
    
    xi = np.divide(
        dd,
        dr,
        out=np.full_like(dd_counts, 0., dtype=float),
        where=dr != 0,
    )

    xi = xi - 1

    return xi





def get_counts(mu, s, mu_bins, s_bins):

    counts = np.zeros((len(s_bins) - 1, len(mu_bins) - 1))

    for s_, mu_ in zip(s, mu):

        hist, _, _ = np.histogram2d(
            s_,
            mu_,
            bins=(s_bins, mu_bins)
        )

        counts += hist
    return counts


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
# PLOTTER (legacy ``Voids``)
# =============================================================================


@attrs.define(auto_attribs=True, slots=False)
class VoidPlotter(accabc.AccessorABC):
    """Plotter: Plotter object that plots the voids."""

    _voids:object = attrs.field()


    @property
    def _default_kind(self):
        return "void_size_function"
    




    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)



    def void(self, index, sphere=False, ax=None, **plot_kws):
        """
        Plot a single void and its associated tracers.

        Parameters
        ----------
        index : int
            Index of the void in the catalog.
        sphere : bool, optional
            Whether to draw the void sphere.
        ax : array-like of matplotlib.axes.Axes, optional
            Axes to plot on. If None, new 3D axes are created.
        **plot_kws :
            Additional plotting keyword arguments for scatter plots.

        Returns
        -------
        matplotlib.axes.Axes
            Axes containing the plotted void.
        """
        # Get parameters
        tracers = self._voids.tracers
        box = self._voids.box
        centers = self._voids.centers

        # Get coordinates
        xyz = np.column_stack((box.arr_.x, box.arr_.y, box.arr_.z))
        xyz_ = xyz[tracers[index]]

        if ax is None:
            fig, ax = plt.subplots(
                1, 2, subplot_kw={"projection": "3d"}, figsize=(12, 6)
            )
        ax[0].scatter(xyz_.T[0], xyz_.T[1], xyz_.T[2], **plot_kws)
        ax[0].scatter(
            centers[index][0],
            centers[index][1],
            centers[index][2],
        )

        # The other plot will show the clustered void
        clustered_tracers = min_image_convention(
            arr=xyz[tracers[index]], box_length=box.size, ref=centers[index]
        )
        ax[1].scatter(
            clustered_tracers.T[0],
            clustered_tracers.T[1],
            clustered_tracers.T[2],
            **plot_kws,
        )
        ax[1].scatter(
            centers[index][0],
            centers[index][1],
            centers[index][2],
        )
        ax[1].set_title("Clustered")

        # if sphere is true, plot an sphere
        if sphere:
            radius = self._voids.extra_.radius
            plot_utils.plot_sphere(
                x=centers[index][0],
                y=centers[index][1],
                z=centers[index][2],
                r=radius[index],
                alpha=0.1,
                ax=ax[1],
            )

        # Set the axis equal
        # plot_utils.set_axes_equal(ax=ax[0])
        # plot_utils.set_axes_equal(ax=ax[1])
        ax[0].set_box_aspect([1, 1, 1])
        ax[1].set_box_aspect([1, 1, 1])
        return ax


    def void_size_function(
        self, bins, ax=None, shot_noise_radius=False, **kwargs
    ):
        """
        Plot the Void Size Function (VSF).

        Parameters
        ----------
        bins : array-like
            Bin edges for the void radius, in the same units as the simulation
            box.
        ax : matplotlib.axes.Axes, optional
            The axis on which to plot. If `None`, uses the current active axis
            (`plt.gca()`).
        **plot_kws : dict, optional
            Additional keyword arguments passed to `seaborn.lineplot`, e.g.,
            color, linestyle, etc.

        Returns
        -------
        ax : matplotlib.axes.Axes
            The axis with the plotted Void Size Function.

        """
        # if no axis get the default
        ax = plt.gca() if ax is None else ax

        unit = self._voids.box.x.unit

        plot_kws = format_outputs.kwargs_filter(
            kwargs=kwargs, filter_values=["label","c"]
        )
        plot_kws.setdefault("label", "Void Size Function")
        vsf_kws = format_outputs.kwargs_filter(
            kwargs=kwargs,
            filter_values=[
                "n_top",
                "n_tail",
                "diff_max_iter",
                "remove_first_n",
            ],
        )

        # get the vsf
        out = self._voids.void_size_function(
            bins=bins, shot_noise_radius=shot_noise_radius, **vsf_kws
        )
        sns.lineplot(x=out.radius, y=out.vsf, ax=ax, marker="o", **plot_kws)

        if shot_noise_radius & isinstance(shot_noise_radius, bool):
            ax.plot(out.radius, out.power_law, label="power law function")
            ax.plot(out.radius, out.schechter, label="Schechter function")
            ax.axvline(
                x=out.shot_noise_rad,
                linestyle="--",
                c="red",
                label=f"shot noise rad:{out.shot_noise_rad:.2f}",
            )

        ax.set_xlabel(rf"$R[{unit}\,h^{{-1}}]$")
        ax.set_ylabel(r"$\frac{1}{V} \frac{dN_v}{dlnR_v}$")

        ax.set_title("Void Size Function\n")

        ax.grid(True)
        ax.legend()
        return ax

    vsf = void_size_function


# =============================================================================
# VOID CLASS
# =============================================================================


@attrs.define(frozen=True, repr=False)
class Voids:

    # came from finde and data
    method: str = attrs.field(converter=str)
    box: object = attrs.field()
    centers_: np.ndarray = attrs.field(converter=_centers_converter)
    extra_: Bunch = attrs.field(converter=lambda e: Bunch("extra", e))

    framework=str = attrs.field(default="No Framework")

    properties_:GlobalProperties = attrs.field(factory=GlobalProperties)

    tracers_in_voids_: tuple = attrs.field(default=[])
    counts_ = attrs.field(default=None)

    # plot accessor
    plot: VoidPlotter = attrs.field(
        init=False,
        default=attrs.Factory(VoidPlotter, takes_self=True),
    )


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
    @property
    def _get_radius(self):
        props = vars(self.properties_)
        if "radius" in props.keys():
            return self.properties_.radius
        elif "radius" not in props.keys() and "radius" in self.extra_.to_dict().keys():
            print("radius not available in properties_ falling back to radius in extra_")
            return self.extra_.radius
        else:
            raise ValueError(
                "radius should be available either in properties_ or extra_"
            )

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
        index = _arr_filter(arr=parameter, **kwargs)
        return index

    def filter_by_index(self, index):
        """Filter Voids based on Index."""
        index = np.array(index)

        if self.tracers_in_voids_ is None:
            tracers = None
        elif len(self.tracers_in_voids_) == 0:
            tracers = None
        elif len(self.tracers_in_voids_) > 0:
            tracers = np.array(self.tracers_in_voids_, dtype=object)[index]
        else:
            raise ValueError("Wrong Tracers in void property!")

        parameters = {
            "method": self.method,
            "box": self.box,
            "tracers_in_voids_": tracers,
            "centers_": self.centers_[index],
            "counts_": (
                self.counts_.filter_by_index(index=index)
                if self.counts_ is not None
                else None
            ),
        }
        
        # parameters["properties_"] = format_outputs.Namespace(**_bunch_filter(
        #     bunch_object=self.properties_, index=index
        # ))
        parameters["properties_"] = self.properties_.filter_by_index(
            index=index)

        parameters["extra_"] = _bunch_filter(
            bunch_object=self.extra_, index=index)

        return self.copy(**parameters)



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

        rad, v_size_f = vsf.simple_vsf(
            radius=self._get_radius, boxsize=self.box.size, bins=bins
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
        cleaner_kwargs.setdefault("radius", self.properties_.radius)
        cleaner_kwargs.setdefault("boxsize", self.box.size)
        index = self._cleaner(cleaner_method=cleaner_method, **cleaner_kwargs)
        return self.filter_by_index(index=index)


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
            centers=self.centers_,
            box=self.box,
            extra=self.extra_,
            properties=self.properties_, **kwargs
        )

        # Append to properties:
        print("Saved property 'radius' in properties_ with name 'radius' ")
        self.properties_.radius = radius

    
    def vgccf(self):
        print("vgccf registered to properties under name 'vgccf' ")
        self.properties_.vgccf=correlation_function.interface(
            counts=self.counts_.copy(),
            box=self.box,
            void_radius=self.properties_.radius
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
            radius=self._get_radius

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
        
        self.properties_.vvp=velocity_profile.interface(
            counts=self.counts_.copy(),
            box=self.box,
            range=vel_range,
            radius=self._get_radius
        )
    vvp = void_velocity_profile


    def perform_nn_search(
        self,
        *,
        r_min,
        r_max,
        search_type="scaled_radius",
        min_image_conv=True,
        filter_unique=True,
        nn_search_method="grispy_bubble",
        **search_method_kwargs
    ):
        """nn_search_method=[
        grispy_bubble,
        grispy_shell,
        kdtree_point_bubble,
        kdtree_tree_bubble,
        ]"""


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

        validators.isinstance_of(
            value=r_min, obj=(
                float, int, np.int64, np.float64, np.int32, np.float32
                ))
        validators.isinstance_of(
            value=r_max, obj=(
                float, int, np.int64, np.float64, np.int32, np.float32
                ))
        
        if search_type=="scaled_radius":

            r_min = r_min*self._get_radius.property
            r_max = r_max*self._get_radius.property



        # This warning is important cause kdtree_tree_bubble does not work with
        # r values (max_rad) that are not float.
        if (
            search_type=="scaled_radius") and (
                nn_search_method=="kdtree_tree_bubble"):
            raise ValueError(
                "'kdtree_tree_bubble' not available with search_type: \
                'scaled radius' use 'kdtree_point_bubble' or 'grispy_bubble'\
                instead")

        if (search_type == "scaled_radius"
            ) and (
                np.any(r_max * self.properties_.radius >= self.box.size / 4)):
            warnings.warn(
            f"WARNING: max_rad value too high for search_type 'scaled_radius'\
            computing search for radius bigger/eq than {self.box.size/4}"
            )

        # --------------------------------------------------------------------
        if nn_search_method=="grispy_shell":
            search_method_kwargs["r_min"] = r_min
            search_method_kwargs["r_max"] = r_max
        else:
            search_method_kwargs["max_rad"] = r_max

        nn_search_method_ = counters.select_counter(
            name=nn_search_method)
        counter = nn_search_method_(
            tracers=self.box, centers=self.centers_)
        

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
        # they will be added to properties.
        _new_keys = {}
        _pop_keys = []
        for key, value in kwargs.items():
            if key not in [f.name for f in attrs.fields(type(self))]:
                _new_keys[key] = value
                _pop_keys.append(key)
        

        # In case there are parameters to be added to properties, we update properties
        properties_={}
        if len(_new_keys.keys()) > 0:
            for key in _pop_keys:
                kwargs.pop(key)
            properties_ = data["properties_"].to_dict
            properties_.update(_new_keys)
            data.pop("properties_")
            data["properties_"] = format_outputs.Namespace(**properties_)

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
            catalog_volume=self.box.size**3,
            vdp=self.vdp(),
            void_radius=self.properties_.radius,
            mean_dens_void_radius_range=mean_dens_void_radius_range,
            mean_dens_n_examination_bins=mean_dens_n_examination_bins,
            profile_type=vdp_profile_type
        )
        print(f"Saved output in properties_ attribute with name 'grid' ")
        self.properties_.grid=grid

    def voids_velocity(self, void_radius_range=[0.8, 1.2], rv=False):
        """Computes Velocities in all frames.

        Parameters
        ----------
        void_radius_range : list, default=[0.8, 1.2]
            Radial range as fractions of void radius for velocity calculation.
        """
        if len(self.box.v_xyz_)==0:
            raise ValueError("Velocity Property not available!")
        velocity =  void_velocity.VoidVelocity(
            box=self.box,
            counts=self.counts_,
            radius=np.array(self._get_radius)
        )
        vel = velocity.pipeline(void_radius_range=void_radius_range, rv=rv)
        self.properties_.velocity=vel




    def void_representation(self):
        print(
            "Void Representation registered to properties under name 'void_repr' ")
        self.properties_.void_repr=void_representation.voronoi_representation.VoidRepresentation(
            box=self.box,
            counts=self.counts_,
            tracers=self.tracers_in_voids_,
            centers=self.centers_
        )


@attrs.define
class SurveyVoids(Voids):

    box_randoms:object = attrs.field(kw_only=True)
    displacement_vector:np.ndarray = attrs.field(kw_only=True)
    catalogue:object = attrs.field(kw_only=True)
    randoms:object = attrs.field(kw_only=True)
    counts_ran_:object = attrs.field(kw_only=True, default=None)
    
    
    def filter_by_index(self, index):
        """Filter Voids based on Index."""
        index = np.array(index)
        if self.tracers_in_voids_ is None:
            tracers = None
        elif len(self.tracers_in_voids_) == 0:
            tracers = None
        elif len(self.tracers_in_voids_) > 0:
            tracers = np.array(self.tracers_in_voids_, dtype=object)[index]
        else:
            raise ValueError("Wrong Tracers in void property!")

        parameters = {
            "method": self.method,
            "box": self.box,
            "tracers_in_voids_": tracers,
            "centers_": self.centers_[index],
            "counts_": (
                self.counts_.filter_by_index(index=index)
                if self.counts_ is not None
                else None
            ),
            "counts_ran_": (
                self.counts_ran_.filter_by_index(index=index)
                if self.counts_ran_ is not None
                else None
            ),
        }
        
        parameters["properties_"] = format_outputs.Namespace(**_bunch_filter(
            bunch_object=self.properties_, index=index
        ))

        parameters["extra_"] = _bunch_filter(
            bunch_object=self.extra_, index=index)

        return self.copy(**parameters)
    
    
    def perform_nn_search(
        self,
        *,
        r_min,
        r_max,
        data="catalogue",
        search_type="scaled_radius",
        nn_search_method="grispy_bubble",
        **search_method_kwargs
        ):
        
        if data not in ["catalogue", "randoms"]:
            raise ValueError(
                "Allowed 'data' values are either 'catalogue' or 'randoms'"
                )
        
        counts = self._perform_nn_search(
            box=self.box_randoms if data=="randoms" else self.box,
            r_min=r_min,
            r_max=r_max,
            search_type=search_type,
            nn_search_method=nn_search_method,
            **search_method_kwargs
        )
        return self.copy(
            counts_ran_=counts
            ) if data=="randoms" else self.copy(
                counts_=counts
            )
    
    
    def _perform_nn_search(
        self,
        *,
        box,
        r_min,
        r_max,
        search_type="scaled_radius",
        min_image_conv=True,
        filter_unique=True,
        nn_search_method="grispy_bubble",
        **search_method_kwargs
    ):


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

        validators.isinstance_of(
            value=r_min, obj=(int, float))
        validators.isinstance_of(
            value=r_max, obj=(int, float))
        
        if search_type=="scaled_radius":

            r_min = r_min*self._get_radius
            r_max = r_max*self._get_radius



        # This warning is important cause kdtree_tree_bubble does not work with
        # r values (max_rad) that are not float.
        if (
            search_type=="scaled_radius") and (
                nn_search_method=="kdtree_tree_bubble"):
            raise ValueError(
                "'kdtree_tree_bubble' not available with search_type: \
                'scaled radius' use 'kdtree_point_bubble' or 'grispy_bubble'\
                instead")

        if (search_type == "scaled_radius"
            ) and (
                np.any(r_max * self.properties_.radius >= self.box.size / 4)):
            warnings.warn(
            f"WARNING: max_rad value too high for search_type 'scaled_radius'\
            computing search for radius bigger/eq than {self.box.size/4}"
            )

        # --------------------------------------------------------------------
        if nn_search_method=="grispy_shell":
            search_method_kwargs["r_min"] = r_min
            search_method_kwargs["r_max"] = r_max
        else:
            search_method_kwargs["max_rad"] = r_max

        nn_search_method_ = counters.select_counter(
            name=nn_search_method)
        
        # Add periodicity buffer for the boxes
        
        counter = nn_search_method_(
            tracers=box.copy(size=self.box.size + 2.*r_max),
            centers=self.centers_
        )

        counts = counter.get_counts(
                min_image_conv=min_image_conv,
                radial=True, # Always compute void centric xyz coordinates
                filter_unique=filter_unique,
                **search_method_kwargs
            )
        
        return counts
    
    
    
    def vgcf(self, mu_bins, s_bins, los="void_centers"):

        
        los_handler = LosHandler(
            disp_vector=self.displacement_vector,
            voids_centers=self.centers_,
            counts_xyz=self.counts_.xyz
        )
        
        mus = self.counts_.survey_mu_s(los=los_handler.los(kind=los))
        
        
        los_handler_ran = LosHandler(
            disp_vector=self.displacement_vector,
            voids_centers=self.centers_,
            counts_xyz=self.counts_ran_.xyz
        )
        
        mus_ran= self.counts_ran_.survey_mu_s(los=los_handler_ran.los(kind=los))

        return vgcf_interface(
            dd_mu=mus.mu,
            dd_s=mus.s,
            dr_mu=mus_ran.mu,
            dr_s=mus_ran.s,
            mu_bins=mu_bins,
            s_bins=s_bins,
            n_data=len(self.box),
            n_ran=len(self.box_randoms)
        )


# =============================================================================
# UTILITIES
# =============================================================================




def _bunch_filter(bunch_object, index):

    if isinstance(bunch_object, Bunch):
        bunch_dict = dict(bunch_object.to_dict())
    elif isinstance(bunch_object, format_outputs.Namespace):
        bunch_dict = bunch_object.to_dict
    else:
        raise TypeError("bunch_object must be of type Bunch or Namespace")


    popkeys = []
    for key, value in bunch_dict.items():
        # Keep only iterables
        if isinstance(value, pd.DataFrame):
            # Reseting index since when doing prop.index could give
            # indexes outs of range.
            bunch_dict[key] = (value.iloc[index]).reset_index(drop=True)
        elif isinstance(value, pd.Series):
            bunch_dict[key] = value.to_numpy()[index]
        elif isinstance(value, list):
            bunch_dict[key] = [value[idx] for idx in index]
        elif isinstance(value, np.ndarray):
            bunch_dict[key] = np.array(value)[index]
        else:
            popkeys.append(key)


    if len(popkeys) > 0:
        for key in popkeys:
            bunch_dict.pop(key)
    return bunch_dict


def _arr_filter(arr, min_, max_):
    index = np.where((arr >= min_) & (arr <= max_))[0]
    return index
