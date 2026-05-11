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
"""Class Box object constructor."""


# =============================================================================
# IMPORTS
# =============================================================================
import pathlib
import pickle
import textwrap
import warnings


from astropy import cosmology as astropy_cosmology
from astropy import units as u

import attrs

from colossus.cosmology import cosmology as colossus_cosmology

import numpy as np

import pandas as pd

import uttr

from . import plot
# from . import catalogue

# Define Custom Unit

mpc_h = u.def_unit("Mpc/h", u.Mpc / u.dimensionless_unscaled)

# Define Box converter



# @attrs.define
# class Box(catalogue.Catalogue):

#     _size:float = attrs.field(default=None)
#     _inferred_size:float = attrs.field(default=None)

#     def __attrs_post_init__(self):
#         if ['x','y','z'] not in self._data.columns:
#             warnings.warn("Coordinates Warning: 'x', 'y', 'z' not in \
#                 input data.columns some methods might fail.")
            
#         self._inferred_size = self._infer_size()
        
#     def _infer_size(self):
#         xyz_max = np.ceil(np.max(self._data.to_numpy(), axis=0))

#         xyz_min = np.floor(np.min(self._data.to_numpy(), axis=0))

#         box_min = list(set(xyz_min))
#         box_max = list(set(xyz_max))

#         if len(box_max) > 1 or len(box_min) > 1:
#             raise ValueError(
#                 "Different x,y,z column ranges. Not a Box"
#             )
        
#         return np.abs(box_max[0] - box_min[0])


#     @property
#     def size(self):
#         return self._size if self._size is not None else self._inferred_size
    
#     def to_arr(self, cols:list):
#         return self._data[cols].to_numpy()
            

#     def mean_dens(self):
#         return 
































def _box_converter(a):
    """
    Logic for attrs/uttrs converter.

    Parameters
    ----------
        a : array or None
    Returns
    -------
        a : np.array
    """
    if isinstance(a, u.Quantity):
        return a
    elif a is not None:
        return np.array([a]).ravel()
    else:
        return np.array([])
    

@attrs.define
class VFTKCosmology:
    _omega_matter_0 = attrs.field()
    _omega_lambda_0 = attrs.field()
    _h = attrs.field()
    _cosmo = attrs.field(init=False)
    _astropy_cosmo = attrs.field(default=astropy_cosmology.FlatLambdaCDM)
    _units = attrs.field(default=u.km / u.s / u.Mpc)

    def __attrs_post_init__(self):
        self._cosmo = self._astropy_cosmo(
            H0=self._h * 100 * self._units,
            Om0=self._omega_matter_0,
            Ode0=self._omega_lambda_0,
        )

    @property
    def omega_matter_0(self):
        return self._cosmo.Om0
    @property
    def omega_lambda_0(self):
        return self._cosmo.Ode0
    @property
    def h(self):
        return self._cosmo.h
    @property
    def cosmo(self):
        return self._cosmo
    @property
    def astropy_cosmo(self):
        return str(self._astropy_cosmo.__class__.__name__)
    @property
    def units(self):
        return self._units



@uttr.s(repr=False, frozen=True, cmp=False)
class Box:
    """Box Class.

    Class used to describe a set of points (x,y,z) alongside with its
    velocities (vx,vy,vz)

    Attributes
    ----------
    x : numpy.ndarray
        (x,y,z) array of position elements
    y : numpy.ndarray
        (x,y,z) array of position elements
    z : numpy.ndarray
        (x,y,z) array of position elements
    vx : numpy.ndarray
        (vx,vy,vz) array of velocity elements
    vy : numpy.ndarray
        (vx,vy,vz) array of velocity elements
    vz : numpy.ndarray
        (vx,vy,vz) array of velocity elements
    m : numpy.ndarray
        array of masses
    redshift : numpy.ndarray
        array of redshift values
    cosmo : astropy.cosmology
        Cosmology instance from `astropy.cosmology`
    boxsize : float, Default: None
        Lenght of the box. If boxsize is None, it will be infered from the
        box size.
    """

    # Tracer properties
    x = uttr.ib(default=None, converter=_box_converter, unit=mpc_h)
    y = uttr.ib(default=None, converter=_box_converter, unit=mpc_h)
    z = uttr.ib(default=None, converter=_box_converter, unit=mpc_h)
    vx = uttr.ib(default=None, converter=_box_converter, unit=u.km / u.s)
    vy = uttr.ib(default=None, converter=_box_converter, unit=u.km / u.s)
    vz = uttr.ib(default=None, converter=_box_converter, unit=u.km / u.s)
    m = uttr.ib(default=None, converter=_box_converter)

    # Box properties
    _size = uttr.ib(default=None)
    _redshift = uttr.ib(
        default=0.,
        validator=attrs.validators.instance_of(float))
    _cosmo = uttr.ib(default=astropy_cosmology.Planck18)


    @property
    def size(self):
        if self._size is not None:
            return self._size
        else:
            warnings.warn("Box size is None - Using inferred boxsize!")
            return self.max_ - self.min_

    @property
    def redshift(self):
        return self._redshift

    @property
    def cosmo(self):
        return self._cosmo

    plot = uttr.ib(
        init=False,
        default=attrs.Factory(plot.BoxPlotter, takes_self=True),
    )

    def __attrs_post_init__(self):
        """Post init method.

        Checks that the lenght of the inputs are the same
        """
        available_attrs = [
            attribute for attribute in [
                self.x,
                self.y,
                self.z,
                self.vx,
                self.vy,
                self.vz,
                self.m
                ]
            if attribute is not None
        ]

        attributes = np.array(available_attrs, dtype=object)
        k = np.array(list(map(len, attributes)))
        indx = np.where(k > 0)[0]
        lengths = set(map(len, attributes[indx]))

        # Validator 1 : if another lenght is found then lengths hast more than
        # one value.
        if len(lengths) != 1:
            raise ValueError("Arrays should be of the same size")


    def __len__(self):
        """Length method.

        Returns
        -------
            int
                the number of elements in the box
        """
        return len(self.x)

    def __eq__(self, other):
        """
        Return True if the two objects are equal, False otherwise.

        Objects are considered equal if their `x`, `y`, `z`, `vx`, `vy`, `vz`,
        and `m` attributes are all equal.

        Parameters
        ----------
        other : object
            The other object to compare to.

        Returns
        -------
        bool
        True if the two objects are equal, False otherwise.
        """
        return all(
            [
                np.array_equal(self.x, other.x),
                np.array_equal(self.y, other.y),
                np.array_equal(self.z, other.z),
                np.array_equal(self.vx, other.vx),
                np.array_equal(self.vy, other.vy),
                np.array_equal(self.vz, other.vz),
                np.array_equal(self.m, other.m),
            ]
        )

    def __repr__(self):
        """
        Representation method.

        Returns
        -------
            str
                Name plus number of points in the box
        """
        cls_name = type(self).__name__
        length = len(self)

        s = (
        f"<{cls_name} N={length}> "
        f"cosmo={self.cosmo.name} "
        f"size={self._size if self._size is not None else 'Inferred'} "
        f"redshift={self._redshift} "
        )

        return textwrap.fill(s, width=80)

    @property
    def rho_med_(self):
        """Mean density."""
        return self.__len__() / self.size ** 3

    @property
    def xyz_(self):
        """Gets (x,y,z) coordinates."""
        return np.column_stack((self.arr_.x, self.arr_.y, self.arr_.z))

    @property
    def v_xyz_(self):
        """Gets (vx,vy,vz) coordinates."""
        return np.column_stack((self.arr_.vx, self.arr_.vy, self.arr_.vz))

    @property
    def min_(self):
        """
        Returns the minimun value, in length position of the box.

        This value is the same for the x,y,z coordinates since all tracers are
        aligned in a box.

        Returns
        -------
            int
                The lenght minimun value of the box.
        """
        return np.min(np.floor(self.xyz_))

    @property
    def max_(self):
        """
        Returns the maximun value, in length position of the box.

        This value is the same for the x,y,z coordinates since all tracers are
        aligned in a box.

        Returns
        -------
            int
                The lenght maximun value of the box.
        """
        return np.max(np.ceil(self.xyz_))

    def set_cosmology(self, from_lib="colossus", **kwargs):
        """Build a cosmology based on library object.

        Parameters
        ----------
            from_lib : str , {"colossus", "astropy"}
                Library used to build the cosmology
        Returns
        -------
            voidfindertk.Box
                copy of Box object with the new cosmology.
        """
        if from_lib == "colossus":
            cosmo = colossus_cosmology.setCosmology(**kwargs)
        if from_lib == "astropy":
            cosmo = astropy_cosmology.FlatLambdaCDM(**kwargs)
        return self.copy(**{"cosmo": cosmo})

    def mass_cutoff(self, mass_threshold):
        """
        Filter the points by mass threshold.

        Returns a new `Box` object that only includes points with a mass
        greater than the given threshold.

        Parameters
        ----------
        mass_threshold : float
            The mass threshold above which points will be included.

        Returns
        -------
        Box
            A new `Box` object containing only points with mass greater
            than the threshold.
        """
        idx = np.where(self.m > mass_threshold)[0]
        properties = [
            self.x,
            self.y,
            self.z,
            self.vx,
            self.vy,
            self.vz,
            self.m,
        ]
        names = ["x", "y", "z", "vx", "vy", "vz", "m"]
        available_properties = np.array(list(map(len, properties)))

        new_properties = {}
        for e in zip(names, available_properties != 0, properties):
            if e[1]:
                new_properties[e[0]] = e[2][idx]
            else:
                new_properties[e[0]] = np.array([])
        return self.copy(**new_properties)

    def save_to_file(self, filename):
        """Save the Box data to a text file.

        Parameters
        ----------
            filename : str
                Path to store the file.

        Returns
        -------
            None
        """
        dbox = self.to_dict()

        values = []
        headers = []

        # Values to save in the file
        iterables = ["x", "y", "z", "vx", "vy", "vz", "m"]
        iterables_with_units = ["x", "y", "z", "vx", "vy", "vz"]

        for key, value in dbox.items():
            if key in iterables and len(value) > 0:
                (
                    values.append(value.value)
                    if key in iterables_with_units
                    else values.append(value)
                )
                headers.append(key)

        # Stack column-wise the values
        data = np.column_stack(values)

        # Create directory if it does not exist
        filename = pathlib.Path(filename)
        filename.parent.mkdir(parents=True, exist_ok=True)

        # Save the data to a text file
        np.savetxt(
            filename, data, header=" ".join(headers), comments="# ", fmt="%.4f"
        )

    def to_dict(self):
        """Transform the class Box to a dictionary.

        Returns
        -------
            dict
        """
        # Get initialized props
        props = attrs.asdict(self, filter=lambda a, _: a.init)
        return {k.lstrip("_"): v for k, v in props.items()}


    def copy(self, **kwargs):
        """Perform a deep copy of the class Box.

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

    def set_units(self, prop, unit):
        """
        Set new units for the box properties: Postion , Velocities.

        Parameters
        ----------
        prop : str
            Property whose units are going to be changed.

        unit : Astropy.unit.Quantity, str
            New unit.

        Returns
        -------
        Box object (voidfindertk.core.Box)
        """
        if prop == "pos":

            # Special case for Mpc/h unit
            if unit == "Mpc/h" and self.x.unit != mpc_h:
                # First cast the unit to Mpc
                x, y, z = _set_unit_to_mpc_h(
                    x=self.x, y=self.y, z=self.z, cosmo=self.cosmo
                )
                # From Mpc got to Mpc/h
                return self.copy(x=x, y=y, z=z)
            elif unit != "Mpc/h" and self.x.unit == mpc_h:
                x, y, z = _set_mpc_h_to_unit(
                    x=self.x, y=self.y, z=self.z, cosmo=self.cosmo, unit=unit
                )
                return self.copy(x=x.to(unit), y=y.to(unit), z=z.to(unit))
            else:
                return self.copy(
                    x=self.x.to(unit), y=self.y.to(unit), z=self.z.to(unit)
                )
        elif prop == "vel":
            return self.copy(
                vx=self.vx.to(unit), vy=self.vy.to(unit), vz=self.vz.to(unit)
            )

    @property
    def add_redshift_dist(self):
        """
        Apply redshift-space distortion (RSD) along the line-of-sight \
        coordinate.

        The function modifies the object's `z` coordinate by including \
        the distortion effect due to peculiar velocities `vz` and cosmology.

        Parameters
        ----------
        cosmo : astropy.cosmology.FLRW
            Cosmology instance from `astropy.cosmology` used to compute
            the Hubble parameter H(z).

        Returns
        -------
        obj_copy : same type as self
            A copy of the current object with the `z` coordinate modified to
            include redshift-space distortions. The returned `z` respects
            periodic boundary conditions defined by `min_` and `max_`.

        Notes
        -----
        The redshift-space distorted coordinate `z_shifted` is computed as:
            z_shifted = z + vz / (a * H(z))

        where
            - `z` is the original coordinate,
            - `vz` is the peculiar velocity along the line-of-sight,
            - `a` is the scale factor (1/(1+z)),
            - `H(z)` is the Hubble parameter at redshift z.

        Periodicity is enforced by wrapping `z_shifted` inside `[min_, max_]`.
        """

        if not self.x.unit == mpc_h or not self.vx.unit == u.km / u.s:
            raise ValueError(
                "Box units should be in Mpc/h and km/s transform using \
                .set_units method"
            )

        # Compute the shifted z coordinate with R
        z_shifted = _redshift_to_zdist(
            redshift=self.redshift,
            vz=self.arr_.vz,
            cosmo=self.cosmo,
            z=self.arr_.z,
        )

        # Manage Periodicity
        z_shifted_p = _add_z_shifted_periodicity(
            z_shifted=z_shifted,
            min_=self.min_,
            max_=self.max_,
            boxsize=self.size,
        )

        return self.copy(z=z_shifted_p * self.z.unit)

    def get_slice(self, axis: str, axis_range: tuple, square_range: tuple):
        """Get a (x,y,z) slice of the box.

        Parameters
        ----------
            axis : str
                Axis to slice {"x","y","z"}
            axis_range : tuple
                Range of the axis to slice (min,max)
            square_range : tuple.
                Range of the other two axis to slice (min,max) to
                use the full box range.

        Returns
        -------
            Box
                New Box object with the slice.
        """
        if square_range == "max":
            square_range = (self.min_, self.max_)

        axis_values = ["x", "y", "z"]
        axis_ = [val for val in axis_values if val != axis]

        dict_box = self.to_dict()

        x1 = dict_box[axis].value
        x2 = dict_box[axis_[0]].value
        x3 = dict_box[axis_[1]].value

        x1_mask = (x1 >= axis_range[0]) & (x1 < axis_range[1])
        x2_mask = (x2 >= square_range[0]) & (x2 < square_range[1])
        x3_mask = (x3 >= square_range[0]) & (x3 < square_range[1])
        arr_mask = x1_mask & x2_mask & x3_mask

        x1_ = x1[arr_mask]
        x2_ = x2[arr_mask]
        x3_ = x3[arr_mask]

        params = dict(zip([axis] + axis_, [x1_, x2_, x3_]))

        if len(self.m) != 0:
            m = dict_box["m"][arr_mask]
            params.update({"m": m})
        if len(self.vx) != 0 and len(self.vy) != 0 and len(self.vz) != 0:
            vx = dict_box["vx"][arr_mask]
            vy = dict_box["vy"][arr_mask]
            vz = dict_box["vz"][arr_mask]
            params.update({"vx": vx, "vy": vy, "vz": vz})

        return self.copy(**params)
    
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


# =============================================================================
# UTILS
# =============================================================================




def _redshift_to_zdist(redshift, vz, cosmo, z):
    if isinstance(cosmo, astropy_cosmology.Cosmology):
        h_z = cosmo.H(redshift).value
    if isinstance(cosmo, colossus_cosmology.Cosmology):
        h_z = cosmo.Hz(redshift)

    # a = 1 / (1+z)
    a = 1 / (redshift + 1)

    z_shifted = z + vz * (cosmo.h / (a * h_z))

    return z_shifted


def _add_z_shifted_periodicity(z_shifted, min_, max_, boxsize):

    # Add periodicity
    z_shifted_p = np.where(
        z_shifted >= min_,
        z_shifted,
        z_shifted + boxsize,
    )
    z_shifted_p = np.where(
        z_shifted_p <= max_, z_shifted_p, z_shifted_p - boxsize
    )
    return z_shifted_p


def _set_unit_to_mpc_h(x, y, z, cosmo):
    # First cast the unit to Mpc
    x = x.to(u.Mpc) / cosmo.h
    y = y.to(u.Mpc) / cosmo.h
    z = z.to(u.Mpc) / cosmo.h
    # From Mpc got to Mpc/h
    x = x.value * mpc_h
    y = y.value * mpc_h
    z = z.value * mpc_h
    return x, y, z


def _set_mpc_h_to_unit(x, y, z, cosmo, unit):
    # First cast the unit to Mpc
    x = (x.value * cosmo.h) * u.Mpc
    y = (y.value * cosmo.h) * u.Mpc
    z = (z.value * cosmo.h) * u.Mpc
    # From Mpc got to desired unit
    x = x.to(unit)
    y = y.to(unit)
    z = z.to(unit)

    return x, y, z
