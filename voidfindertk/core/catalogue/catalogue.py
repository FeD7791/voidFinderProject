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

"""Catalogue Module."""

# =============================================================================
# IMPORTS
# =============================================================================
import pickle
import warnings
from abc import ABC

from astropy import units as u

import attrs

import numpy as np

import pandas as pd

from scipy.interpolate import interp1d

from .cosmology import VFTKCosmology
from .plots import BoxPlotter, CataloguePlotter
from ...utils import format_outputs

# =============================================================================
# CATALOGUE
# =============================================================================


@attrs.define
class Catalogue(ABC):
    """Tracer catalogue backed by a pandas DataFrame.

    Parameters
    ----------
    data : pandas.DataFrame
        Tracer data. Positions may be given as ``x``, ``y``, ``z`` columns
        or as ``ra``, ``dec``, ``redshift`` columns.
    name : str
        Name of the catalogue.
    cosmo : VFTKCosmology
        Cosmology used for coordinate conversions.
    """

    _data: pd.DataFrame = attrs.field()

    _name: str = attrs.field()

    _cosmo: VFTKCosmology = attrs.field()

    plot: CataloguePlotter = attrs.field(
        init=False, default=attrs.Factory(CataloguePlotter, takes_self=True)
    )

    def __repr__(self):
        """Return the string representation."""
        return format_outputs.repr(self_class=self)

    def __len__(self):
        """Length method.

        Returns
        -------
            int
                the number of elements in the box
        """
        return len(self._data)

    @property
    def data(self):
        """Return a copy of the underlying DataFrame."""
        return self._data.copy()

    @property
    def cosmo(self):
        """Return the ``cosmo`` attribute."""
        return self._cosmo

    @property
    def name(self):
        """Return the ``name`` attribute."""
        return self._name

    def copy(self, **kwargs):
        """Return a new instance, optionally overriding some fields.

        Parameters
        ----------
        **kwargs
            Field values (without leading underscore) that replace those
            of the current instance.

        Returns
        -------
        Catalogue
            A new instance of the same class.
        """
        class_dict = attrs.asdict(self, recurse=False)
        class_dict = {
            key.strip("_"): value for key, value in class_dict.items()
        }

        class_dict.update(**kwargs)

        cls = type(self)

        return cls(**class_dict)

    @property
    def xyz_(self):
        """Cartesian (x, y, z) positions of the tracers.

        If the data has no ``x``, ``y``, ``z`` columns, positions are
        computed from ``ra``, ``dec`` and ``redshift`` using the cosmology.

        Returns
        -------
        numpy.ndarray, shape (n, 3)
            Cartesian positions.

        Raises
        ------
        ValueError
            If neither cartesian nor ``ra``, ``dec``, ``redshift`` columns
            are present.
        """
        variables = ["ra", "dec", "redshift"]
        conversion_variables = ["x", "y", "z"]

        if not set(conversion_variables) <= set(self._data.columns):
            if not set(variables) <= set(self._data.columns):
                raise ValueError(
                    "Missing ra, dec or redshift variables in input data"
                )
            data_ = _get_xyz_from_ra_dec(
                ra=self._data.ra.to_numpy(dtype=np.float64),
                dec=self._data.dec.to_numpy(dtype=np.float64),
                cosmo=self._cosmo,
                redshift=self._data.redshift.to_numpy(dtype=np.float64),
            )
        else:
            data_ = self._data[conversion_variables].to_numpy()

        return data_

    def ra_dec_redshift_(self, redshift_max=1.0):
        """Return (ra, dec, redshift) coordinates of the tracers.

        If the data has no ``ra``, ``dec``, ``redshift`` columns, they are
        computed from ``x``, ``y``, ``z`` using the cosmology.

        Parameters
        ----------
        redshift_max : float, optional
            Maximum redshift used when converting comoving distances to
            redshifts. Defaults to 1.0.

        Returns
        -------
        numpy.ndarray, shape (n, 3)
            The (ra, dec, redshift) coordinates.

        Raises
        ------
        ValueError
            If neither ``ra``, ``dec``, ``redshift`` nor cartesian columns
            are present.
        """
        variables = ["x", "y", "z"]
        conversion_variables = ["ra", "dec", "redshift"]

        if not set(conversion_variables) <= set(self._data.columns):
            if not set(variables) <= set(self._data.columns):
                raise ValueError(
                    "Missing ra, dec or redshift variables in input data"
                )
            data_ = _get_ra_dec_redshift_from_xyz(
                x=self._data.x.to_numpy(),
                y=self._data.y.to_numpy(),
                z=self._data.z.to_numpy(),
                cosmo=self._cosmo,
                redshift_max=redshift_max,
            )
        else:
            data_ = self._data[conversion_variables].to_numpy()

        return data_

    def to_box(
        self,
        size: float | str,
        xyz: list = None,
        v_xyz: list = None,
        mass: list = None,
        **extra_kwargs,
    ):
        """Build a :class:`Box` from the catalogue columns.

        Parameters
        ----------
        size : float or str
            Side of the box, or ``"infer"`` to take it from the data.
        xyz : list
            Names of the three position columns.
        v_xyz : list, optional
            Names of the three velocity columns.
        mass : str or list, optional
            Name of the mass column.
        **extra_kwargs
            Names of additional columns to store in ``Box.extra``. Only
            the keys are used.

        Returns
        -------
        Box
            Box built from the catalogue data, cosmology and name.

        Raises
        ------
        ValueError
            If ``size`` is a str other than ``"infer"`` or an extra key is
            not a column of the data.
        """
        if isinstance(size, str):
            if size != "infer":
                raise ValueError("Not valid size attribute")

        extra_ = {}
        for key in extra_kwargs:
            if key in self._data.columns:
                extra_[key] = self._data[key].to_numpy()
            else:
                raise ValueError(f"{key} not available as input parameter!")

        return Box(
            size=size,
            x=self._data[xyz].to_numpy()[:, 0],
            y=self._data[xyz].to_numpy()[:, 1],
            z=self._data[xyz].to_numpy()[:, 2],
            vx=(
                self._data[v_xyz].to_numpy()[:, 0]
                if v_xyz is not None
                else None
            ),
            vy=(
                self._data[v_xyz].to_numpy()[:, 1]
                if v_xyz is not None
                else None
            ),
            vz=(
                self._data[v_xyz].to_numpy()[:, 2]
                if v_xyz is not None
                else None
            ),
            mass=self._data[mass] if mass is not None else None,
            cosmo=self._cosmo,
            name=self._name,
            extra=(format_outputs.Namespace(**extra_) if extra_ else None),
        )


def wrap_to_box(xyz, size, label, what="tracers"):
    """Move positions into [0, size), the periodic box convention.

    voidfindertk works with periodic boxes in [0, size); some methods (e.g.
    the kdtree pair searches) do not work correctly otherwise. Positions
    outside are shifted periodically into the box (``np.mod``) and a warning
    reports how many moved and the original extent, so a wrong declared
    size stays visible.

    Parameters
    ----------
    xyz : array_like, shape (n, 3)
    size : float
        Side of the box.
    label : str
        Who the positions belong to, for the warning.
    what : str, default "tracers"
        What the positions are, for the warning.

    Returns
    -------
    numpy.ndarray, shape (n, 3)
        The same positions if all were inside, the shifted ones otherwise.
    """
    xyz = np.asarray(xyz, dtype=float)
    outside = ((xyz < 0) | (xyz >= size)).any(axis=1)
    if not outside.any():
        return xyz
    low, high = xyz.min(axis=0), xyz.max(axis=0)
    wrapped = np.mod(xyz, size)
    # np.mod of a tiny negative value can round to size itself.
    wrapped[wrapped >= size] = 0.0
    warnings.warn(
        f"{label}: {int(outside.sum())} {what} outside [0, {size}), the "
        "periodic box convention of voidfindertk; some methods (e.g. kdtree "
        "searches) do not work correctly without it. They were shifted "
        "periodically into the box (artificial displacement). Original "
        f"min (x, y, z) = {low}, max (x, y, z) = {high}: if these are far "
        f"from [0, {size}), check the catalogue or the declared box size.",
        stacklevel=3,
    )
    return wrapped


def _array_with_unit(unit):
    def converter(value):
        if isinstance(value, u.Quantity):
            return value
        elif value is None:
            return None
        elif isinstance(value, list):
            arr = np.asarray(value)
            return arr * unit
        elif isinstance(value, np.ndarray):
            return value * unit
        elif isinstance(value, pd.core.series.Series):
            return value.to_numpy() * unit
        else:
            raise TypeError(
                "Value must be a list or an astropy Quantity, "
                f"got {type(value)}"
            )

    return converter


@attrs.define
class Box:
    """Box of tracers with positions, velocities and masses.

    Positions are stored in Mpc, velocities in km/s and masses in Msun as
    astropy quantities. If ``size`` is a float, positions outside
    ``[0, size)`` are wrapped periodically into the box.

    Parameters
    ----------
    size : float or str
        Side of the box. If not a float, the size is inferred from the
        extent of the positions.
    x, y, z : array_like
        Tracer positions.
    vx, vy, vz : array_like or None
        Tracer velocities.
    mass : array_like or None
        Tracer masses.
    cosmo : VFTKCosmology, optional
        Cosmology associated with the box.
    name : str, optional
        Name of the box.
    extra : format_outputs.Namespace, optional
        Arbitrary extra properties.
    """

    _size: float | str = attrs.field()

    # mandatory
    _x: u = attrs.field(converter=_array_with_unit(u.Mpc))
    _y: u = attrs.field(converter=_array_with_unit(u.Mpc))
    _z: u = attrs.field(converter=_array_with_unit(u.Mpc))

    # optional standard fields
    _vx: u = attrs.field(converter=_array_with_unit(u.km / u.s))
    _vy: u = attrs.field(converter=_array_with_unit(u.km / u.s))
    _vz: u = attrs.field(converter=_array_with_unit(u.km / u.s))

    _mass: u = attrs.field(converter=_array_with_unit(u.Msun))

    _cosmo: VFTKCosmology = attrs.field(default=None)

    _name: str = attrs.field(default="default")

    # arbitrary extra properties
    _extra: format_outputs.Namespace | None = attrs.field(default=None)

    plot: BoxPlotter = attrs.field(
        init=False, default=attrs.Factory(BoxPlotter, takes_self=True)
    )

    def __attrs_post_init__(self):
        # Only a box with a declared side can be checked: with a str size
        # the side is taken from the data itself.
        """Finish the initialization after the attrs ``__init__``."""
        if not isinstance(self._size, float) or len(self) == 0:
            return
        xyz = self.xyz_
        wrapped = wrap_to_box(xyz, self._size, f"Box '{self._name}'")
        if wrapped is not xyz:
            self._x = wrapped[:, 0] * u.Mpc
            self._y = wrapped[:, 1] * u.Mpc
            self._z = wrapped[:, 2] * u.Mpc

    @property
    def size(self):
        """Side of the box, declared or inferred from the positions."""
        return (
            self._size
            if isinstance(self._size, float)
            else self.max_ - self.min_
        )

    @property
    def x(self):
        """Return the ``x`` attribute."""
        return self._x

    @property
    def y(self):
        """Return the ``y`` attribute."""
        return self._y

    @property
    def z(self):
        """Return the ``z`` attribute."""
        return self._z

    @property
    def vx(self):
        """Return the ``vx`` attribute."""
        return self._vx

    @property
    def vy(self):
        """Return the ``vy`` attribute."""
        return self._vy

    @property
    def vz(self):
        """Return the ``vz`` attribute."""
        return self._vz

    @property
    def mass(self):
        """Return the ``mass`` attribute."""
        return self._mass

    @property
    def extra(self):
        """Return the ``extra`` attribute."""
        return self._extra

    @property
    def cosmo(self):
        """Return the ``cosmo`` attribute."""
        return self._cosmo

    @property
    def name(self):
        """Return the ``name`` attribute."""
        return self._name

    def __repr__(self):
        """Return the string representation."""
        return format_outputs.repr(self_class=self)

    def __len__(self):
        """Length method.

        Returns
        -------
            int
                the number of elements in the box
        """
        return len(self.x)

    def __eq__(self, other):
        """Return True if the two objects are equal, False otherwise.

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
                np.array_equal(self.mass, other.mass),
            ]
        )

    @property
    def arr_(self):
        """View without units."""
        return format_outputs.Namespace(
            x=self.x.value,
            y=self.y.value,
            z=self.z.value,
            vx=[] if self._vx is None else self._vx.value,
            vy=[] if self._vy is None else self._vy.value,
            vz=[] if self._vz is None else self._vz.value,
            mass=[] if self._mass is None else self._mass.value,
        )

    @property
    def rho_med_(self):
        """Mean density."""
        return self.__len__() / self.size**3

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
        """Returns the minimun value, in length position of the box.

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
        """Returns the maximun value, in length position of the box.

        This value is the same for the x,y,z coordinates since all tracers are
        aligned in a box.

        Returns
        -------
            int
                The lenght maximun value of the box.
        """
        return np.max(np.ceil(self.xyz_))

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

    def to_dict(self):
        """Transform the class Box to a dictionary.

        Returns
        -------
            dict
        """
        # Get initialized props
        props = attrs.asdict(self, filter=lambda a, _: a.init, recurse=False)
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

    def rsd(self, redshift, mpc_h=True):
        """Return a copy of the box with redshift-space distortions.

        The z coordinate is shifted by the z velocity times the cosmology
        RSD factor (plane-parallel approximation) and wrapped periodically
        into the box.

        Parameters
        ----------
        redshift : float
            Redshift at which the RSD factor is evaluated.
        mpc_h : bool, optional
            If True (default) use the factor in Mpc/h units.

        Returns
        -------
        Box
            A copy of the box named ``"box_rsd"`` with shifted z positions.
        """
        if mpc_h:
            z_ = (
                self.arr_.z
                + self.cosmo.rsd_factor_mpc_h(redshift=redshift).value
                * self.arr_.vz
            )
        else:
            z_ = (
                self.arr_.z
                + self.cosmo.rsd_factor(redshift=redshift).value * self.arr_.vz
            )

        z_ = _add_z_shifted_periodicity(
            z_shifted=z_, min_=self.min_, max_=self.max_, boxsize=self.size
        )

        return self.copy(z=z_, name="box_rsd")


# =============================================================================
# UTILS
# =============================================================================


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


def _get_xyz_from_ra_dec(ra, dec, cosmo, redshift):

    ra = np.deg2rad(ra)
    dec = np.deg2rad(dec)

    chi = cosmo.comoving_distance(redshift) * cosmo.h

    x = chi * np.cos(dec) * np.cos(ra)
    y = chi * np.cos(dec) * np.sin(ra)
    z = chi * np.sin(dec)

    return np.column_stack((x, y, z))


def _get_ra_dec_redshift_from_xyz(*, x, y, z, cosmo, redshift_max=1.0):

    # ------------------------------------------------------------
    # 1. Comoving distance chi [Mpc/h]
    # ------------------------------------------------------------
    xyz = np.column_stack((x, y, z))
    chi = np.linalg.norm(xyz, axis=1)

    # ------------------------------------------------------------
    # 2. RA
    # ------------------------------------------------------------

    ra = np.arctan2(xyz[:, 1], xyz[:, 0])

    # Convert [-pi, pi] -> [0, 2pi]
    ra = ra % (2.0 * np.pi)

    # radians -> degrees
    ra = np.rad2deg(ra)

    # ------------------------------------------------------------
    # 3. DEC
    # ------------------------------------------------------------

    dec = np.arcsin(np.clip(xyz[:, 2] / chi, -1.0, 1.0))

    dec = np.rad2deg(dec)

    # ------------------------------------------------------------
    # 4. chi -> redshift
    # ------------------------------------------------------------

    # Redshift range sufficiently large
    z_grid = np.linspace(0.0, redshift_max, 10000)

    # Astropy gives Mpc, multiply by h -> Mpc/h
    chi_grid = cosmo.comoving_distance(z_grid) * cosmo.h

    chi_to_z = interp1d(
        chi_grid,
        z_grid,
        kind="cubic",
        bounds_error=True,
    )

    redshift = chi_to_z(chi)

    return np.column_stack((ra, dec, redshift))
