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
from abc import ABC, abstractmethod
import pickle
import warnings
import pathlib


import attrs

from astropy import units as u
from astropy.cosmology import FLRW

import numpy as np

from scipy.interpolate import interp1d

import pandas as pd

from .plots import CataloguePlotter, BoxPlotter
from ...utils import format_outputs, validators

# =============================================================================
# CATALOGUE
# =============================================================================


@attrs.define(repr=False)
class Cosmology(ABC):

    """
    Abstract base class for cosmological models used in redshift-space
    distortion (RSD) calculations.

    This class defines a minimal interface to compute cosmology-dependent
    quantities such as the expansion factor, Hubble parameter, and density
    parameters. It is designed to be compatible with external cosmology
    backends (e.g., Astropy cosmology objects) while providing convenient
    helpers for RSD applications.

    Parameters
    ----------
    _cosmo : object
        Underlying cosmology object (e.g., an Astropy cosmology instance).
        This object is used internally by subclasses to implement the
        cosmological functions.

    Attributes
    ----------
    a : float or ndarray
        Scale factor corresponding to the input redshift(s), defined as
        ``a = 1 / (1 + z)``.
    Om0 : float
        Matter density parameter at z = 0.
    Omrad : float
        Radiation density parameter at z = 0.
    Oml : float
        Dark energy density parameter at z = 0.
    h : float
        Dimensionless Hubble parameter defined as ``h = H0 / 100``.

    Methods
    -------
    omega_matter()
        Return the matter density parameter at z = 0.
    omega_rad()
        Return the radiation density parameter at z = 0.
    omega_lambda()
        Return the dark energy density parameter at z = 0.
    big_h(z)
        Return the Hubble parameter H(z) in units of km/s/Mpc.
    H(z)
        Alias for ``big_h(z)``.
    little_h()
        Return the dimensionless Hubble parameter ``h = H0 / 100``.
    rsd_factor()
        Compute the conversion factor for redshift-space distortions:
        ``1 / (a * H(z))``. This converts line-of-sight peculiar velocities
        (in km/s) into comoving distance shifts (in Mpc).
    rsd_factor_mpc_h()
        Same as ``rsd_factor`` but expressed in units of Mpc/h by multiplying
        by ``h``.

    Notes
    -----
    - The class assumes a homogeneous and isotropic cosmology.
    - The Hubble parameter is expected in units of km/s/Mpc.
    - The RSD factor is typically used in the transformation:
      ``s = r + v_los / (a * H(z))``.
    - Subclasses must implement the cosmological model by defining the
      abstract methods.

    Examples
    --------
    >>> cosmo = MyCosmologySubclass(cosmo_obj, redshift=0.5)
    >>> cosmo.a
    0.6666666666666666
    >>> cosmo.H(0.5)
    97.0  # example value in km/s/Mpc
    >>> cosmo.rsd_factor()
    0.015  # example value in Mpc / (km/s)

    """
    _cosmo:object = attrs.field()


    
    @property
    def Om0(self):
        return self.omega_matter()
    
    @property
    def Omrad(self):
        return self.omega_rad()
    
    @property
    def Oml(self):
        return self.omega_lambda()
    
    @property
    def h(self):
        return self.little_h()


    @abstractmethod
    def omega_matter(self):
        pass


    @abstractmethod
    def omega_rad(self):
        pass

    @abstractmethod
    def omega_lambda(self):
        pass

    @abstractmethod
    def big_h(self, redshift):
        pass

    H = big_h

    @abstractmethod
    def comoving_distance(self, redshift):
        pass

    def little_h(self):
        return self.big_h(redshift=0) / 100.0

    def rsd_factor(self, redshift):
        return 1.0 / (self.a(redshift) * self.big_h(redshift = redshift))
    
    def rsd_factor_mpc_h(self, redshift):
        return self.h * self.rsd_factor(redshift=redshift)
    
    def a(self, redshift):
        return 1 / (1 + redshift)

    def __repr__(self):
        return format_outputs.repr(self_class=self)


# =============================================================================
# ASTROPY COSMO
# =============================================================================


@attrs.define(repr=False)
class AstropyCosmology(Cosmology):

    """
    Wrapper around an Astropy cosmology object.

    Parameters
    ----------
    _cosmo : astropy.cosmology.FLRW
        Astropy cosmology instance.
    """

    _cosmo: FLRW | dict = attrs.field()

    @_cosmo.validator
    def _validate_cosmo(self, attribute, value):
        if not isinstance(value, FLRW):
            raise TypeError(
                "_cosmo must be an astropy.cosmology.FLRW instance or dict"
            )

    def omega_matter(self):
        """
        Matter density parameter at z=0.
        """
        return self._cosmo.Om0

    def omega_rad(self):
        """
        Radiation density parameter at z=0.
        """

        # Some cosmologies may not define Ogamma0
        if hasattr(self._cosmo, "Ogamma0"):
            return self._cosmo.Ogamma0

        return 0.0

    def omega_lambda(self):
        """
        Dark energy density parameter at z=0.
        """

        # Flat cosmology
        if hasattr(self._cosmo, "Ode0"):
            return self._cosmo.Ode0

        return 1.0 - self.omega_matter() - self.omega_rad()

    def big_h(self, redshift):
        """
        Hubble parameter H(z) in km/s/Mpc.
        """

        return self._cosmo.H(redshift).to(
            u.km / u.s / u.Mpc
        )

    H = big_h

    def little_h(self):
        return self._cosmo.h
    
    def comoving_distance(self, redshift):
        return self._cosmo.comoving_distance(redshift).value * self.h





# =============================================================================
# CATALOGUE
# =============================================================================


# @attrs.define
# class Catalogue(ABC):

#     _data: str | pathlib.Path | pd.DataFrame = attrs.field()

#     _signature_cosmo: object =attrs.field(default=FlatLambdaCDM(H0=70, Om0=0.3))
#     _cosmo: AstropyCosmology = attrs.field(
#         init=False,
#         default=attrs.Factory(
#             lambda self: AstropyCosmology(
#                 cosmo=self._signature_cosmo
#                 ),
#                 takes_self=True
#                 )
#             )
#     _name:str = attrs.field()
#     _column_mapping:dict = attrs.field()

#     def __repr__(self):
#         return format_outputs.repr(self_class=self)

#     def __attrs_post_init__(self):
#         for value in ["x","y","z"]:
#             if value not in list(self._column_mapping.values()):
#                 raise AttributeError(f"Missing mandatory value {value}")


#     def _read_catalogue(self, **kwargs):
#         if isinstance(self._data, pd.DataFrame):
#             return self._data.copy()
#         elif isinstance(self._data, str | pathlib.Path):
#             return pd.read_table(self._data, **kwargs, header=None)
#         else:
#             raise AttributeError(
#                 "Invalid data attribute"
#             )




#     def to_txt(
#         self,
#         chunksize,
#         output_path,
#         **read_kwargs):


#         with open(output_path, "w") as f:
#             for chunk in self._read_catalogue(chunksize=chunksize, **read_kwargs):
#                 chunk_ = chunk[list(self._column_mapping.keys())]
#                 chunk_.columns = list(self._column_mapping.values())

#                 chunk_.to_csv(f, sep=" ", index=False, header=False)







#     def to_box(
#         self,
#         size:float|str,
#         xyz:list=None,
#         v_xyz:list=None,
#         mass:list=None,
#         extra:list=None,
#         **read_kwargs
#         ):

#         if isinstance(size, str):
#             if size!="infer":
#                 raise ValueError("Not valid size attribute")

#         data = self._read_catalogue(**read_kwargs)
#         data


#         return Box(
#             size=size,
#             x=data[xyz].to_numpy()[:,0],
#             y=data[xyz].to_numpy()[:,1],
#             z=data[xyz].to_numpy()[:,2],

#             vx=data[v_xyz].to_numpy(

#                 )[:,0] if v_xyz is not None else None,
#             vy=data[v_xyz].to_numpy(

#                 )[:,1] if v_xyz is not None else None,
#             vz=data[v_xyz].to_numpy(

#                 )[:,2] if v_xyz is not None else None,

#             mass=data[mass] if mass is not None else None,

#             cosmo=self._cosmo,

#             name=self._name,

#             extra=data[extra] if extra is not None else None
#         )



@attrs.define
class Catalogue(ABC):
    _data:pd.DataFrame = attrs.field()

    _name:str = attrs.field()
    
    _cosmo: Cosmology = attrs.field()
    
    plot:CataloguePlotter = attrs.field(
        init=False,
        default=attrs.Factory(CataloguePlotter, takes_self=True)
    )
    
    

    def __repr__(self):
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
        return self._data.copy()
    @property
    def cosmo(self):
        return self._cosmo
    @property
    def name(self):
        return self._name

    def __repr__(self):
        return format_outputs.repr(self_class=self)
    
    def copy(self, **kwargs):
        
        class_dict = attrs.asdict(self, recurse=False)
        class_dict = {key.strip("_"):value for key,value in class_dict.items()}
        
        class_dict.update(**kwargs)
        
        cls = type(self)

        return cls(**class_dict)

    @property
    def xyz_(self):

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
                    redshift=self._data.redshift.to_numpy(dtype=np.float64)
                    )
        else:
            data_ = self._data[conversion_variables].to_numpy()
            
        return data_


        
    def ra_dec_redshift_(self, redshift_max=1.0):
        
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
                    redshift_max=redshift_max
                )
        else:
            data_ = self._data[conversion_variables].to_numpy()
            
        return data_




    def to_box(
        self,
        size:float|str,
        xyz:list=None,
        v_xyz:list=None,
        mass:list=None,
        **extra_kwargs
        ):

        if isinstance(size, str):
            if size!="infer":
                raise ValueError("Not valid size attribute")

        extra_ = {}
        for key in extra_kwargs:
            if key in self._data.columns:
                extra_[key] = self._data[key].to_numpy()
            else:
                raise ValueError(
                    f"{key} not available as input parameter!"
                )


        return Box(
            size=size,
            x=self._data[xyz].to_numpy()[:,0],
            y=self._data[xyz].to_numpy()[:,1],
            z=self._data[xyz].to_numpy()[:,2],

            vx=self._data[v_xyz].to_numpy(

                )[:,0] if v_xyz is not None else None,
            vy=self._data[v_xyz].to_numpy(

                )[:,1] if v_xyz is not None else None,
            vz=self._data[v_xyz].to_numpy(

                )[:,2] if v_xyz is not None else None,

            mass=self._data[mass] if mass is not None else None,

            cosmo=self._cosmo,

            name=self._name,

            extra=(format_outputs.Namespace(**extra_) if extra_ else None)
        )
    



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
            f"Value must be a list or an astropy Quantity, got {type(value)}")
    return converter



@attrs.define
class Box:

    _size: float | str = attrs.field()

    # mandatory
    _x: u = attrs.field(converter=_array_with_unit(u.Mpc))
    _y: u = attrs.field(converter=_array_with_unit(u.Mpc))
    _z: u = attrs.field(converter=_array_with_unit(u.Mpc))

    # optional standard fields
    _vx: u = attrs.field(converter=_array_with_unit(u.km/u.s))
    _vy: u = attrs.field(converter=_array_with_unit(u.km/u.s))
    _vz: u = attrs.field(converter=_array_with_unit(u.km/u.s))

    _mass: u = attrs.field(converter=_array_with_unit(u.Msun))

    _cosmo: AstropyCosmology = attrs.field(default=None)

    _name: str = attrs.field(default="default")

    # arbitrary extra properties
    _extra: format_outputs.Namespace | None = attrs.field(default=None)
    
    plot:BoxPlotter = attrs.field(
        init=False,
        default=attrs.Factory(BoxPlotter, takes_self=True)
    )


    @property
    def size(self):
        return self._size if isinstance(self._size, float) else self.max_ - self.min_
    @property
    def x(self):
        return self._x
    @property
    def y(self):
        return self._y
    @property
    def z(self):
        return self._z
    @property
    def vx(self):
        return self._vx
    @property
    def vy(self):
        return self._vy
    @property
    def vz(self):
        return self._vz
    @property
    def mass(self):
        return self._mass
    @property
    def extra(self):
        return self._extra
    @property
    def cosmo(self):
        return self._cosmo
    @property
    def name(self):
        return self._name

    
    def __repr__(self):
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
                np.array_equal(self.mass, other.mass),
            ]
        )
    
    @property
    def arr_(self):
        """
        View without units.
        """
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

        if mpc_h==True:
            z_ = self.arr_.z+ self.cosmo.rsd_factor_mpc_h(
                redshift=redshift).value*self.arr_.vz
        else:
            z_ = self.arr_.z+ self.cosmo.rsd_factor(
                redshift=redshift).value*self.arr_.vz

        z_ = _add_z_shifted_periodicity(
            z_shifted=z_, min_=self.min_, max_=self.max_, boxsize=self.size)
        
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

    return np.column_stack((x,y,z))


def _get_ra_dec_redshift_from_xyz(*, x, y ,z, cosmo, redshift_max=1.0):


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

    dec = np.arcsin(
        np.clip(xyz[:, 2] / chi, -1.0, 1.0)
    )

    dec = np.rad2deg(dec)

    # ------------------------------------------------------------
    # 4. chi -> redshift
    # ------------------------------------------------------------

    # Redshift range sufficiently large
    z_grid = np.linspace(0.0, redshift_max, 10000)


    # Astropy gives Mpc, multiply by h -> Mpc/h
    chi_grid = cosmo.comoving_distance(z_grid) * cosmo.h

    try:
        chi_to_z = interp1d(
            chi_grid,
            z_grid,
            kind="cubic",
            bounds_error=True,
        )
    except ValueError as e:
        raise ValueError(
            "Could not construct the chi-to-z interpolation. "
            "Please increase redshift_max"
        ) from e
        

    redshift = chi_to_z(chi)

    return np.column_stack((ra, dec, redshift))