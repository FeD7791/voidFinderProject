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
import warnings


import attrs

from astropy import units as u

import numpy as np

import pandas as pd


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
    _redshift : float or ndarray
        Redshift(s) at which cosmological quantities are evaluated.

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
    _redshift:float = attrs.field()


    @property
    def a(self):
        return 1 / (1 + self._redshift)
    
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
    def big_h(self, z):
        pass

    H = big_h

    def little_h(self):
        return self.big_h(z=0) / 100.0

    def rsd_factor(self):
        return 1.0 / (self.a * self.big_h(z = self._redshift))
    
    def rsd_factor_mpc_h(self):
        return self.h * self.rsd_factor()
    

    def __repr__(self):
        return format_outputs.repr(self_class=self)





@attrs.define
class Catalogue(ABC):
    _data:pd.DataFrame = attrs.field()
    _units:format_outputs.Namespace = attrs.field()
    _cosmology:Cosmology = attrs.field()
    _n_tracers:int = attrs.field(init=False)

    def __attrs_post_init__(self):
        self._n_tracers = self._data.shape[0]


@attrs.define
class Box(Catalogue):

    # mandatory
    _x: np.ndarray = attrs.field()
    _y: np.ndarray = attrs.field()
    _z: np.ndarray = attrs.field()

    _xyz_unit: u = attrs.field()

    # optional standard fields
    _vx: np.ndarray | None = attrs.field(default=None)
    _vy: np.ndarray | None = attrs.field(default=None)
    _vz: np.ndarray | None = attrs.field(default=None)

    _v_xyz_unit: u = attrs.field()

    # arbitrary extra properties
    _extra: format_outputs.Namespace = attrs.field(
        factory=format_outputs.Namespace,
        init=False
        )