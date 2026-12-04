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

"""VFTKCosmology Module."""

# =============================================================================
# IMPORTS
# =============================================================================


from abc import ABC, abstractmethod

from astropy import units as u
from astropy.cosmology import FLRW, FlatLambdaCDM, LambdaCDM

import attrs

from colossus.cosmology import cosmology

from ...utils import format_outputs

# =============================================================================
# INTERNAL: Abstract base
# =============================================================================


@attrs.define(repr=False)
class _Cosmology(ABC):
    """Internal ABC — not part of the public API."""

    _cosmo: object = attrs.field()

    @property
    def Om0(self):  # noqa: N802
        return self.omega_matter()

    @property
    def Omrad(self):  # noqa: N802
        return self.omega_rad()

    @property
    def Oml(self):  # noqa: N802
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
        return 1.0 / (self.a(redshift) * self.big_h(redshift=redshift))

    def rsd_factor_mpc_h(self, redshift):
        return self.h * self.rsd_factor(redshift=redshift)

    def a(self, redshift):
        return 1 / (1 + redshift)


# =============================================================================
# INTERNAL: Colossus backend
# =============================================================================


@attrs.define(repr=False)
class _ColossusCosmology(_Cosmology):

    _cosmo: object = attrs.field()

    @_cosmo.validator
    def _validate_cosmo(self, attribute, value):
        if not isinstance(value, cosmology.Cosmology):
            raise TypeError(
                f"_cosmo must be a colossus.cosmology.cosmology.Cosmology "
                f"instance, got {type(value).__name__!r}."
            )

    @classmethod
    def from_dict(cls, cosmo_params: dict, name: str = "custom", **kwargs):
        return cls(cosmo=cosmology.setCosmology(name, cosmo_params))

    def omega_matter(self):
        return self._cosmo.Om0

    def omega_rad(self):
        for attr in ("Ogamma0", "Or0", "Omr0"):
            value = getattr(self._cosmo, attr, None)
            if value is not None:
                return float(value)
        return 0.0

    def omega_lambda(self):
        return self._cosmo.Ode0

    def big_h(self, redshift):
        return self._cosmo.Hz(redshift)

    H = big_h

    def little_h(self):
        return self._cosmo.h

    def comoving_distance(self, redshift):
        return self._cosmo.comovingDistance(redshift)

    # Colossus-specific extras (accessible via VFTKCosmology.__getattr__)
    @property
    def sigma8(self) -> float:
        return self._cosmo.sigma8

    @property
    def ns(self) -> float:
        return self._cosmo.ns

    @property
    def Ob0(self) -> float:  # noqa: N802
        return self._cosmo.Ob0


# =============================================================================
# INTERNAL: Astropy backend
# =============================================================================


@attrs.define(repr=False)
class _AstropyCosmology(_Cosmology):

    _cosmo: FLRW = attrs.field()

    @_cosmo.validator
    def _validate_cosmo(self, attribute, value):
        if not isinstance(value, FLRW):
            raise TypeError(
                f"_cosmo must be an astropy.cosmology.FLRW instance, "
                f"got {type(value).__name__!r}."
            )

    @classmethod
    def from_dict(cls, cosmo_params: dict, **kwargs):
        """Build an Astropy LambdaCDM from a VFTK-style param dict.

        Note: sigma8 and ns are power-spectrum parameters not used by
        Astropy's background cosmology and are silently ignored.
        """
        h0 = cosmo_params["H0"]
        om0 = cosmo_params["Om0"]
        ob0 = cosmo_params.get("Ob0", None)

        if "Ode0" in cosmo_params:
            flrw = LambdaCDM(
                H0=h0, Om0=om0, Ode0=cosmo_params["Ode0"], Ob0=ob0
            )
        else:
            flrw = FlatLambdaCDM(H0=h0, Om0=om0, Ob0=ob0)

        return cls(cosmo=flrw)

    def omega_matter(self):
        return self._cosmo.Om0

    def omega_rad(self):
        if hasattr(self._cosmo, "Ogamma0"):
            return self._cosmo.Ogamma0
        return 0.0

    def omega_lambda(self):
        if hasattr(self._cosmo, "Ode0"):
            return self._cosmo.Ode0
        return 1.0 - self.omega_matter() - self.omega_rad()

    def big_h(self, redshift):
        # Return plain float (consistent with Colossus backend)
        return self._cosmo.H(redshift).to(u.km / u.s / u.Mpc).value

    H = big_h

    def little_h(self):
        return self._cosmo.h

    def comoving_distance(self, redshift):
        return self._cosmo.comoving_distance(redshift).value * self.h


# =============================================================================
# PUBLIC API
# =============================================================================

_BACKENDS = {
    "colossus": _ColossusCosmology,
    "astropy": _AstropyCosmology,
}


@attrs.define(repr=False)
class VFTKCosmology:
    """Unified cosmology interface for VFTK.

    A single object that wraps different cosmological backends (Colossus by
    default, Astropy as an alternative) under an identical API.  The active
    backend is an internal implementation detail; the caller only interacts
    with this class.

    Parameters
    ----------
    _backend : _Cosmology
        Internal backend instance.  Do not pass this directly; use one of the
        class methods below.

    Class methods
    -------------
    from_dict(cosmo_params, backend='colossus', name='custom')
        Primary constructor.  Accepts a plain parameter dict and an optional
        backend name.
    from_colossus(cosmo)
        Wrap an already-constructed Colossus cosmology object.
    from_astropy(cosmo)
        Wrap an already-constructed Astropy FLRW object.

    Attributes
    ----------
    Om0, Omrad, Oml, h : float
        Standard density parameters and dimensionless Hubble constant.
    backend_name : str
        Name of the active backend (``'colossus'`` or ``'astropy'``).

    Notes
    -----
    Backend-specific attributes (e.g. ``sigma8``, ``ns``, ``Ob0`` from the
    Colossus backend) are transparently accessible via ``__getattr__``; they
    raise ``AttributeError`` when the active backend does not provide them.

    Examples
    --------
    >>> cosmo_params = {
    ...     'Om0': 0.285, 'Ode0': 0.715, 'H0': 69.5,
    ...     'sigma8': 0.828, 'ns': 0.9632, 'Ob0': 0.045,
    ... }
    >>> cosmo = VFTKCosmology.from_dict(cosmo_params)          # Colossus
    >>> cosmo = VFTKCosmology.from_dict(cosmo_params, backend='astropy')
    >>> cosmo.H(0.5)
    >>> cosmo.rsd_factor(0.5)
    >>> cosmo.sigma8  # Colossus only; AttributeError with Astropy
    >>> cosmo.backend_name
    'colossus'
    """

    _backend: _Cosmology = attrs.field()

    @_backend.validator
    def _validate_backend(self, attribute, value):
        if not isinstance(value, _Cosmology):
            raise TypeError(
                f"_backend must be a _Cosmology instance, "
                f"got {type(value).__name__!r}. "
                f"Use VFTKCosmology.from_dict() or another class method."
            )

    # ------------------------------------------------------------------
    # Constructors
    # ------------------------------------------------------------------

    @classmethod
    def from_dict(
        cls,
        cosmo_params: dict,
        backend: str = "colossus",
        name: str = "custom",
    ):
        """Create a VFTKCosmology from a parameter dictionary.

        Parameters
        ----------
        cosmo_params : dict
            Cosmological parameters.  Supported keys:
            ``Om0``, ``Ode0``, ``H0``, ``sigma8``, ``ns``, ``Ob0``.
            ``sigma8`` and ``ns`` are ignored by the Astropy backend.
        backend : {'colossus', 'astropy'}, optional
            Backend to use.  Defaults to ``'colossus'``.
        name : str, optional
            Label used to register the cosmology with Colossus.
            Ignored by the Astropy backend.
        """
        if backend not in _BACKENDS:
            raise ValueError(
                f"Unknown backend {backend!r}. "
                f"Valid options: {list(_BACKENDS)}"
            )
        b = _BACKENDS[backend].from_dict(cosmo_params, name=name)
        return cls(backend=b)

    @classmethod
    def from_colossus(cls, cosmo):
        """Wrap an existing Colossus cosmology object."""
        return cls(backend=_ColossusCosmology(cosmo=cosmo))

    @classmethod
    def from_astropy(cls, cosmo: FLRW):
        """Wrap an existing Astropy FLRW object."""
        return cls(backend=_AstropyCosmology(cosmo=cosmo))

    # ------------------------------------------------------------------
    # Backend introspection
    # ------------------------------------------------------------------

    @property
    def backend_name(self) -> str:
        """Name of the active backend (``'colossus'`` or ``'astropy'``)."""
        inverse = {v: k for k, v in _BACKENDS.items()}
        return inverse.get(type(self._backend), type(self._backend).__name__)

    # ------------------------------------------------------------------
    # Standard properties
    # ------------------------------------------------------------------

    @property
    def Om0(self):  # noqa: N802
        """Matter density parameter at redshift zero."""
        return self._backend.Om0

    @property
    def Omrad(self):  # noqa: N802
        """Radiation density parameter at redshift zero."""
        return self._backend.Omrad

    @property
    def Oml(self):  # noqa: N802
        """Dark energy density parameter at redshift zero."""
        return self._backend.Oml

    @property
    def h(self):
        """Dimensionless Hubble parameter, ``H0 / 100``."""
        return self._backend.h

    # ------------------------------------------------------------------
    # Interface methods
    # ------------------------------------------------------------------

    def omega_matter(self):
        """Return the matter density parameter at redshift zero."""
        return self._backend.omega_matter()

    def omega_rad(self):
        """Return the radiation density parameter at redshift zero."""
        return self._backend.omega_rad()

    def omega_lambda(self):
        """Return the dark energy density parameter at redshift zero."""
        return self._backend.omega_lambda()

    def big_h(self, redshift):
        """Return the Hubble parameter at the given redshift.

        Parameters
        ----------
        redshift : float or array_like
            Redshift at which to evaluate the Hubble parameter.

        Returns
        -------
        float or numpy.ndarray
            Hubble parameter H(z) in km/s/Mpc.
        """
        return self._backend.big_h(redshift)

    H = big_h

    def little_h(self):
        """Return the dimensionless Hubble parameter, ``H0 / 100``."""
        return self._backend.little_h()

    def rsd_factor(self, redshift):
        """Return the redshift-space distortion factor ``1 / (a H(z))``.

        Multiplying a line-of-sight peculiar velocity by this factor gives
        the corresponding displacement in redshift space.

        Parameters
        ----------
        redshift : float or array_like
            Redshift at which to evaluate the factor.

        Returns
        -------
        float or numpy.ndarray
            The factor ``1 / (a(z) H(z))``.
        """
        return self._backend.rsd_factor(redshift)

    def rsd_factor_mpc_h(self, redshift):
        """Return the redshift-space distortion factor in Mpc/h units.

        Same as :meth:`rsd_factor` multiplied by ``h``.

        Parameters
        ----------
        redshift : float or array_like
            Redshift at which to evaluate the factor.

        Returns
        -------
        float or numpy.ndarray
            The factor ``h / (a(z) H(z))``.
        """
        return self._backend.rsd_factor_mpc_h(redshift)

    def a(self, redshift):
        """Return the scale factor ``1 / (1 + z)``.

        Parameters
        ----------
        redshift : float or array_like
            Redshift.

        Returns
        -------
        float or numpy.ndarray
            Scale factor at the given redshift.
        """
        return self._backend.a(redshift)

    def comoving_distance(self, redshift):
        """Return the comoving distance to the given redshift.

        Parameters
        ----------
        redshift : float or array_like
            Redshift.

        Returns
        -------
        float or numpy.ndarray
            Comoving distance as returned by the active backend (in Mpc/h).
        """
        return self._backend.comoving_distance(redshift)

    # ------------------------------------------------------------------
    # Transparent delegation of backend-specific attributes
    # ------------------------------------------------------------------

    def __getattr__(self, name):
        """Delegate unknown attributes to the backend."""
        # Only called when normal lookup fails (i.e. not Om0, h, etc.)
        # Delegates extras like sigma8, ns, Ob0 to the Colossus backend.
        return getattr(self._backend, name)

    def __repr__(self):
        """Return the string representation."""
        return format_outputs.repr(self_class=self)
