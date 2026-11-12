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

"""Bins module."""


# =============================================================================
# IMPORTS
# =============================================================================

from collections.abc import Iterable


import attrs

import numpy as np


from ..utils import format_outputs, validators




# =============================================================================
# METHODS
# =============================================================================

def _to_array(value):
    """Convert to np.ndarray, preserving None."""
    return None if value is None else np.asarray(value)


def _is_1d(instance, attribute, value):
    if value is not None and value.ndim != 1:
        raise TypeError(
            f"{attribute.name!r} must be 1D, got ndim={value.ndim}."
        )



@attrs.define
class BinArray:
    values: np.ndarray | None = attrs.field(
        default=None,
        converter=_to_array,
        validator=[validators.attrs_validator, _is_1d],
    )

    @property
    def mids(self):
        return 0.5 * (self.values[1:] + self.values[:-1])
    
    @property
    def diff(self):
        return np.diff(self.values)

    def __array__(self, dtype=None):
        return np.asarray(self.values, dtype=dtype)

    def __getitem__(self, item):
        return self.values[item]

    def __len__(self):
        return len(self.values) if self.values is not None else 0

    def __repr__(self):
        return repr(self.values)

    def __eq__(self, other):
        if not isinstance(other, BinArray):
            return NotImplemented
        if self.values is None or other.values is None:
            return self.values is None and other.values is None
        return np.array_equal(self.values, other.values)
    
    
def bin_array_converter(value):
    """Preserve value as None an only transform if value is not None."""
    return None if value is None else BinArray(value)


@attrs.define
class BinsProperties:
    """Notice that this binning might have different sizes for each property
    """
    _radius:BinArray | None = attrs.field(
        validator=validators.attrs_validator, default=None)
    _denv:BinArray | None = attrs.field(
        validator=validators.attrs_validator, default=None)
    _velocity:BinArray | None = attrs.field(
        validator=validators.attrs_validator, default=None)
    _ellipticity:BinArray | None = attrs.field(
        validator=validators.attrs_validator, default=None)

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    @property
    def to_dict(self):
        """Initialized bins only, keyed by property name (without '_')."""
        return {
            field.alias: getattr(self, field.name)
            for field in attrs.fields(type(self))
            if getattr(self, field.name) is not None
        }


    @property
    def radius(self):
        return self._radius
    @property
    def denv(self):
        return self._denv
    @property
    def velocity(self):
        return self._velocity
    @property
    def ellipticity(self):
        return self._ellipticity



_optional_bin_pair = attrs.validators.optional(
    attrs.validators.deep_iterable(
        member_validator=attrs.validators.instance_of(BinArray),
        iterable_validator=attrs.validators.and_(
            attrs.validators.instance_of((tuple, list)),
            attrs.validators.min_len(2),
            attrs.validators.max_len(2),
        ),
    )
)


@attrs.define
class BinsScheeme:

    _radial_bins:BinArray | None = attrs.field(
        default=None, validator=validators.attrs_validator)
    _mu_s_bins:tuple | list | None = attrs.field(
        default=None, validator=_optional_bin_pair)
    _sigma_pi_bins:tuple | list | None = attrs.field(
        default=None, validator=_optional_bin_pair)
    _vsf_bins:BinArray | None = attrs.field(
        default=None, validator=validators.attrs_validator)
    _vef_bins:BinArray | None = attrs.field(
        default=None, validator=validators.attrs_validator)


    @property
    def radial_bins(self):
        return self._radial_bins
    @property
    def mu_s_bins(self):
        return self._mu_s_bins
    @property
    def sigma_pi_bins(self):
        return self._sigma_pi_bins
    @property
    def vsf_bins(self):
        return self._vsf_bins
    @property
    def vef_bins(self):
        return self._vef_bins

    # ── radial: spherical shells ─────────────────────────────────────────────
    @property
    def radial_volume(self):
        """Shell volumes, shape (n_r,): 4/3 pi (r_{i+1}^3 - r_i^3)."""
        if self._radial_bins is None:
            return None
        r = np.asarray(self._radial_bins)
        return (4 / 3) * np.pi * np.diff(r**3)

    def rv_radial_volume(self, radius):
        """Shell volumes scaled by each void radius**3, summed over voids."""
        if self._radial_bins is None:
            return None
        radius = np.asarray(radius)
        return np.sum(radius[:, None]**3 * self.radial_volume[None, :], axis=0)

    # ── (mu, s): spherical volume ────────────────────────────────────────────
    @property
    def mu_s_volume(self):
        """Volumes, shape (n_mu, n_s): 2/3 pi dmu (s_{j+1}^3 - s_j^3)."""
        if self._mu_s_bins is None:
            return None
        mu, s = (np.asarray(b) for b in self._mu_s_bins)
        return (2 / 3) * np.pi * np.outer(np.diff(mu), np.diff(s**3))

    def rv_mu_s_volume(self, radius):
        """(mu, s) volumes scaled by each void radius**3, summed over voids."""
        if self._mu_s_bins is None:
            return None
        radius = np.asarray(radius)
        return np.sum(
            radius[:, None, None]**3 * self.mu_s_volume[None, :, :], axis=0
        )

    # ── (sigma, pi): cylindrical volume ──────────────────────────────────────
    @property
    def sigma_pi_volume(self):
        """Volumes, shape (n_sigma, n_pi): 2 pi (sigma_{i+1}^2 - sigma_i^2) dpi."""
        if self._sigma_pi_bins is None:
            return None
        sigma, pi = (np.asarray(b) for b in self._sigma_pi_bins)
        return 2 * np.pi * np.outer(np.diff(sigma**2), np.diff(pi))

    def rv_sigma_pi_volume(self, radius):
        """(sigma, pi) volumes scaled by each void radius**3, summed over voids."""
        if self._sigma_pi_bins is None:
            return None
        radius = np.asarray(radius)
        return np.sum(
            radius[:, None, None]**3 * self.sigma_pi_volume[None, :, :], axis=0
        )



    
    def __repr__(self):
        return format_outputs.repr(self_class=self)