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


def _at_least_two_edges(instance, attribute, value):
    if value is not None:
        validators.is_iterable_of_min_size(value, min_size=2)


@attrs.define
class BinArray:
    """Bin edges: any 1D iterable of at least 2 numbers (n edges, n-1 bins).

    The bins taken by the code accept any such iterable (list, tuple, array
    or ``BinArray``) and convert it to a ``BinArray``.
    """

    values: np.ndarray | None = attrs.field(
        default=None,
        converter=_to_array,
        validator=[validators.attrs_validator, _is_1d, _at_least_two_edges],
    )

    @property
    def mids(self):
        """Midpoints of the bins."""
        return 0.5 * (self.values[1:] + self.values[:-1])

    @property
    def diff(self):
        """Widths of the bins."""
        return np.diff(self.values)

    def __array__(self, dtype=None):
        """Return the edges as a numpy array."""
        return np.asarray(self.values, dtype=dtype)

    def __getitem__(self, item):
        """Return the edge(s) at ``item``."""
        return self.values[item]

    def __len__(self):
        """Return the number of elements."""
        return len(self.values) if self.values is not None else 0

    def __repr__(self):
        """Return the string representation."""
        return repr(self.values)

    def __eq__(self, other):
        """Compare the edges with those of another ``BinArray``."""
        if not isinstance(other, BinArray):
            return NotImplemented
        if self.values is None or other.values is None:
            return self.values is None and other.values is None
        return np.array_equal(self.values, other.values)


def bin_array_converter(value):
    """Preserve value as None an only transform if value is not None."""
    return None if value is None else BinArray(value)


def bin_pair_converter(value):
    """Convert each element of a pair of bins to ``BinArray``.

    Anything else (``None``, a single array, a non pair) is left as it is,
    for the validator to report it.
    """
    if isinstance(value, (tuple, list)):
        return type(value)(bin_array_converter(v) for v in value)
    return value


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
    """Collection of the bins used by the void statistics.

    Parameters
    ----------
    radial_bins : array_like, optional
        Radial bin edges (spherical shells).
    mu_s_bins : tuple or list of two array_like, optional
        Bin edges in (mu, s).
    sigma_pi_bins : tuple or list of two array_like, optional
        Bin edges in (sigma, pi).
    vsf_bins : array_like, optional
        Bin edges for the void size function.
    vef_bins : array_like, optional
        Bin edges for the void environment function.
    """

    _radial_bins: BinArray | None = attrs.field(
        default=None,
        converter=bin_array_converter,
        validator=validators.attrs_validator,
    )
    _mu_s_bins: tuple | list | None = attrs.field(
        default=None,
        converter=bin_pair_converter,
        validator=_optional_bin_pair,
    )
    _sigma_pi_bins: tuple | list | None = attrs.field(
        default=None,
        converter=bin_pair_converter,
        validator=_optional_bin_pair,
    )
    _vsf_bins: BinArray | None = attrs.field(
        default=None,
        converter=bin_array_converter,
        validator=validators.attrs_validator,
    )
    _vef_bins: BinArray | None = attrs.field(
        default=None,
        converter=bin_array_converter,
        validator=validators.attrs_validator,
    )

    @property
    def radial_bins(self):
        """Return the ``radial_bins`` attribute."""
        return self._radial_bins

    @property
    def mu_s_bins(self):
        """Return the ``mu_s_bins`` attribute."""
        return self._mu_s_bins

    @property
    def sigma_pi_bins(self):
        """Return the ``sigma_pi_bins`` attribute."""
        return self._sigma_pi_bins

    @property
    def vsf_bins(self):
        """Return the ``vsf_bins`` attribute."""
        return self._vsf_bins

    @property
    def vef_bins(self):
        """Return the ``vef_bins`` attribute."""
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
        return np.sum(
            radius[:, None] ** 3 * self.radial_volume[None, :], axis=0
        )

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
            radius[:, None, None] ** 3 * self.mu_s_volume[None, :, :], axis=0
        )

    # ── (sigma, pi): cylindrical volume ──────────────────────────────────────
    @property
    def sigma_pi_volume(self):
        """Volumes, shape (n_sigma, n_pi).

        ``2 pi (sigma_{i+1}^2 - sigma_i^2) dpi``.
        """
        if self._sigma_pi_bins is None:
            return None
        sigma, pi = (np.asarray(b) for b in self._sigma_pi_bins)
        return 2 * np.pi * np.outer(np.diff(sigma**2), np.diff(pi))

    def rv_sigma_pi_volume(self, radius):
        """(sigma, pi) volumes scaled by each void radius**3, summed."""
        if self._sigma_pi_bins is None:
            return None
        radius = np.asarray(radius)
        return np.sum(
            radius[:, None, None] ** 3 * self.sigma_pi_volume[None, :, :],
            axis=0,
        )

    def __repr__(self):
        """Return the string representation."""
        return format_outputs.repr(self_class=self)
