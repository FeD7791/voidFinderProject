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

"""Distributions of the numeric properties of a void sample.

They are reached with ``voids.distribution``.

``voids.distribution`` has a fixed set of properties: ``centers``,
``radius``, ``denv``, ``geometry``, ``tracers`` and ``velocity``. Only the
numeric ones (``NumericPropertiesABC``) have a distribution. By default
each one is the property of ``voids.properties_`` with that name (read
when used, so later changes of ``properties_`` are seen); ``set`` replaces
it only here, e.g. ``voids.distribution.set(velocity=Radius(v_modulus))``.

Distributions are normalised by the volume of the sample
(``voids.volume``).

Generic (any numeric property), with the bins of ``voids.distribution``
(``bins``; by default 50 between the min and the max, changed with
``set_bins``)::

    voids.distribution.names                       # with a distribution
    voids.distribution.single("radius")            # dN / (V dx)
    voids.distribution.joint("radius", "denv")     # dN / (V dx dy)
    voids.distribution.grid("radius", "denv", n=4) # {1: idx, ..., 16: idx}

Preset::

    voids.distribution.preset.radius()                  # VSF
    voids.distribution.preset.radius(shot_noise=True)   # + shot noise
    voids.distribution.preset.denv()                    # VEF
    voids.distribution.preset.joint("radius", "denv")   # VSF-VEF

Plots: ``voids.distribution.plot.single / joint / grid`` and
``voids.distribution.plot.preset.radius / denv / joint``.

The recipes on plain values, with an explicit volume, are the functions
``d1``, ``d2`` and ``vsf_vef`` of this module (and
``properties.radius.distribution.vsf`` / ``properties.denv.distribution.vef``
for the VSF / VEF).
"""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

from .properties import plot as properties_plot
from .properties.denv import distribution as denv_distribution
from .properties.denv import plots as denv_plots
from .properties.properties_abc import NumericPropertiesABC, check_volume
from .properties.radius import distribution as radius_distribution
from .properties.radius import plots as radius_plots
from ..binning import BinArray
from ...utils import format_outputs, validators

# =============================================================================
# BINS
# =============================================================================


def _finite_range(prop):
    """(min, max) of the finite values of a numeric property."""
    values = np.asarray(prop, dtype=float)
    return np.nanmin(values), np.nanmax(values)


def make_bins(prop, bins=None, arange=None, linspace=None):
    """Bins of the numeric property ``prop``.

    Bins of the numeric property ``prop`` from exactly one of: the edges
    (``bins``), a bin width (``arange``) or a number of equal bins
    (``linspace``); see ``VoidsDistributions.set_bins``.
    """
    given = [x is not None for x in (bins, arange, linspace)]
    if sum(given) != 1:
        raise ValueError("Give exactly one of: bins, arange or linspace.")
    if bins is not None:
        return BinArray(bins)
    if arange is not None:
        return _arange_bins(prop, arange)
    return _linspace_bins(prop, linspace)


def _linspace_bins(prop, n_bins):
    """``n_bins`` equal bins between min and max.

    The last edge is just above the max so that it falls in the last bin.
    """
    validators.integer_validator(n_bins, name="linspace")
    if n_bins < 1:
        raise ValueError(f"linspace must be >= 1, got {n_bins}")
    lo, hi = _finite_range(prop)
    return BinArray(np.linspace(lo, np.nextafter(hi, np.inf), n_bins + 1))


def _arange_bins(prop, width):
    """Bins of ``width`` from the min; the last edge is above the max."""
    if not width > 0:
        raise ValueError(f"arange must be > 0, got {width}")
    lo, hi = _finite_range(prop)
    n_bins = int(np.floor((hi - lo) / width)) + 1
    return BinArray(lo + width * np.arange(n_bins + 1))


def _log_bins(values, n_bins):
    """``n_bins`` log-spaced bins between the min and the max of ``values``.

    The last edge is just above the max so that it falls in the last bin.
    """
    values = np.asarray(values, dtype=float)
    lo, hi = np.nanmin(values), np.nanmax(values)
    return np.geomspace(lo, np.nextafter(hi, np.inf), n_bins + 1)


# =============================================================================
# ONE PROPERTY
# =============================================================================


def d1(values, bins, volume):
    """Distribution of one property, ``dN / (V dx)``, in the valid bins.

    Parameters
    ----------
    values : array_like
        One value per void.
    bins : iterable
        Bin edges, at least 2.
    volume : float
        Volume of the sample, e.g. ``voids.volume``.

    Returns
    -------
    Namespace
        For the bins with a positive distribution and finite errors:
        ``bins`` (centers), ``dist`` (``log10`` of the distribution),
        ``err_pos`` / ``err_neg`` (Poisson errors, in dex) and ``counts``;
        also ``edges`` (all of them) and ``mask`` (the bins kept).
    """
    bins = BinArray(bins)
    counts, _ = np.histogram(np.asarray(values), bins=bins.values)
    dist = counts / (check_volume(volume) * bins.diff)
    error = dist / np.sqrt(counts)
    err_pos = np.log10(dist + error) - np.log10(dist)
    err_neg = np.log10(dist) - np.log10(dist - error)
    mask = (
        (dist > 0.0)
        & (err_pos > 0.0)
        & (err_neg > 0.0)
        & np.isfinite(dist)
        & np.isfinite(err_pos)
        & np.isfinite(err_neg)
    )
    return format_outputs.Namespace(
        bins=bins.mids[mask],
        dist=np.log10(dist[mask]),
        err_pos=err_pos[mask],
        err_neg=err_neg[mask],
        counts=counts[mask],
        edges=bins.values,
        mask=mask,
    )


# =============================================================================
# TWO PROPERTIES
# =============================================================================


def _d2(x, y, bins_x, bins_y, volume, width_x, width_y):
    """``log10(counts / (V * width_x * width_y))``; NaN in empty cells."""
    bins_x, bins_y = BinArray(bins_x), BinArray(bins_y)
    counts, _, _ = np.histogram2d(
        np.asarray(x), np.asarray(y), bins=[bins_x.values, bins_y.values]
    )
    dist = counts / (
        check_volume(volume) * np.outer(width_x(bins_x), width_y(bins_y))
    )
    return format_outputs.Namespace(
        dist=np.log10(dist, out=np.full_like(dist, np.nan), where=dist > 0),
        counts=counts,
        edges_x=bins_x.values,
        edges_y=bins_y.values,
    )


def _linear_width(bins):
    return bins.diff


def _log10_width(bins):
    return np.diff(np.log10(bins.values))


def d2(x, y, bins_x, bins_y, volume):
    """Joint distribution of two properties, ``dN / (V dx dy)``.

    Parameters
    ----------
    x, y : array_like
        One value per void of each property.
    bins_x, bins_y : iterable
        Bin edges of each property, at least 2.
    volume : float
        Volume of the sample, e.g. ``voids.volume``.

    Returns
    -------
    Namespace
        ``dist``: ``log10`` of the distribution, shape
        ``(len(bins_x) - 1, len(bins_y) - 1)``, NaN in empty cells;
        ``counts`` (same shape); ``edges_x``, ``edges_y``.
    """
    return _d2(x, y, bins_x, bins_y, volume, _linear_width, _linear_width)


def vsf_vef(radius, denv, bins_r, bins_denv, volume):
    """Joint VSF-VEF, ``dN / (V dlog10 R dDelta_env)``.

    Same output as ``d2`` (``x`` is the radius, ``y`` is ``denv``), with
    the radius measured in ``log10``, as in the VSF.
    """
    return _d2(
        radius, denv, bins_r, bins_denv, volume, _log10_width, _linear_width
    )


# =============================================================================
# DISTRIBUTIONS
# =============================================================================


@attrs.define(repr=False, eq=False)
class VoidsDistributions:
    """Distributions of the numeric properties of a void sample.

    Distributions of the numeric properties of a void sample
    (``voids.distribution``); see the module docs.
    """

    #: The properties ``voids.distribution`` has (numeric or not).
    NAMES = ("centers", "radius", "denv", "geometry", "tracers", "velocity")

    _voids: object = attrs.field()
    _set: dict = attrs.field(factory=dict, init=False)
    _bins: dict = attrs.field(factory=dict, init=False)

    def __repr__(self):
        """Return the string representation."""
        return format_outputs.repr(self_class=self)

    # PROPERTIES ==============================================================

    def _property(self, name):
        """The property ``name``, set here or from ``properties_``.

        The property ``name``: the one set here, or that of ``properties_``
        (None if neither).
        """
        if name not in self.NAMES:
            raise KeyError(
                f"{name!r} is not a distribution property: {self.NAMES}."
            )
        if name in self._set:
            return self._set[name]
        return self._voids.properties_.to_dict.get(name)

    def _numeric(self, name):
        """The numeric property ``name`` (validates the user input)."""
        validators.isinstance_of(value=name, obj=str, name="name")
        prop = self._property(name)
        if not isinstance(prop, NumericPropertiesABC):
            raise TypeError(
                f"{name!r} is not numeric: it has no distribution (give it "
                f"one with distribution.set({name}=...))."
            )
        return prop

    @property
    def names(self):
        """Properties with a distribution: numeric, not all NaN."""
        return [
            name
            for name in self.NAMES
            if isinstance(self._property(name), NumericPropertiesABC)
            and np.isfinite(
                np.asarray(self._property(name), dtype=float)
            ).any()
        ]

    def set(self, **properties):  # noqa: A003
        """Set the property of a distribution, only here.

        Set the property of a distribution, only here (``properties_`` is not
        changed), e.g. ``set(velocity=Radius(v_modulus))``.

        Each name must be one of ``NAMES`` and each value a
        ``NumericPropertiesABC`` with one entry per void. Its bins go back
        to the default ones.
        """
        for name, value in properties.items():
            if name not in self.NAMES:
                raise KeyError(
                    f"{name!r} is not a distribution property: {self.NAMES}."
                )
            validators.isinstance_of(
                value=value, obj=NumericPropertiesABC, name=name
            )
            if len(value) != len(self._voids):
                raise ValueError(
                    f"{name!r} has {len(value)} entries but there are "
                    f"{len(self._voids)} voids."
                )
            self._set[name] = value
            self._bins.pop(name, None)

    # BINS ====================================================================

    def _bin(self, name, n_bins=50):
        """Bins of ``name``.

        Bins of ``name``: those set with ``set_bins``, or ``n_bins`` between
        its min and max (the max included).
        """
        prop = self._numeric(name)
        if name in self._bins:
            return self._bins[name]
        return _linspace_bins(prop, n_bins)

    @property
    def bins(self):
        """``Namespace`` with the bins of every property in ``names``."""
        return format_outputs.Namespace(
            **{name: self._bin(name) for name in self.names}
        )

    def set_bins(self, name, bins=None, *, arange=None, linspace=None):
        """Set the bins of ``name``.

        Set the bins of ``name``, with exactly one of: the edges (``bins``), a
        bin width (``arange``) or a number of equal bins between the min and
        the max (``linspace``).
        """
        self._bins[name] = make_bins(
            self._numeric(name), bins, arange, linspace
        )

    # GENERIC =================================================================

    def single(self, name):
        """``dN / (V dx)`` of ``name`` with its bins; see ``d1``."""
        return d1(self._numeric(name), self._bin(name), self._voids.volume)

    def joint(self, name_x, name_y):
        """``dN / (V dx dy)`` of two properties, with their bins (``bins``).

        See ``d2``.
        """
        return d2(
            self._numeric(name_x),
            self._numeric(name_y),
            self._bin(name_x),
            self._bin(name_y),
            self._voids.volume,
        )

    # GRID ====================================================================

    def _grid_edges(self, name_x, name_y, n):
        """Edges of each side of the grid.

        Edges of each side of the grid: ``n`` equal parts from the min to the
        max of the property (the max included).
        """
        validators.integer_validator(n, name="n")
        if n < 1:
            raise ValueError(f"n must be >= 1, got {n}")
        return (
            _linspace_bins(self._numeric(name_x), n),
            _linspace_bins(self._numeric(name_y), n),
        )

    def grid(self, name_x, name_y, n=12):
        """Voids in each cell of a grid on the plane of two properties.

        Each side of the plane (min to max of each property) is divided in
        ``n`` equal parts, giving ``n * n`` cells.

        Returns
        -------
        dict
            ``{key: indices}`` of the voids in each cell. Keys go from 1
            to ``n * n``: the ``name_y`` cells of the first ``name_x``
            cell, then those of the second, ...
        """
        edges_x, edges_y = self._grid_edges(name_x, name_y, n)
        idx_x = self._numeric(name_x).filter_by_bins(edges_x)
        idx_y = self._numeric(name_y).filter_by_bins(edges_y)
        return {
            i * n + j + 1: np.intersect1d(ix, iy)
            for i, ix in enumerate(idx_x)
            for j, iy in enumerate(idx_y)
        }

    # ACCESSORS ===============================================================

    @property
    def preset(self):
        """Preset distributions (``DistributionsPreset``)."""
        return DistributionsPreset(self)

    @property
    def plot(self):
        """Plots of the distributions (``DistributionsPlotter``)."""
        return DistributionsPlotter(self)

    def _filtered(self, voids, index):
        """Distributions of the sample filtered by ``index``.

        The distributions of ``voids``, the sample filtered by ``index``: what
        was set here is filtered too.
        """
        new = VoidsDistributions(voids)
        new._set.update(
            {
                name: prop.filter_by_index(index=index)
                for name, prop in self._set.items()
            }
        )
        new._bins.update(self._bins)
        return new


# =============================================================================
# PRESET
# =============================================================================


@attrs.define(repr=False, eq=False)
class DistributionsPreset:
    """Preset distributions (``voids.distribution.preset``).

    Preset distributions (``voids.distribution.preset``), of the properties of
    ``voids.distribution``.
    """

    _distributions: VoidsDistributions = attrs.field()

    def __repr__(self):
        """Return the string representation."""
        return format_outputs.repr(self_class=self)

    def radius(self, bins=None, n_bins=30, **kwargs):
        """Void size function, ``dN / (V dlog10 R)``.

        ``bins``: radius bin edges; ``None``: ``n_bins`` log-spaced bins
        between the min and the max radius. ``kwargs``: ``shot_noise`` and
        the fit keywords, see ``properties.radius.distribution.vsf``.
        """
        dist = self._distributions
        radius = dist._numeric("radius")
        return radius_distribution.vsf(
            radius,
            _log_bins(radius, n_bins) if bins is None else bins,
            dist._voids.volume,
            **kwargs,
        )

    def denv(self, bins=np.linspace(-1, 1, 20)):
        """Void environment function, ``dN / (V dDelta_env)``.

        See ``properties.denv.distribution.vef``.
        """
        dist = self._distributions
        return denv_distribution.vef(
            dist._numeric("denv"), bins, dist._voids.volume
        )

    def joint(
        self,
        name_x,
        name_y,
        bins_radius=None,
        bins_denv=np.linspace(-1, 1, 20),
        n_bins_radius=30,
    ):
        """Joint VSF-VEF, ``dN / (V dlog10 R dDelta_env)``.

        Joint VSF-VEF, ``dN / (V dlog10 R dDelta_env)``: only for ``("radius",
        "denv")`` or ``("denv", "radius")`` (``name_x`` on the first axis of
        ``dist``). ``bins_radius=None``: ``n_bins_radius`` log-spaced bins
        between the min and the max radius. See ``vsf_vef``.
        """
        if sorted((name_x, name_y)) != ["denv", "radius"]:
            raise ValueError(
                f"There is no preset joint distribution of {name_x!r} and "
                f"{name_y!r}: only of 'radius' and 'denv'."
            )
        dist = self._distributions
        radius = dist._numeric("radius")
        out = vsf_vef(
            radius,
            dist._numeric("denv"),
            (
                _log_bins(radius, n_bins_radius)
                if bins_radius is None
                else bins_radius
            ),
            bins_denv,
            dist._voids.volume,
        )
        if name_x == "radius":
            return out
        return format_outputs.Namespace(
            dist=out.dist.T,
            counts=out.counts.T,
            edges_x=out.edges_y,
            edges_y=out.edges_x,
        )


# =============================================================================
# PLOTS
# =============================================================================


@attrs.define(repr=False, eq=False)
class DistributionsPlotter:
    """Plots of the distributions (``voids.distribution.plot``).

    Every plot returns its axes. ``grid`` draws only the cells of
    ``voids.distribution.grid`` on given axes, e.g. on top of ``joint``.
    The maps use ``RdBu_r``.
    """

    _distributions: VoidsDistributions = attrs.field()

    def __repr__(self):
        """Return the string representation."""
        return format_outputs.repr(self_class=self)

    @property
    def preset(self):
        """Plots of the preset distributions (``PresetPlotter``)."""
        return PresetPlotter(self._distributions)

    def single(self, name, ax=None, **plot_kws):
        """``dN / (V dx)`` of ``name`` with its error band."""
        profile = self._distributions.single(name)
        return properties_plot.plot_d1(profile, name, ax=ax, **plot_kws)

    def joint(self, name_x, name_y, ax=None, **plot_kws):
        """Map of ``dN / (V dx dy)``; see ``properties.plot.plot_d2``."""
        profile = self._distributions.joint(name_x, name_y)
        return properties_plot.plot_d2(
            profile, name_x, name_y, ax=ax, **plot_kws
        )

    def grid(
        self,
        name_x,
        name_y,
        n=12,
        ax=None,
        labels=False,
        label_kws=None,
        **line_kws,
    ):
        """Draw the ``n x n`` cells of ``voids.distribution.grid`` on ``ax``.

        Draw the ``n x n`` cells of ``voids.distribution.grid`` on ``ax``
        (default: the current axes, e.g. those of ``joint``). Only the cells
        are drawn: no map, no colorbar.

        With ``labels=True`` each cell shows its key (the keys of
        ``voids.distribution.grid``); ``label_kws`` go to ``ax.text`` and
        ``line_kws`` to the grid lines.

        Returns
        -------
        matplotlib.axes.Axes
        """
        edges_x, edges_y = self._distributions._grid_edges(name_x, name_y, n)
        return properties_plot.plot_grid(
            np.asarray(edges_x),
            np.asarray(edges_y),
            ax=ax,
            labels=labels,
            label_kws=label_kws,
            **line_kws,
        )


@attrs.define(repr=False, eq=False)
class PresetPlotter:
    """Plots of the preset distributions (``distribution.plot.preset``)."""

    _distributions: VoidsDistributions = attrs.field()

    def __repr__(self):
        """Return the string representation."""
        return format_outputs.repr(self_class=self)

    def radius(
        self,
        bins=None,
        n_bins=30,
        ax=None,
        shot_noise=False,
        fit_kws=None,
        **plot_kws,
    ):
        """Void size function (``bins=None``: ``n_bins`` log-spaced bins).

        With ``shot_noise=True`` also the fit and the shot-noise radius
        (``fit_kws``: keywords of the fit).
        """
        profile = self._distributions.preset.radius(
            bins, n_bins, shot_noise=shot_noise, **(fit_kws or {})
        )
        return radius_plots.plot_vsf(profile, ax=ax, **plot_kws)

    def denv(self, bins=np.linspace(-1, 1, 20), ax=None, **plot_kws):
        """Void environment function with its error band."""
        profile = self._distributions.preset.denv(bins)
        return denv_plots.plot_vef(profile, ax=ax, **plot_kws)

    def joint(
        self,
        name_x,
        name_y,
        bins_radius=None,
        bins_denv=np.linspace(-1, 1, 20),
        n_bins_radius=30,
        ax=None,
        **plot_kws,
    ):
        """Map of the joint VSF-VEF (``name_x`` on x)."""
        profile = self._distributions.preset.joint(
            name_x, name_y, bins_radius, bins_denv, n_bins_radius
        )
        plot_kws.setdefault(
            "label",
            r"$\log_{10}\left(\frac{1}{V}"
            r"\frac{dN_v}{d\log_{10}R_V\,d\Delta_{\rm env}}\right)$",
        )
        return properties_plot.plot_d2(
            profile, name_x, name_y, ax=ax, **plot_kws
        )
