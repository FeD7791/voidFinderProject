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

"""Distributions of the numeric properties of a void sample
(``voids.distribution``).

They are normalised by the volume of the sample (``voids.volume``). The
bins:

- ``vsf``: optional bins; by default ``n_bins=30`` log-spaced bins between
  the min and the max radius.
- ``vef``: ``bins=np.linspace(-1, 1, 20)`` by default.
- ``vsf_vef``: those two.
- ``d1``, ``d2``: only the bins of ``voids.properties_``
  (``properties_.bins``, set with ``properties_.set_bins``).

::

    voids.distribution.names                       # numeric properties
    voids.distribution.d1("radius")                # dN / (V dx), any one
    voids.distribution.d2("radius", "denv")        # dN / (V dx dy), any two
    voids.distribution.vsf()                       # dN / (V dlog10 R)
    voids.distribution.vsf(shot_noise=True)        # + shot-noise radius
    voids.distribution.vef()                       # dN / (V dDelta_env)
    voids.distribution.vsf_vef()                   # dN / (V dlog10 R dDelta)

    voids.distribution.grid("radius", "denv", n=4)  # {1: idx, ..., 16: idx}

    voids.distribution.plot.vsf()
    ax = voids.distribution.plot.d2("radius", "denv")
    voids.distribution.plot.grid("radius", "denv", n=4, ax=ax, labels=True)
"""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

from .properties import distribution as generic_distribution
from .properties import plot as properties_plot
from .properties.denv import distribution as denv_distribution
from .properties.denv import plots as denv_plots
from .properties.properties_abc import NumericPropertiesABC, _linspace_bins
from .properties.radius import distribution as radius_distribution
from .properties.radius import plots as radius_plots
from ...utils import format_outputs, validators


# =============================================================================
# UTILS
# =============================================================================


def _log_bins(values, n_bins):
    """``n_bins`` log-spaced bins between the min and the max of
    ``values``; the last edge is just above the max so that it falls in the
    last bin."""
    values = np.asarray(values, dtype=float)
    lo, hi = np.nanmin(values), np.nanmax(values)
    return np.geomspace(lo, np.nextafter(hi, np.inf), n_bins + 1)


# =============================================================================
# DISTRIBUTIONS
# =============================================================================


@attrs.define(repr=False, eq=False)
class VoidsDistributions:
    """Distributions of the numeric properties of a void sample
    (``voids.distribution``); see the module docs.

    ``d1`` and ``d2`` use only the bins of ``properties_.bins`` (set them
    with ``properties_.set_bins``); ``vsf``, ``vef`` and ``vsf_vef`` take
    optional bins, with their own defaults (see the module docs).
    """

    _voids: object = attrs.field()

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    @property
    def names(self):
        """Names of the numeric properties with values (not all NaN): those
        with bins in ``properties_.bins``. A property set to "not
        available" (all NaN) has no distribution."""
        return list(self._voids.properties_.bins.to_dict)

    @property
    def plot(self):
        """Plots of the distributions (``DistributionsPlotter``)."""
        return DistributionsPlotter(self)

    def _numeric(self, name):
        """The numeric property ``name`` (validates the user input)."""
        validators.isinstance_of(value=name, obj=str, name="name")
        props = self._voids.properties_.to_dict
        if name not in props:
            raise KeyError(f"Property {name!r} is not in properties_.")
        if not isinstance(props[name], NumericPropertiesABC):
            raise TypeError(
                f"Property {name!r} is not numeric: it has no distribution."
            )
        return props[name]

    def _bins(self, name):
        """The bins of ``name`` in ``properties_`` (``properties_.bins``)."""
        return getattr(self._voids.properties_.bins, name)

    # GENERIC =================================================================

    def d1(self, name):
        """``dN / (V dx)`` of the numeric property ``name``, with its bins
        in ``properties_.bins`` (change them with
        ``properties_.set_bins``); see ``properties.distribution.d1``."""
        return generic_distribution.d1(
            self._numeric(name), self._bins(name), self._voids.volume
        )

    def d2(self, name_x, name_y):
        """``dN / (V dx dy)`` of two numeric properties, with their bins in
        ``properties_.bins`` (change them with ``properties_.set_bins``);
        see ``properties.distribution.d2``."""
        return generic_distribution.d2(
            self._numeric(name_x),
            self._numeric(name_y),
            self._bins(name_x),
            self._bins(name_y),
            self._voids.volume,
        )

    # CUSTOM ==================================================================

    def vsf(self, bins=None, n_bins=30, **kwargs):
        """Void size function, ``dN / (V dlog10 R)``.

        ``bins``: radius bin edges; ``None``: ``n_bins`` log-spaced bins
        between the min and the max radius. ``kwargs``: ``shot_noise`` and
        the fit keywords, see ``properties.radius.distribution.vsf``.
        """
        radius = self._numeric("radius")
        return radius_distribution.vsf(
            radius,
            _log_bins(radius, n_bins) if bins is None else bins,
            self._voids.volume,
            **kwargs,
        )

    def vef(self, bins=np.linspace(-1, 1, 20)):
        """Void environment function, ``dN / (V dDelta_env)``; see
        ``properties.denv.distribution.vef``."""
        return denv_distribution.vef(
            self._numeric("denv"), bins, self._voids.volume
        )

    def vsf_vef(self, bins_r=None, bins_denv=np.linspace(-1, 1, 20),
                n_bins_r=30):
        """Joint VSF-VEF, ``dN / (V dlog10 R dDelta_env)``; see
        ``properties.distribution.vsf_vef``. ``bins_r=None``: ``n_bins_r``
        log-spaced bins between the min and the max radius."""
        radius = self._numeric("radius")
        return generic_distribution.vsf_vef(
            radius,
            self._numeric("denv"),
            _log_bins(radius, n_bins_r) if bins_r is None else bins_r,
            bins_denv,
            self._voids.volume,
        )

    # GRID ====================================================================

    def grid_edges(self, name_x, name_y, n):
        """Edges of the grid: each side, from the min to the max of the
        property, divided in ``n`` equal parts (the max included)."""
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
        edges_x, edges_y = self.grid_edges(name_x, name_y, n)
        idx_x = self._numeric(name_x).filter_by_bins(edges_x)
        idx_y = self._numeric(name_y).filter_by_bins(edges_y)
        return {
            i * n + j + 1: np.intersect1d(ix, iy)
            for i, ix in enumerate(idx_x)
            for j, iy in enumerate(idx_y)
        }


# =============================================================================
# PLOTS
# =============================================================================


@attrs.define(repr=False, eq=False)
class DistributionsPlotter:
    """Plots of the distributions (``voids.distribution.plot``).

    Every plot returns its axes. ``grid`` draws only the cells of
    ``voids.distribution.grid`` on given axes, e.g. on top of ``d2``. The
    maps use ``RdBu_r``.
    """

    _distributions: VoidsDistributions = attrs.field()

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def d1(self, name, ax=None, **plot_kws):
        """``dN / (V dx)`` of ``name`` with its error band (bins of
        ``properties_.bins``)."""
        profile = self._distributions.d1(name)
        return properties_plot.plot_d1(profile, name, ax=ax, **plot_kws)

    def vsf(self, bins=None, n_bins=30, ax=None, shot_noise=False,
            fit_kws=None, **plot_kws):
        """Void size function (``bins=None``: ``n_bins`` log-spaced bins);
        with ``shot_noise=True`` also the fit and the shot-noise radius
        (``fit_kws``: keywords of the fit)."""
        profile = self._distributions.vsf(
            bins, n_bins, shot_noise=shot_noise, **(fit_kws or {})
        )
        return radius_plots.plot_vsf(profile, ax=ax, **plot_kws)

    def vef(self, bins=np.linspace(-1, 1, 20), ax=None, **plot_kws):
        """Void environment function with its error band."""
        profile = self._distributions.vef(bins)
        return denv_plots.plot_vef(profile, ax=ax, **plot_kws)

    def d2(self, name_x, name_y, ax=None, **plot_kws):
        """Map of ``dN / (V dx dy)`` (bins of ``properties_.bins``); see
        ``properties.plot.plot_d2``."""
        profile = self._distributions.d2(name_x, name_y)
        return properties_plot.plot_d2(
            profile, name_x, name_y, ax=ax, **plot_kws
        )

    def vsf_vef(self, bins_r=None, bins_denv=np.linspace(-1, 1, 20),
                n_bins_r=30, ax=None, **plot_kws):
        """Map of the joint VSF-VEF (radius on x, ``denv`` on y;
        ``bins_r=None``: ``n_bins_r`` log-spaced bins)."""
        profile = self._distributions.vsf_vef(bins_r, bins_denv, n_bins_r)
        plot_kws.setdefault(
            "label",
            r"$\log_{10}\left(\frac{1}{V}"
            r"\frac{dN_v}{d\log_{10}R_V\,d\Delta_{\rm env}}\right)$",
        )
        return properties_plot.plot_d2(
            profile, "radius", "denv", ax=ax, **plot_kws
        )

    def grid(self, name_x, name_y, n=12, ax=None, labels=False,
             label_kws=None, **line_kws):
        """Draw the ``n x n`` cells of ``voids.distribution.grid`` on
        ``ax`` (default: the current axes, e.g. those of ``d2``). Only the
        cells are drawn: no map, no colorbar.

        With ``labels=True`` each cell shows its key (the keys of
        ``voids.distribution.grid``); ``label_kws`` go to ``ax.text`` and
        ``line_kws`` to the grid lines.

        Returns
        -------
        matplotlib.axes.Axes
        """
        edges_x, edges_y = self._distributions.grid_edges(name_x, name_y, n)
        return properties_plot.plot_grid(
            np.asarray(edges_x),
            np.asarray(edges_y),
            ax=ax,
            labels=labels,
            label_kws=label_kws,
            **line_kws,
        )
