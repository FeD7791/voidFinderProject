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

"""Abstract base class for void samples.

Every void sample, whether one box or many, exposes the same interface:
per-void properties, the normalisation context (volume, tracers, number of
catalogues), index filtering and memory-bounded iteration in batches.

Implementations live in ``periodic.py`` (``VoidsSingle``, ``VoidsEnsemble``).
"""

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC, abstractmethod
from collections.abc import Iterator

import attrs

import numpy as np

from .distributions import VoidsDistributions
from .plots import VoidsPlotter
from .properties import GlobalProperties
from .stats import void_statistics
from ..frameworks import _framework

# =============================================================================
# ABSTRACT BASE
# =============================================================================


@attrs.define(frozen=True, repr=False, eq=False)
class VoidsABC(ABC):
    """What every void sample offers, whether one box or many.

    Subclasses must store the per-void data (``_properties``) and provide
    the normalisation context (``volume``, ``n_tracers``, ``n_catalogues``),
    the catalogue each void comes from (``catalogue_id``), index filtering
    and memory-bounded iteration (``batches``). The pair search per batch
    (``search_batches``) is built on top of ``batches`` and shared by all
    implementations.

    Every implementation also carries ``framework``: a ``FrameworkInfo``
    naming the framework that gave the properties, and its settings.

    Shared by all implementations, built on ``properties_`` and the
    normalisation context:

    - ``plot``: plots by property (``VoidsPlotter``); the slab plots need
      a box (a ``VoidsSingle``).
    - ``distribution``: distributions of the numeric properties
      (``VoidsDistributions``): an attrs field, one per sample, so it
      keeps what is set with ``distribution.set``.
    - ``stats(...)``: profiles, single and stacked by the bins of
      ``distribution``.
    """

    distribution: VoidsDistributions = attrs.field(
        init=False,
        default=attrs.Factory(VoidsDistributions, takes_self=True),
        repr=False,
        eq=False,
    )

    # ---- data -----------------------------------------------------------
    # Implementations store the properties in the attrs field
    # ``_properties`` (alias ``properties_``) and call
    # ``_check_properties`` in ``__attrs_post_init__``.
    @property
    def properties_(self) -> GlobalProperties:
        """Per-void properties, one entry per void.

        Per-void properties, one entry per void (for an ensemble, concatenated
        in member order).

        You may register new properties here, e.g.
        ``voids.properties_.radius = Radius(...)``; they must have
        ``len(voids)`` entries.
        """
        return self._properties

    def _check_properties(self):
        """Check ``properties_``: one entry per void (or empty).

        ``properties_`` is a ``GlobalProperties`` with one entry per void (or
        empty).
        """
        if not isinstance(self._properties, GlobalProperties):
            raise TypeError(
                "properties_ must be a GlobalProperties, "
                f"got {type(self._properties).__name__}"
            )
        n_props = len(self._properties)
        if n_props and n_props != len(self):
            raise ValueError(
                f"properties_ has {n_props} entries but there are "
                f"{len(self)} voids."
            )

    @property
    @abstractmethod
    def catalogue_id(self) -> np.ndarray:
        """Integer array, catalogue of origin of each void."""

    @abstractmethod
    def __len__(self) -> int:
        """Number of voids."""

    # ---- normalisation context -----------------------------------------
    @property
    @abstractmethod
    def volume(self) -> float:
        """Total volume sampled."""

    @property
    @abstractmethod
    def n_tracers(self) -> int:
        """Total number of tracers."""

    @property
    @abstractmethod
    def n_catalogues(self) -> int:
        """Number of independent catalogues."""

    @property
    def mean_density(self) -> float:
        """Mean tracer density, ``n_tracers / volume``.

        For an ensemble this is the density of the whole sample; see the
        assumption documented in ``VoidsEnsemble``.
        """
        return self.n_tracers / self.volume

    # ---- accessors -----------------------------------------------------
    @property
    def plot(self) -> VoidsPlotter:
        """Plots by property: ``voids.plot.<property>``.

        Plots by property: ``voids.plot.<property>`` (see ``plots.py``), e.g.
        ``voids.plot.geometry.slice(min, max)``.
        """
        return VoidsPlotter(self)

    def stats(
        self,
        radial_bins=np.linspace(0, 60, 31),
        mu_s_bins=(np.linspace(-1, 1, 20), np.linspace(0, 60, 31)),
        sigma_pi_bins=(np.linspace(0, 60, 31), np.linspace(0, 60, 31)),
        grid_n=12,
        batches=1,
        progress=False,
        **nn_search_kwargs,
    ):
        """Profiles of the sample: everything available.

        The profile of every void, the stacks by the bins of every numeric
        property (``distribution.bins``) and the stacks by the cells of the
        grid of every pair of numeric properties
        (``voids.distribution.grid``).

        Parameters
        ----------
        radial_bins : iterable or None
            Radial bin edges, in box units. ``None``: no radial profiles.
        mu_s_bins : (iterable, iterable) or None
            ``(mu_edges, s_edges)`` of the (mu, s) maps. ``None``: no maps.
        sigma_pi_bins : (iterable, iterable) or None
            ``(sigma_edges, pi_edges)`` of the (sigma, pi) maps. ``None``:
            no maps.
        grid_n : int
            Parts of each side of the grids (``n * n`` cells).
        batches : int, default 1
            Batches of the pair search (per catalogue, for an ensemble).
        progress : bool, default False
            Show a progress bar over the batches.
        **nn_search_kwargs
            Passed to the pair search.

        Returns
        -------
        Namespace
            ``single``, ``stacked`` and one ``<x>_<y>`` (``{cell key:
            Profiles}``) per pair of numeric properties, e.g.
            ``radius_denv``; see ``stats.void_statistics``.
        """
        return void_statistics(
            self,
            radial_bins=radial_bins,
            mu_s_bins=mu_s_bins,
            sigma_pi_bins=sigma_pi_bins,
            grid_n=grid_n,
            batches=batches,
            progress=progress,
            **nn_search_kwargs,
        )

    # ---- operations -----------------------------------------------------
    @abstractmethod
    def filter_by_index(self, index) -> "VoidsABC":
        """New sample of the same kind keeping only ``index``.

        Filtering removes voids, never volume: the result has the same
        ``volume``, ``n_tracers`` and ``n_catalogues``.
        """

    @abstractmethod
    def batches(self, n: int) -> Iterator["VoidsSingle"]:  # noqa: F821
        """Yield ``VoidsSingle`` pieces, each one with its own box."""

    @abstractmethod
    def n_batches(self, n: int) -> int:
        """Number of batches yielded by ``batches(n)``.

        How many batches ``batches(n)`` yields, without loading anything (e.g.
        to show progress).
        """

    def search_batches(
        self, n: int, *, r_min, r_max, **nn_search_kwargs
    ) -> Iterator[tuple]:
        """Pair search, one batch at a time.

        Yields ``(batch, counts)`` for every batch of :meth:`batches`, where
        ``counts`` is ``batch.nn_search(...)``: the neighbours of the voids of
        that batch, in that batch's own box. Batches come in the same order
        as ``properties_`` and ``catalogue_id``, so per-void results can be
        concatenated directly.

        Only one batch (and, for an ensemble, one box) is in memory at a
        time, as long as the caller does not keep the yielded objects. Turn
        ``counts`` into what you need (profiles, radii, ...) inside the loop.

        Parameters
        ----------
        n : int
            Number of batches (per catalogue, for an ensemble).
        r_min, r_max : float
            Search limits, see ``periodic.nn_search``.
        **nn_search_kwargs
            Passed to ``VoidsSingle.nn_search`` (``search_type``,
            ``nn_search_method``, ...).

        Examples
        --------
        >>> radii = []
        >>> for batch, counts in voids.search_batches(
        ...     4, r_min=0.0, r_max=40.0, search_type="fixed_scale"
        ... ):
        ...     radii.append(some_radius(counts.dist, voids.mean_density))
        >>> radii = np.concatenate(radii)  # aligned with voids.properties_
        """
        for batch in self.batches(n):
            counts = batch.nn_search(
                r_min=r_min, r_max=r_max, **nn_search_kwargs
            )
            yield batch, counts
            del batch, counts

    def to_framework(
        self,
        batches=1,
        *,
        preset=None,
        radius=None,
        denv=None,
        tracers=None,
        velocity=None,
        geometry=None,
        **kwargs,
    ):
        """A new sample with the properties of a framework.

        Each property is computed by the strategy given by its name (see
        ``frameworks._framework.STRATEGIES``); the settings in ``kwargs``
        are shared by every strategy, and each one takes those it knows.
        A ``preset`` (see ``frameworks._framework.PRESETS``) gives the
        strategies and settings to start from; the strategies and settings
        given explicitly replace those of the preset. This sample is not
        modified.

        Parameters
        ----------
        batches : int, default 1
            Number of batches for the pair searches of every strategy (per
            catalogue, for an ensemble).
        preset : str, optional
            Name of a predefined framework.
        radius, denv, tracers, velocity, geometry : str, optional
            Name of the strategy of each property; it replaces the one of
            the preset. Without preset, ``"not_available"``.
        **kwargs
            Settings of the strategies (e.g. ``r_max=200``); they replace
            those of the preset.

        Examples
        --------
        >>> voids.to_framework(
        ...     radius="integrated_delta",
        ...     denv="entropy",
        ...     tracers="radius_tracers",
        ...     batches=10,
        ...     r_max=200,
        ... )
        >>> voids.to_framework(
        ...     preset="spherical_integrated_density", geometry="voronoi_hull"
        ... )
        """
        return _framework.framework(
            self,
            batches,
            preset=preset,
            radius=radius,
            denv=denv,
            tracers=tracers,
            velocity=velocity,
            geometry=geometry,
            **kwargs,
        )
