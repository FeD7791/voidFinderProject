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

from .properties import GlobalProperties
from ..frameworks import _framework


# =============================================================================
# ABSTRACT BASE
# =============================================================================


class VoidsABC(ABC):
    """What every void sample offers, whether one box or many.

    Subclasses must provide the per-void data (``properties_``), the
    normalisation context (``volume``, ``n_tracers``, ``n_catalogues``),
    the catalogue each void comes from (``catalogue_id``), index filtering
    and memory-bounded iteration (``batches``). The pair search per batch
    (``search_batches``) is built on top of ``batches`` and shared by all
    implementations.

    Every implementation also carries ``framework``: a ``FrameworkInfo``
    naming the framework that gave the properties, and its settings.
    """

    # ---- data -----------------------------------------------------------
    @property
    @abstractmethod
    def properties_(self) -> GlobalProperties:
        """Per-void properties, one entry per void."""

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

    # ---- operations -----------------------------------------------------
    @abstractmethod
    def filter_by_index(self, index) -> "VoidsABC":
        """New sample of the same kind keeping only ``index``.

        Filtering removes voids, never volume: the result has the same
        ``volume``, ``n_tracers`` and ``n_catalogues``.
        """

    @abstractmethod
    def batches(self, n: int) -> Iterator["VoidsSingle"]:
        """Yield ``VoidsSingle`` pieces, each one with its own box."""

    @abstractmethod
    def n_batches(self, n: int) -> int:
        """How many batches ``batches(n)`` yields, without loading anything
        (e.g. to show progress)."""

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
