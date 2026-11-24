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


"""Frameworks Abstract Base Class.

A framework is the rule that gives voids their properties. Applying it to a
void sample returns a new sample of the same kind (``VoidsSingle`` or
``VoidsEnsemble``) with:

* ``properties_``: every property of :attr:`FrameworksABC.PROPERTIES`
  (plus any other property the input already had);
* ``framework``: the framework name and its parameters.

Usage::

    voids = IntegratedDensityFramework(bins_scheeme=bins, delta=-0.8)(voids)
"""

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC

import attrs

import numpy as np


from ..binning import BinArray, BinsScheeme
from ..voids.properties import (
    DeltaEnv,
    GlobalProperties,
    Radius,
    Tracers,
    Velocity,
)
from ..voids.properties.geometry import empty_geometry
from ..voids.voids_abc import FrameworkInfo, VoidsABC
from ...utils import format_outputs


# =============================================================================
# IMPLEMENTATION
# =============================================================================

# RULES:
# Single strategy for property calculation over framework
# If another strategy is needed then build another framework.
# Independiente del objeto void particular.


@attrs.define
class FrameworksABC(ABC):
    """Abstract Base Class for Frameworks.

    Every framework provides the properties in :attr:`PROPERTIES`, computed
    in that order (later properties may use earlier ones, e.g. ``denv``
    uses ``radius``). Each property is a method ``name(voids, batches)``
    that receives the sample with the properties computed so far and
    returns the property. A sample-level result that explains a property
    travels inside it (e.g. ``DeltaEnv.entropy_analysis``).

    The base implementations return "not available" values: NaN for numeric
    properties (a NaN row per void for ``velocity``), an empty index
    array per void for ``tracers`` and empty arrays for ``geometry``. A
    concrete framework overrides only what it computes.

    Methods work on any ``VoidsABC`` through ``voids.batches`` /
    ``voids.search_batches`` (and ``VoidStatistics``), so the same code
    serves a single catalogue and an ensemble.

    Shared pair searches: a framework whose properties come from the same
    search returns a :class:`SharedCounts` from :meth:`shared_counts`.
    ``__call__`` builds one per application and passes it to every property
    method as ``shared``, so the search runs once. A property method called
    on its own (``shared=None``) builds its own. Frameworks that share
    nothing (``shared_counts`` returns None) are called without ``shared``.
    """

    #: Properties every framework provides, in dependency order.
    PROPERTIES = ("radius", "denv", "tracers", "velocity", "geometry")

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    # ---- description ------------------------------------------------------
    def parameters(self):
        """JSON-serialisable settings of this framework.

        By default, every ``attrs`` init field (numbers, strings, arrays,
        ``BinArray`` and ``BinsScheeme`` are converted to JSON types).
        """
        return {
            field.alias: _to_json(getattr(self, field.name))
            for field in attrs.fields(type(self))
            if field.init
        }

    def info(self):
        """:class:`FrameworkInfo` recorded in the processed sample."""
        return FrameworkInfo(
            name=type(self).__name__, parameters=self.parameters()
        )

    # ---- shared searches --------------------------------------------------
    def shared_counts(self, voids, batches):
        """SharedCounts for one application. Default: nothing shared."""
        return None

    # ---- application ------------------------------------------------------
    def __call__(self, voids, batches=1, progress=False):
        """Apply the framework: a new sample of the same kind, with properties.

        Parameters
        ----------
        voids : VoidsABC
            ``VoidsSingle`` or ``VoidsEnsemble``. It is not modified.
        batches : int, default 1
            Number of batches for the pair searches (per catalogue, for an
            ensemble).
        progress : bool, default False
            Show a progress bar over the shared pair search, for frameworks
            that have one (``shared_counts``).
        """
        if not isinstance(voids, VoidsABC):
            raise TypeError(
                "voids must be a VoidsSingle or VoidsEnsemble, "
                f"got {type(voids).__name__}"
            )

        # A new registry: the input keeps its own properties untouched.
        props = GlobalProperties()
        for name, value in voids.properties_.to_dict.items():
            setattr(props, name, value)
        current = attrs.evolve(voids, properties_=props)

        # Only frameworks that share a search receive ``shared``: property
        # methods of the others need not know about it.
        shared = self.shared_counts(current, batches)
        if shared is not None:
            shared.progress = progress
        extra = {} if shared is None else {"shared": shared}
        for name in self.PROPERTIES:
            method = getattr(self, name)
            setattr(props, name, method(current, batches=batches, **extra))

        return attrs.evolve(voids, properties_=props, framework=self.info())

    # ---- properties (defaults: not available) -----------------------------
    def radius(self, voids, batches=1, shared=None):
        """Radius of each void. Default: NaN."""
        return Radius(radius=np.full(len(voids), np.nan))

    def denv(self, voids, batches=1, shared=None):
        """Environment density contrast of each void. Default: NaN."""
        return DeltaEnv(denv=np.full(len(voids), np.nan))

    def tracers(self, voids, batches=1, shared=None):
        """Indices (in its own box) of the tracers of each void.

        Default: an empty index array per void.
        """
        return Tracers(
            tracers=[np.empty(0, dtype=np.int64) for _ in range(len(voids))]
        )

    def velocity(self, voids, batches=1, shared=None):
        """Velocity of each void, shape (n_voids, 3). Default: NaN."""
        return Velocity(velocity=np.full((len(voids), 3), np.nan))

    def geometry(self, voids, batches=1, shared=None):
        """Shape of each void (``Geometry``). Default: not available."""
        return empty_geometry(len(voids))


# =============================================================================
# UTILITIES
# =============================================================================


def _to_json(value):
    """Convert a framework setting to JSON types."""
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, (np.ndarray, BinArray)):
        return np.asarray(value).tolist()
    if isinstance(value, (list, tuple)):
        return [_to_json(v) for v in value]
    if isinstance(value, BinsScheeme):
        return {
            "radial_bins": _to_json(value.radial_bins),
            "mu_s_bins": _to_json(value.mu_s_bins),
            "sigma_pi_bins": _to_json(value.sigma_pi_bins),
        }
    raise TypeError(
        f"Cannot describe framework setting of type {type(value).__name__}; "
        "override parameters()."
    )
