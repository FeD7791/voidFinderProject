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
* ``framework``: the framework name and its parameters;
* ``framework_analysis_``: sample-level results, if the framework has any.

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
from ..voids.properties import DeltaEnv, GlobalProperties, Radius, Tracers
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
    returns the property, or a ``(property, analysis)`` tuple when it also
    produces a sample-level result (stored in ``framework_analysis_``).

    The base implementations return "not available" values: NaN for numeric
    properties and an empty index array per void for ``tracers``. A concrete
    framework overrides only what it computes.

    Methods work on any ``VoidsABC`` through ``voids.batches`` /
    ``voids.search_batches`` (and ``VoidStatistics``), so the same code
    serves a single catalogue and an ensemble. Each property may run its own
    pair search.
    """

    #: Properties every framework provides, in dependency order.
    PROPERTIES = ("radius", "denv", "tracers")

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

    # ---- application ------------------------------------------------------
    def __call__(self, voids, batches=1):
        """Apply the framework: a new sample of the same kind, with properties.

        Parameters
        ----------
        voids : VoidsABC
            ``VoidsSingle`` or ``VoidsEnsemble``. It is not modified.
        batches : int, default 1
            Number of batches for the pair searches (per catalogue, for an
            ensemble).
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

        analysis = {}
        for name in self.PROPERTIES:
            result = getattr(self, name)(current, batches=batches)
            if isinstance(result, tuple):
                result, analysis[name] = result
            setattr(props, name, result)

        return attrs.evolve(
            voids,
            properties_=props,
            framework=self.info(),
            framework_analysis_=format_outputs.Namespace(**analysis),
        )

    # ---- properties (defaults: not available) -----------------------------
    def radius(self, voids, batches=1):
        """Radius of each void. Default: NaN."""
        return Radius(
            radius=np.full(len(voids), np.nan),
            catalogue_volume=voids.volume,
        )

    def denv(self, voids, batches=1):
        """Environment density contrast of each void. Default: NaN."""
        return DeltaEnv(
            denv=np.full(len(voids), np.nan),
            catalogue_volume=voids.volume,
        )

    def tracers(self, voids, batches=1):
        """Indices (in its own box) of the tracers of each void.

        Default: an empty index array per void.
        """
        return Tracers(
            tracers=[np.empty(0, dtype=np.int64) for _ in range(len(voids))]
        )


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
