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

"""Strategy: how ONE property of the voids is computed.

A strategy is built with the settings it needs and called on a void
sample; it returns the property. It runs the pair search it needs itself.

Usage::

    radius = IntegratedDeltaRadius(r_max=200, delta=-0.8)
    radius(voids, batches=5)          # Radius of every void
"""

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC, abstractmethod

import attrs

import numpy as np


from ..binning import BinArray, BinsScheeme
from ..voids.voids_abc import VoidsABC
from ...utils import validators


# =============================================================================
# STRATEGY
# =============================================================================


@attrs.define
class StrategyABC(ABC):
    """How ONE property of the voids is computed.

    Subclasses declare their settings as attrs fields and implement
    :meth:`compute`. Calling the strategy validates the sample and returns
    the property.

    A strategy may use the properties the sample already has (e.g.
    ``voids.properties_.radius``): in a ``Framework``, those computed by
    the previous strategies.
    """

    def __call__(self, voids, batches=1):
        """The property of ``voids``.

        Parameters
        ----------
        voids : VoidsABC
            ``VoidsSingle`` or ``VoidsEnsemble``.
        batches : int, default 1
            Number of batches for the pair search (per catalogue, for an
            ensemble).
        """
        validators.isinstance_of(value=voids, obj=VoidsABC, name="voids")
        validators.integer_validator(value=batches, name="batches")
        return self.compute(voids, batches)

    @abstractmethod
    def compute(self, voids, batches):
        """Compute the property (the inputs are already validated)."""

    def parameters(self):
        """JSON-serialisable settings of the strategy (its attrs fields)."""
        return {
            field.alias: _to_json(getattr(self, field.name))
            for field in attrs.fields(type(self))
            if field.init
        }


# =============================================================================
# UTILS
# =============================================================================


def _to_json(value):
    """Convert a strategy setting to JSON types."""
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
        f"Cannot describe strategy setting of type {type(value).__name__}; "
        "override parameters()."
    )
