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

"""Default Framework: the properties given by the void finder.

The finder may already provide some framework properties in ``extra_``
(e.g. a radius). By convention they use the property name: ``extra_.radius``,
``extra_.denv``, ``extra_.tracers``. ``DefaultFramework`` turns them into
properties; any property missing from ``extra_`` is "not available" (NaN, or
an empty index array per void for ``tracers``).

Every ``VoidsSingle`` built without an explicit framework gets the default
framework applied on construction (see :func:`apply_default_framework`).
"""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np


from .framework_abc import FrameworksABC
from ..voids.properties import DeltaEnv, GlobalProperties, Radius, Tracers


# =============================================================================
# HELPERS
# =============================================================================


def values_from_extra(name, extra, n_voids):
    """Raw values of property ``name`` from ``extra``, or the default.

    Returns a float array of shape ``(n_voids,)`` for ``radius`` and
    ``denv``, and a list of ``n_voids`` int64 arrays for ``tracers``.
    """
    value = extra.to_dict.get(name)
    if name == "tracers":
        if value is None:
            return [np.empty(0, dtype=np.int64) for _ in range(n_voids)]
        rows = [np.asarray(row, dtype=np.int64) for row in value]
        if len(rows) != n_voids:
            raise ValueError(
                f"extra_.tracers has {len(rows)} entries for {n_voids} voids."
            )
        return rows
    if value is None:
        return np.full(n_voids, np.nan)
    arr = np.asarray(value, dtype=float)
    if arr.shape != (n_voids,):
        raise ValueError(
            f"extra_.{name} must have shape ({n_voids},), got {arr.shape}."
        )
    return arr


def make_property(name, values, volume):
    """Build property ``name`` from its raw values."""
    if name == "radius":
        return Radius(radius=values, catalogue_volume=volume)
    if name == "denv":
        return DeltaEnv(denv=values, catalogue_volume=volume)
    if name == "tracers":
        return Tracers(tracers=list(values))
    raise ValueError(f"Unknown framework property {name!r}")


def apply_default_framework(voids):
    """Give a just-built ``VoidsSingle`` the default framework (in place).

    Called by ``VoidsSingle`` on construction when no framework is given.
    Properties of :attr:`FrameworksABC.PROPERTIES` already present in
    ``voids.properties_`` are kept; the missing ones are taken from
    ``extra_`` (or set to "not available"). ``properties_`` is replaced by a
    new registry, so the one passed by the caller is not modified.
    """
    props = GlobalProperties()
    for name, value in voids.properties_.to_dict.items():
        setattr(props, name, value)
    for name in FrameworksABC.PROPERTIES:
        if name not in props.to_dict:
            values = values_from_extra(name, voids.extra_, len(voids))
            setattr(props, name, make_property(name, values, voids.volume))
    object.__setattr__(voids, "_properties", props)
    object.__setattr__(voids, "framework", DefaultFramework().info())


# =============================================================================
# DEFAULT FRAMEWORK
# =============================================================================


@attrs.define
class DefaultFramework(FrameworksABC):
    """Properties as given by the void finder in ``extra_``.

    ``extra_.radius``, ``extra_.denv`` and ``extra_.tracers`` become the
    ``radius``, ``denv`` and ``tracers`` properties; missing ones are NaN
    (empty index arrays for ``tracers``). Works on ``VoidsSingle`` and
    ``VoidsEnsemble`` (for an ensemble, each member's ``extra_`` is read).
    """

    def _from_extra(self, name, voids, batches):
        parts = [
            values_from_extra(name, batch.extra_, len(batch))
            for batch in voids.batches(batches)
        ]
        if name == "tracers":
            values = [row for part in parts for row in part]
        else:
            values = np.concatenate(parts)
        return make_property(name, values, voids.volume)

    def radius(self, voids, batches=1):
        return self._from_extra("radius", voids, batches)

    def denv(self, voids, batches=1):
        return self._from_extra("denv", voids, batches)

    def tracers(self, voids, batches=1):
        return self._from_extra("tracers", voids, batches)
