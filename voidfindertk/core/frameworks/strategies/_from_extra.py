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

"""From extra: the property as given by the void finder.

The strategy is :func:`from_extra`, with the signature shared by
every strategy: ``from_extra(voids, batches=1, **kwargs)``;
settings it does not use are accepted in ``kwargs`` and ignored.

Usage::

    from voidfindertk.core.frameworks.strategies import _from_extra

    radius = _from_extra.from_extra(voids, property_name="radius")
"""

# =============================================================================
# IMPORTS
# =============================================================================

from ..default_framework import make_property, values_from_extra

# =============================================================================
# STRATEGY
# =============================================================================


def from_extra(voids, batches=1, *, property_name, **kwargs):
    """Read the property, by name, from the void finder output ``extra_``.

    The property read, by name, from the void finder output ``extra_`` of each
    catalogue (e.g. ``extra_.radius``); missing entries are "not available".
    ``geometry`` is never given by finders.

    Parameters
    ----------
    voids : VoidsABC
        ``VoidsSingle`` or ``VoidsEnsemble``.
    batches : int, default 1
        Number of batches the sample is read in (per catalogue, for an
        ensemble).
    property_name : str
        ``"radius"``, ``"denv"``, ``"tracers"``, ``"velocity"`` or
        ``"geometry"``.
    **kwargs
        Other settings, not used by this strategy: they are accepted and
        ignored, so every strategy can be called with the same settings.
    """
    parts = [
        make_property(
            property_name,
            values_from_extra(property_name, b.extra_, len(b)),
        )
        for b in voids.batches(batches)
    ]
    return join_properties(parts)


# =============================================================================
# METHODS
# =============================================================================


def join_properties(parts):
    """Concatenate the properties of consecutive batches, in order."""
    joined = parts[0]
    for part in parts[1:]:
        joined.update(part)
    return joined
