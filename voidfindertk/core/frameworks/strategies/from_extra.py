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

"""FromExtra strategy: the property as given by the void finder."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs


from ..default_framework import make_property, values_from_extra
from ..strategy_abc import StrategyABC


# =============================================================================
# STRATEGY
# =============================================================================


@attrs.define
class FromExtra(StrategyABC):
    """The property read, by name, from the void finder output ``extra_``
    of each catalogue (e.g. ``extra_.radius``); missing entries are "not
    available". ``geometry`` is never given by finders.

    Parameters
    ----------
    property_name : str
        ``"radius"``, ``"denv"``, ``"tracers"``, ``"velocity"`` or
        ``"geometry"``.
    """

    property_name: str = attrs.field()

    def compute(self, voids, batches):
        name = self.property_name
        parts = [
            make_property(name, values_from_extra(name, b.extra_, len(b)))
            for b in voids.batches(batches)
        ]
        return join_properties(parts)


# =============================================================================
# UTILS
# =============================================================================


def join_properties(parts):
    """Concatenate the properties of consecutive batches, in order."""
    joined = parts[0]
    for part in parts[1:]:
        joined.update(part)
    return joined
