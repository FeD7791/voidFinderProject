#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

"""Module for performing void cleaning."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

# =============================================================================
# CLEANER SELECTION
# =============================================================================


def get_cleaner(*, cleaner_method):
    """Return the cleaner function for the specified method.

    Parameters
    ----------
    cleaner_method : str
        The cleaning method to use. Only ``"overlap"`` is available, which
        uses ``_overlap_cleaner``.

    Returns
    -------
    function
        The corresponding cleaner function.

    Raises
    ------
    ValueError
        If an invalid ``cleaner_method`` is provided.
    """
    if cleaner_method == "overlap":
        return _overlap_cleaner
    raise ValueError(f"{cleaner_method} in not a valid cleaner method")


# =============================================================================
# OVERLAP CLEANER
# =============================================================================


def _overlap_cleaner(center, radius, boxsize):
    """Greedy overlap cleaner."""
    order = np.argsort(-radius)  # mayor primero
    kept = []
    removed = np.zeros(len(radius), dtype=bool)

    for i in order:
        if removed[i]:
            continue
        kept.append(i)
        # eliminar todo lo que overlappea con i
        delta = center - center[i]
        delta -= boxsize * np.round(delta / boxsize)
        dist = np.linalg.norm(delta, axis=-1)
        overlaps = (dist < radius[i] + radius) & (np.arange(len(radius)) != i)
        removed[overlaps] = True

    return np.array(sorted(kept))
