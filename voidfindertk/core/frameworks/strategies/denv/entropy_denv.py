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

"""EntropyDenv strategy: denv from the integrated density contrast at the
scale of maximum entropy.

For every void the integrated density contrast is computed at the scales
``k`` (in units of its radius ``R``) of ``k_bins``::

    Delta(<k R) = N(<k R) / (n_mean * 4/3 pi (k R)^3) - 1

with a pair search up to ``max(k_bins) * R`` around each void. The entropy
of the distribution of ``Delta(<k R)`` over the whole sample is computed at
each scale with ``DeltaEnvCalculator``; ``denv`` is the contrast of each
void at the scale ``kmax`` of maximum entropy.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np


from .entropy import DeltaEnvCalculator, EntropyAnalysis
from ...strategy_abc import StrategyABC
from ....voids.properties import DeltaEnv


# =============================================================================
# STRATEGY
# =============================================================================


def _default_k_bins():
    return np.arange(1, 2.5, 0.01)


def _default_discretization_bins():
    return np.arange(-0.8, 1, 0.1)


@attrs.define
class EntropyDenv(StrategyABC):
    """Environment density contrast at the scale of maximum entropy.

    Uses ``voids.properties_.radius`` (voids with a NaN radius get a NaN
    ``denv``). The entropy analysis is stored in
    ``DeltaEnv.entropy_analysis``, with the contrasts in units of the
    radius: ``integrated_delta`` is ``Delta(<k R)`` at ``dist = k_bins``
    and the normalisation radius is 1.

    Parameters
    ----------
    k_bins : array_like, optional
        Scales, in units of the radius, where the contrast and its entropy
        are evaluated; their maximum sets the extent of the search.
        Default ``np.arange(1, 2.5, 0.01)``.
    discretization_bins : array_like, optional
        Bins of the contrast used to compute the entropy at each scale.
        Default ``np.arange(-0.8, 1, 0.1)``.
    """

    k_bins: np.ndarray = attrs.field(
        factory=_default_k_bins, converter=np.asarray
    )
    discretization_bins: np.ndarray = attrs.field(
        factory=_default_discretization_bins, converter=np.asarray
    )

    def compute(self, voids, batches):
        radius = np.asarray(voids.properties_.radius, dtype=float)
        index = np.where(radius > 0)[0]  # voids with a valid (not NaN) radius

        delta_k = np.full((len(voids), len(self.k_bins)), np.nan)
        if index.size:  # no valid radius at all: every denv (and kmax) NaN
            delta_k[index] = _get_normalized_profiles(
                voids.filter_by_index(index), batches, self.k_bins
            )

        analysis = entropy_analysis(
            delta_k, radius, self.k_bins, self.discretization_bins
        )
        return DeltaEnv(
            denv=denv_at_kmax(delta_k, self.k_bins, analysis.kmax),
            entropy_analysis=analysis,
        )


# =============================================================================
# UTILS
# =============================================================================


def _get_normalized_profiles(voids, batches, k_bins):
    """Delta(<k R) of every void at the scales k_bins, shape (n_voids, n_k).

    All the voids must have a valid radius.
    """
    edges = np.concatenate([[0.0], k_bins])  # from 0: includes the interior
    profiles = []
    for batch in voids.batches(batches):
        counts = batch.nn_search(
            r_min=0.,
            r_max=k_bins[-1],  # scaled: k_max * R of each void
            search_type="scaled_radius",
            nn_search_method="grispy_bubble",
        )
        radius = np.asarray(batch.properties_.radius)
        for dist, r in zip(counts.dist, radius):
            n_within = np.cumsum(np.histogram(dist / r, edges)[0])  # N(< k R)
            volume = 4 / 3 * np.pi * (k_bins * r) ** 3
            profiles.append(n_within / (voids.mean_density * volume) - 1)
    return np.array(profiles).reshape(-1, len(k_bins))


def denv_at_kmax(delta_k, k_bins, kmax):
    """Contrast of each void at the scale kmax (all NaN if kmax is NaN: no
    void has a radius)."""
    if np.isnan(kmax):
        return np.full(len(delta_k), np.nan)
    return delta_k[:, np.flatnonzero(k_bins == kmax)[0]]


def entropy_analysis(delta_k, radius, k_bins, discretization_bins):
    """Entropy of Delta(<k R) over the sample at each scale and its maximum
    (computed with ``DeltaEnvCalculator``, unchanged)."""
    # ``delta_k`` is ALREADY the matrix the old pipeline reached after
    # normalising and interpolating the profiles: Delta(<k R) of every void
    # at every k of k_bins. Here it only needs the entropy at each k and its
    # maximum: ``entropy`` and ``find_kmax`` do not use the calculator's
    # fields, but its constructor requires them. They are filled with the
    # same contrasts read as profiles in units of the radius (distances
    # ``k_bins``, radius 1), the convention of the EntropyAnalysis below.
    calculator = DeltaEnvCalculator(integrated_delta=delta_k, dist=k_bins)
    entropy = calculator.entropy(delta_k, discretization_bins)
    best = calculator.find_kmax(entropy, k_bins)
    return EntropyAnalysis(
        kmax=best.kmax,
        entropymax=best.entropymax,
        entropy=entropy,
        k_bins=k_bins,
        discretization_bins=discretization_bins,
        # Contrasts already in units of the radius: normalise by 1 (NaN for
        # voids without a radius, as their profiles).
        threshold_radius=np.where(np.isfinite(radius), 1.0, np.nan),
        integrated_delta=delta_k,
        dist=k_bins,
    )
