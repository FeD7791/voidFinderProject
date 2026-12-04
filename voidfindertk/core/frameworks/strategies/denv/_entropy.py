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

"""Environment density (denv) at the scale of maximum entropy.

denv by entropy: the integrated density contrast at the scale of maximum
entropy.

For every void the integrated density contrast is computed at the scales
``k`` (in units of its radius ``R``) of ``k_bins``::

    Delta(<k R) = N(<k R) / (n_mean * 4/3 pi (k R)^3) - 1

with a pair search up to ``max(k_bins) * R`` around each void. The entropy
of the distribution of ``Delta(<k R)`` over the whole sample is computed at
each scale; ``denv`` is the contrast of each void at the scale ``kmax`` of
maximum entropy.

The strategy is :func:`entropy`, with the signature shared by
every strategy: ``entropy(voids, batches=1, **kwargs)``;
settings it does not use are accepted in ``kwargs`` and ignored.

Usage::

    from voidfindertk.core.frameworks.strategies.denv import _entropy

    denv = _entropy.entropy(voids, batches=5, k_bins=np.arange(1, 3, 0.01))
"""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

from scipy.interpolate import CubicSpline
from scipy.stats import entropy as shannon_entropy

from .plots import DeltaEnvPlotter
from ....voids.properties import DeltaEnv
from .....utils import format_outputs

# =============================================================================
# STRATEGY
# =============================================================================


def entropy(
    voids,
    batches=1,
    *,
    k_bins=np.arange(1, 2.5, 0.01),
    discretization_bins=np.arange(-0.8, 1, 0.1),
    **kwargs,
):
    """Environment density contrast at the scale of maximum entropy.

    Uses ``voids.properties_.radius`` (voids with a NaN radius get a NaN
    ``denv``). The entropy analysis is stored in
    ``DeltaEnv.entropy_analysis``, with the contrasts in units of the
    radius: ``integrated_delta`` is ``Delta(<k R)`` at ``dist = k_bins``
    and the normalisation radius is 1.

    Parameters
    ----------
    voids : VoidsABC
        ``VoidsSingle`` or ``VoidsEnsemble``.
    batches : int, default 1
        Number of batches for the pair search (per catalogue, for an
        ensemble).
    k_bins : array_like, optional
        Scales, in units of the radius, where the contrast and its entropy
        are evaluated; their maximum sets the extent of the search.
        Default ``np.arange(1, 2.5, 0.01)``.
    discretization_bins : array_like, optional
        Bins of the contrast used to compute the entropy at each scale.
        Default ``np.arange(-0.8, 1, 0.1)``.
    **kwargs
        Other settings, not used by this strategy: they are accepted and
        ignored, so every strategy can be called with the same settings.

    Returns
    -------
    DeltaEnv
    """
    k_bins = np.asarray(k_bins)
    discretization_bins = np.asarray(discretization_bins)

    radius = np.asarray(voids.properties_.radius, dtype=float)
    index = np.where(radius > 0)[0]  # voids with a valid (not NaN) radius

    delta_k = np.full((len(voids), len(k_bins)), np.nan)
    if index.size:  # no valid radius at all: every denv (and kmax) NaN
        delta_k[index] = integrated_delta_at_scales(
            voids.filter_by_index(index), batches, k_bins
        )

    analysis = entropy_analysis(delta_k, radius, k_bins, discretization_bins)
    return DeltaEnv(
        denv=denv_at_kmax(delta_k, k_bins, analysis.kmax),
        entropy_analysis=analysis,
    )


# =============================================================================
# RESULT
# =============================================================================


@attrs.define
class EntropyAnalysis:
    """Sample-level result of the entropy method that defines ``denv``.

    A data container (not a strategy): it is stored in
    ``DeltaEnv.entropy_analysis`` and saved with the sample. Everything is
    stored as numbers; the normalised profiles (splines) are rebuilt on
    demand (:attr:`norm_profiles`).

    Attributes
    ----------
    kmax, entropymax : float
        Scale (in units of the radius) of maximum entropy, and that entropy.
    entropy : numpy.ndarray, shape (n_k,)
        Entropy at each scale of ``k_bins``.
    k_bins : numpy.ndarray, shape (n_k,)
    discretization_bins : numpy.ndarray
        Bins used to compute the entropy at each scale.
    threshold_radius : numpy.ndarray, shape (n_voids,)
        Radius of each void used to normalise its profile.
    integrated_delta : numpy.ndarray, shape (n_voids, n_bins)
        Individual integrated density profiles (not interpolated).
    dist : numpy.ndarray, shape (n_bins,)
        Radial positions where ``integrated_delta`` is evaluated.
    """

    kmax: float = attrs.field(converter=float)
    entropymax: float = attrs.field(converter=float)
    entropy: np.ndarray = attrs.field(converter=np.asarray)
    k_bins: np.ndarray = attrs.field(converter=np.asarray)
    discretization_bins: np.ndarray = attrs.field(converter=np.asarray)
    threshold_radius: np.ndarray = attrs.field(converter=np.asarray)
    integrated_delta: np.ndarray = attrs.field(
        converter=lambda v: np.asarray(v, dtype=float)
    )
    dist: np.ndarray = attrs.field(converter=lambda v: np.asarray(v, float))

    plot: DeltaEnvPlotter = attrs.field(
        default=attrs.Factory(DeltaEnvPlotter, takes_self=True), init=False
    )

    @property
    def norm_profiles(self):
        """Normalised profiles: one CubicSpline of r / R per void (or NaN)."""
        return normalized_profiles(
            self.integrated_delta, self.dist, self.threshold_radius
        )

    def __repr__(self) -> str:
        """Return the string representation."""
        return format_outputs.repr(self_class=self)


# =============================================================================
# METHODS
# =============================================================================


def integrated_delta_at_scales(voids, batches, k_bins):
    """Delta(<k R) of every void at the scales k_bins, shape (n_voids, n_k).

    All the voids must have a valid radius.
    """
    edges = np.concatenate([[0.0], k_bins])  # from 0: includes the interior
    profiles = []
    for batch in voids.batches(batches):
        counts = batch.nn_search(
            r_min=0.0,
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


def entropy_analysis(delta_k, radius, k_bins, discretization_bins):
    """Entropy of Delta(<k R) over the sample at each scale and its maximum.

    ``delta_k`` holds Delta(<k R) of every void at every k of ``k_bins``
    (NaN rows for voids without a radius). The contrasts are stored as
    profiles in units of the radius: distances ``k_bins``, radius 1.
    """
    entropy_k = entropy_per_scale(delta_k, discretization_bins)
    kmax, entropymax = find_kmax(entropy_k, k_bins)
    return EntropyAnalysis(
        kmax=kmax,
        entropymax=entropymax,
        entropy=entropy_k,
        k_bins=k_bins,
        discretization_bins=discretization_bins,
        # Contrasts already in units of the radius: normalise by 1 (NaN for
        # voids without a radius, as their profiles).
        threshold_radius=np.where(np.isfinite(radius), 1.0, np.nan),
        integrated_delta=delta_k,
        dist=k_bins,
    )


def entropy_per_scale(delta_k, discretization_bins):
    """Shannon entropy of the contrast distribution at each scale.

    Shannon entropy of the distribution of the contrast at each scale (column
    of ``delta_k``), ignoring the all-NaN rows.
    """
    rows = delta_k[~np.isnan(delta_k).all(axis=1)]
    return np.array(
        [histogram_entropy(column, discretization_bins) for column in rows.T]
    )


def histogram_entropy(values, bins):
    """Shannon entropy of the histogram of ``values`` in ``bins``."""
    counts, _ = np.histogram(values, bins=bins)
    return shannon_entropy(counts / counts.sum())


def find_kmax(entropy_k, k_bins):
    """``(kmax, entropymax)``: the scale of maximum entropy and its value.

    Scales with an undefined (NaN) entropy are ignored; if it is undefined
    at every scale (no void has a radius), both are NaN.
    """
    if np.isnan(entropy_k).all():
        return np.nan, np.nan
    idx_max = np.nanargmax(entropy_k)
    return k_bins[idx_max], entropy_k[idx_max]


def denv_at_kmax(delta_k, k_bins, kmax):
    """Contrast of each void at the scale kmax.

    Contrast of each void at the scale kmax (all NaN if kmax is NaN: no void
    has a radius).
    """
    if np.isnan(kmax):
        return np.full(len(delta_k), np.nan)
    return delta_k[:, np.flatnonzero(k_bins == kmax)[0]]


def normalized_profiles(integrated_delta, dist, threshold_radius):
    """One CubicSpline of the profile in r / R per void.

    One CubicSpline of the profile in r / R per void (NaN if its radius is not
    finite).
    """
    profiles = []
    for prof, radius in zip(integrated_delta, threshold_radius):
        dist_norm = np.divide(
            dist,
            radius,
            out=np.full_like(dist, np.nan, dtype=float),
            where=np.isfinite(radius),
        )
        if np.all(np.isnan(dist_norm)):
            profiles.append(np.nan)
        else:
            profiles.append(CubicSpline(dist_norm, prof, extrapolate=(-1, 0)))
    return profiles
