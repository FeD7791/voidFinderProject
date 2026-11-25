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

# =============================================================================
# IMPORTS
# =============================================================================

from types import SimpleNamespace


import attrs

import numpy as np

from scipy.interpolate import CubicSpline

from scipy.optimize import brentq

from scipy.stats import entropy


from .plots import DeltaEnvPlotter
from .....utils.format_outputs import repr


# =============================================================================
# METHODS
# =============================================================================










@attrs.define
class EntropyAnalysis:
    """Sample-level result of the entropy method that defines ``denv``.

    Everything is stored as numbers, so it can be saved with the sample.
    The normalised profiles (splines) are rebuilt on demand from the
    individual integrated density profiles, their radial positions and the
    threshold radii (:attr:`norm_profiles`).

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
        Radial positions where ``integrated_delta`` is evaluated (the radial
        binning; for the integrated density framework, the bin mids).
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

    plot:DeltaEnvPlotter = attrs.field(
        default=attrs.Factory(DeltaEnvPlotter, takes_self=True), init=False
    )

    @property
    def norm_profiles(self):
        """Normalised profiles: one CubicSpline of r / R per void (or NaN)."""
        return DeltaEnvCalculator(
            integrated_delta=self.integrated_delta, dist=self.dist
        ).normalized_delta_profiles(self.threshold_radius)

    def __repr__(self) -> str:
        return repr(self_class=self)





@attrs.define
class DeltaEnvCalculator:
    _integrated_delta:list | np.ndarray = attrs.field()
    _dist: np.ndarray = attrs.field()

    entropy_analysis:EntropyAnalysis = attrs.field(init=False)

    @property
    def integrated_delta(self):
        return self._integrated_delta
    @property
    def dist(self):
        return self._dist
    
    def __repr__(self) -> str:
        return repr(self_class=self)

    def get_threshold_radius(self, delta_threshold:float) -> np.ndarray:
        return _get_radius(
            radius=self._dist,
            profile=self._integrated_delta,
            zero=delta_threshold
            )
    

    def normalized_delta_profiles(self, threshold_radius:np.ndarray) -> list:
        """This function normalizes the delta profiles by the threshold radius."""

        profiles = []

        for prof, radius in zip(self._integrated_delta, threshold_radius):
            dist_norm = np.divide(
                self._dist,
                radius,
                out=np.full_like(self._dist, np.nan, dtype=float),
                where=np.isfinite(radius)
            )

            if not np.all(np.isnan(dist_norm)):
                profiles.append(
                    CubicSpline(dist_norm, prof, extrapolate=(-1, 0))
                )
            else:
                profiles.append(np.nan)
        return profiles


    def delta_k(
            self,
            norm_profiles:list,
            k_bins=np.arange(1, 2.5, 0.01)
            ) -> np.ndarray:
        """This function calculates the delta_k for each void."""
        
        delta_k = [
            _single_delta_k(
                norm_delta_prof=prof,
                k_bins=k_bins,
                ) for prof in norm_profiles
                ]
        delta_k_matrix = np.vstack(delta_k)

        return delta_k_matrix

    
    def entropy(
            self, delta_k_matrix, discretization_bins=np.arange(-0.8, 1, 0.1)
            ) -> np.ndarray:
        
        # We calculate entropy with non np.nan rows
        
        # Remove np.nan rows
        mask = ~np.isnan(delta_k_matrix).all(axis=1)
        
        h = np.array(
            [
                entropy_(
                    delta_k, bins=discretization_bins
                    ) for delta_k in delta_k_matrix[mask].T]
                    )
        return h
    
    def find_kmax(self, entropy, k_bins):
        """This function finds the k value that maximizes the entropy
        (scales with an undefined, NaN, entropy are ignored). If the entropy
        is undefined at every scale (no void has a radius), kmax is NaN."""

        if np.isnan(entropy).all():
            return SimpleNamespace(kmax=np.nan, entropymax=np.nan)

        idx_max = np.nanargmax(entropy)

        return SimpleNamespace(
            kmax=k_bins[idx_max],
            entropymax=entropy[idx_max]
        )

    def entropy_pipeline(
        self,
        threshold_radius:np.ndarray,
        k_bins=np.arange(1, 2.5, 0.01),
        discretization_bins=np.arange(-0.8, 1, 0.1)
        ):

        norm_profiles = self.normalized_delta_profiles(threshold_radius)

        delta_k_matrix = self.delta_k(
            norm_profiles=norm_profiles,
            k_bins=k_bins
            )

        entropy=self.entropy(delta_k_matrix, discretization_bins)

        out_2 = self.find_kmax(entropy, k_bins)

        denv = self.delta_k(norm_profiles=norm_profiles, k_bins=out_2.kmax)

        extra = {
            "kmax": out_2.kmax,
            "entropymax": out_2.entropymax,
            "entropy": entropy,
            "k_bins": k_bins,
            "integrated_delta": self._integrated_delta,
            "dist": self._dist,
            "discretization_bins": discretization_bins,
            "threshold_radius": threshold_radius
        }

        self.entropy_analysis = EntropyAnalysis(**extra)

        return np.concatenate(denv)



# =============================================================================
# UTILS
# =============================================================================


def _single_delta_k(
        norm_delta_prof, # Esta es una funcion interpolada
        k_bins:np.ndarray,
        ) -> np.ndarray:
    """Profiles must be normalized when using this function."""

    if type(norm_delta_prof).__name__=="CubicSpline":
        return norm_delta_prof(k_bins)
    else:
        if isinstance(k_bins, np.ndarray):
            return np.full(k_bins.shape[0], np.nan)
        elif isinstance(k_bins, float | np.float32 | np.float64):
            return np.nan
        else:
            raise ValueError("Not k_bins allowed value")



def _get_radius(radius, profile, zero):

    profiles_ = []
    for prof in profile:
        prof_ = CubicSpline(radius, prof)
        def _f(x):
            return prof_(x) - zero
        try:
            root = brentq(_f, radius[0], radius[-1])
        except ValueError:
            root = np.nan
        profiles_.append(root)

    
    return np.round(profiles_, 5)



def entropy_(mean_dens, bins=5):
    counts, _ = np.histogram(
                mean_dens,
                bins=bins,
                )
    


    p = counts / counts.sum()

    H = entropy(p)
    return H