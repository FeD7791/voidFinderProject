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

"""Delta environment property calculator."""


# =============================================================================
# IMPORTS
# =============================================================================


from types import SimpleNamespace

import attrs

from scipy.interpolate import CubicSpline

from scipy.optimize import brentq

from scipy.stats import entropy

import numpy as np



from .plots import DeltaEnvPlotter
from .....utils.format_outputs import Namespace, repr
from .....utils.validators import isinstance_of
from ..properties_abc import PropertiesABC
from ..void_stacking import BinArray


# =============================================================================
# METHOD
# =============================================================================


def entropy_(mean_dens, bins=5):
    counts, _ = np.histogram(
                mean_dens,
                bins=bins,
                )
    


    p = counts / counts.sum()

    H = entropy(p)
    return H








@attrs.define
class DeltaEnvCalculator:
    _integrated_delta:list | np.ndarray = attrs.field()
    _dist: np.ndarray = attrs.field()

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

        profiles = [
            CubicSpline(
                self._dist / radius , prof, extrapolate=(-1, 0)
                ) for prof, radius in zip(
                    self._integrated_delta, threshold_radius)
            ]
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
        
        h = np.array(
            [
                entropy_(
                    delta_k, bins=discretization_bins
                    ) for delta_k in delta_k_matrix.T]
                    )
        return h
    
    def find_kmax(self, entropy, k_bins):
        """This function finds the k value that maximizes the entropy."""

        idx_max = np.argmax(entropy)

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
            "norm_profiles": norm_profiles,
            "dist": self._dist,
            "discretization_bins": discretization_bins,
            "threshold_radius": threshold_radius
        }

        return DeltaEnv(
            denv=np.concatenate(denv),
            extra=Namespace(extra)
        )


@attrs.define
class DeltaEnv(PropertiesABC):
    _denv:np.ndarray = attrs.field()
    _extra:Namespace = attrs.field()

    @property
    def denv(self):
        return self._denv
    @property
    def extra(self):
        return self._extra
    
    def __repr__(self) -> str:
        return repr(self_class=self)
    

    def filter_by_index(self, index: int | list | np.ndarray):
        denv = super()._filter_by_index(property=self._denv, index=index)
        return DeltaEnv(
            denv=denv,
            extra=self._extra
        )
    
    def filter_by(self, min, max):
        index = super()._filter_by(property=self._denv, min=min, max=max)
        return index


    def distribution(self, bins:BinArray, catalogue_volume:float):

        isinstance_of(bins, BinArray, "bins")
        isinstance_of(catalogue_volume, (int, float), "catalogue_volume")

        hist_counts = np.histogram(self.denv, bins=bins)[0]


        vef = hist_counts / (catalogue_volume * np.diff(bins))
        error = vef / np.sqrt(hist_counts)
        error_pos = np.log10(vef + error) - np.log10(vef)
        error_neg = np.log10(vef) - np.log10(vef - error)
        mask = (
        (vef > 0.0) &
        (error_pos > 0.0) &
        (error_neg > 0.0) &
        np.isfinite(vef) &
        np.isfinite(error_pos) &
        np.isfinite(error_neg)
        )

        return Namespace(
            vef=np.log10(vef[mask]),
            err_pos=error_pos[mask],
            err_neg=error_neg[mask],
            mask=mask
        )


    plot = attrs.field(
        init=False,
        default=attrs.Factory(DeltaEnvPlotter, takes_self=True
        ))



# =============================================================================
# UTILS
# =============================================================================


def _single_delta_k(
        norm_delta_prof, # Esta es una funcion interpolada
        k_bins:np.ndarray,
        ) -> np.ndarray:
    """Profiles must be normalized when using this function."""

    return norm_delta_prof(k_bins)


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