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

"""Integrated Density Framework."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np


from .radius import integrated_delta_radius
from .denv import DeltaEnvCalculator
from .tracers import find_tracers
from ..framework_abc import FrameworksABC
from ...voids.properties import Radius, DeltaEnv, Tracers
from ...binning import BinsScheeme
from ...voids.stats import VoidStatistics

# =============================================================================
# INTEGRATE DENSITY FRAMEWORK
# =============================================================================


def _default_k_bins():
    return np.arange(1, 2.5, 0.01)


def _default_discretization_bins():
    return np.arange(-0.8, 1, 0.1)


@attrs.define
class IntegratedDensityFramework(FrameworksABC):
    """Integrated Density Framework.

    * ``radius``: largest distance at which the integrated density contrast
      of the void is still below ``delta`` (searched up to the last radial
      bin).
    * ``denv``: individual integrated density profiles (``VoidStatistics``,
      radial bins) normalised by the radius; the scale ``kmax`` that
      maximises the entropy of the normalised profiles over the WHOLE
      sample is found, and ``denv`` is each profile at ``kmax``. The entropy
      analysis is stored in ``framework_analysis_.denv``.
    * ``tracers``: tracers within the radius of each void.

    Densities are normalised with ``voids.mean_density`` (for an ensemble,
    the density of the whole ensemble).

    Parameters
    ----------
    bins_scheeme : BinsScheeme
        Its ``radial_bins`` set the profiles used for ``denv`` and the
        extent of the radius search.
    delta : float, default -0.8
        Integrated density contrast that defines the radius.
    k_bins : array_like, optional
        Scales (in units of the radius) where the entropy is evaluated.
    discretization_bins : array_like, optional
        Bins used to compute the entropy of the profiles at each scale.
    """

    _bins_scheeme: BinsScheeme = attrs.field(
        validator=attrs.validators.instance_of(BinsScheeme)
    )
    _delta: float = attrs.field(default=-0.8, converter=float)
    _k_bins: np.ndarray = attrs.field(
        factory=_default_k_bins, converter=np.asarray
    )
    _discretization_bins: np.ndarray = attrs.field(
        factory=_default_discretization_bins, converter=np.asarray
    )

    @_bins_scheeme.validator
    def _check_radial_bins(self, attribute, value):
        if value.radial_bins is None:
            raise ValueError(
                "IntegratedDensityFramework needs bins_scheeme.radial_bins."
            )

    @property
    def bins_scheeme(self):
        return self._bins_scheeme

    @property
    def delta(self):
        return self._delta

    def radius(self, voids, batches=1):
        r_max = float(np.max(self._bins_scheeme.radial_bins))
        mean_dens = float(voids.mean_density)
        radius = []
        for batch, counts in voids.search_batches(
            batches, r_min=0.0, r_max=r_max, search_type="fixed_scale"
        ):
            radius.append(
                integrated_delta_radius(
                    distances=list(counts.dist),
                    delta_threshold=self._delta,
                    mean_dens=mean_dens,
                )
            )
            del batch, counts
        return Radius(
            radius=np.concatenate(radius), catalogue_volume=voids.volume
        )

    def denv(self, voids, batches=1):
        radial_bins = self._bins_scheeme.radial_bins
        stats = VoidStatistics(BinsScheeme(radial_bins=radial_bins))
        profiles = stats(voids, batches=batches).single()

        calculator = DeltaEnvCalculator(
            integrated_delta=profiles.integrated_density,
            dist=radial_bins.mids,
        )
        denv = calculator.entropy_pipeline(
            threshold_radius=np.asarray(voids.properties_.radius),
            k_bins=self._k_bins,
            discretization_bins=self._discretization_bins,
        )
        return (
            DeltaEnv(denv=denv, catalogue_volume=voids.volume),
            calculator.entropy_analysis,
        )

    def tracers(self, voids, batches=1):
        return Tracers(tracers=find_tracers(voids, batches=batches))
