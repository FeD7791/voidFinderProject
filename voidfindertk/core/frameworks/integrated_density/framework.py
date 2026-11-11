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

# =============================================================================
# INTEGRATE DENSITY FRAMEWORK
# =============================================================================

@attrs.define
class IntegratedDensityFramework(FrameworksABC):
    """Integrated Density Framework."""

    _delta:float = attrs.field(default=-0.8)

    @property
    def delta(self):
        return self._delta


    def _radius(self, voids, **kwargs) -> Radius:

        if voids.counts_ is None:
            voids_ = voids.perform_nn_search(**kwargs)
        else:
            voids_ = voids

        radius = integrated_delta_radius(
            distances=voids_.counts_.dist,
            delta_threshold=self._delta,
            mean_dens=voids.box.rho_med_
        )
        return Radius(radius=radius, catalogue_volume=voids.box.size**3)

    def _denv(self, voids, batches:int, bins:BinsScheeme) -> DeltaEnv:

        profiles = voids.stats.single.profiles()
        
        if profiles.integrated_density is None:
            voids.stats.single.update(
                voids=voids,
                batches=batches,
                prefilter_index=None
            )

        denvcalc = DeltaEnvCalculator(
            integrated_delta=voids.stats.single.profiles.integrated_density,
            dist=bins.radial_bins.mids
        )

        # Employ the radius definition of this framework previously calculated
        denv = denvcalc.entropy_pipeline(
            threshold_radius=voids.properties_.radius.radius
            )
        
        return DeltaEnv(denv=denv, catalogue_volume=voids.box.size**3)

    def _tracers(self, voids):
        tracers = find_tracers(voids=voids)
        return Tracers(tracers=tracers)

    def _velocity(self):
        pass

    def _ellipticity(self):
        pass




