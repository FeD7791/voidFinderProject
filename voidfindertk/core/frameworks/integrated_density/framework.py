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
import gc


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

@attrs.define
class IntegratedDensityFramework(FrameworksABC):
    """Integrated Density Framework."""

    _delta:float = attrs.field(default=-0.8)

    @property
    def delta(self):
        return self._delta


    def radius(
            self,
            voids,
            batches,
            *,
            r_min,
            r_max,
            search_type="scaled_radius",
            min_image_conv=True,
            filter_unique=True,
            nn_search_method="grispy_bubble",
            **kwargs
            ) -> Radius:
        


        batch_index = np.array_split(np.arange(len(voids)), batches)

        radius_ = []
        for idx in batch_index:

            voids_ = voids.filter_by_index(idx)

            voids_ = voids_.perform_nn_search(
                r_min=r_min,
                r_max=r_max,
                search_type=search_type,
                min_image_conv=min_image_conv,
                filter_unique=filter_unique,
                nn_search_method=nn_search_method,
                )


            radius = integrated_delta_radius(
                distances=voids_.counts_.dist,
                delta_threshold=self._delta,
                mean_dens=voids.box.rho_med_
            )

            radius_.append(radius)

            del voids_
            gc.collect()

        return Radius(
            radius=np.concatenate(radius_),
            catalogue_volume=voids.box.size**3
            )

    def denv(self, voids, batches:int, bins:BinsScheeme, **kwargs) -> DeltaEnv:

        vs = VoidStatistics(bins_scheeme=bins)
        vs.update(voids=voids, batches=batches, prefilter_index=None)

        profiles = vs.profiles()


        denvcalc = DeltaEnvCalculator(
            integrated_delta=profiles.single.integrated_density,
            dist=bins.radial_bins.mids
        )

        # Employ the radius definition of this framework previously calculated
        denv = denvcalc.entropy_pipeline(
            threshold_radius=voids.properties_.radius
            )
        
        del vs
        del profiles
        gc.collect()

        return DeltaEnv(denv=denv, catalogue_volume=voids.box.size**3)

    def tracers(self, voids, **kwargs):
        tracers = find_tracers(voids=voids)
        return Tracers(tracers=tracers)

    def velocity(self, voids):
        pass

    def ellipticity(self, voids):
        pass




