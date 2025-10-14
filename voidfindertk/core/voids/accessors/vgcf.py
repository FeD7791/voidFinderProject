#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================

"""Void-Galaxy Correlation Function Module."""

# =============================================================================
# IMPORTS
# =============================================================================


from . import estimators
from ....utils import coordinates


# =============================================================================
# FUNCTIONS
# =============================================================================


def interface(counts, radius, box, profile_type):
    """Interface selection for estimator method."""
    xyz = counts.xyz  # This are: x - x_c

    mus = coordinates.MuS(normalized_distance_vectors=xyz)
    sigmapi = coordinates.SigmaPi(normalized_distance_vectors=xyz)

    factor = len(xyz) * box.rho_med_

    if profile_type == "fixed_scale":
        estimator = estimators.PeeblesHauserFixedScale(
            dd_mu_s=mus,
            dd_sigma_pi=sigmapi,
            n_tracers_div_rho_med=factor,
            dr_mu_s=None,
            dr_sigma_pi=None,
            rd_mu_s=None,
            rd_sigma_pi=None,
            rr_mu_s=None,
            rr_sigma_pi=None,
        )
    if profile_type == "scaled_radius":
        estimator = estimators.PeeblesHauserScaledRadius(
            dd_mu_s=mus,
            dd_sigma_pi=sigmapi,
            dr_factor=factor,
            dr_mu_s=None,
            dr_sigma_pi=None,
            rd_mu_s=None,
            rd_sigma_pi=None,
            rr_mu_s=None,
            rr_sigma_pi=None,
            radius=radius,
        )

    return estimator
