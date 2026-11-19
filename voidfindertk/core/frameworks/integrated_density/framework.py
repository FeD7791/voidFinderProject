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

from types import SimpleNamespace


import attrs

import numpy as np


from .radius import integrated_delta_radius
from .denv import DeltaEnvCalculator
from ..framework_abc import FrameworksABC
from ..shared_counts import SharedCounts
from ...voids.properties import Radius, DeltaEnv, Tracers
from ...binning import BinArray, BinsScheeme
from ...voids.stats import VoidSums, VoidStatisticsResult

# =============================================================================
# SHARED COUNTS
# =============================================================================


@attrs.define
class IntegratedDensityCounts(SharedCounts):
    """One fixed-scale pair search per batch, up to the last radial bin.

    From each batch it keeps:

    * the radius of each void: largest distance at which the integrated
      density contrast is still below ``delta`` (NaN if never);
    * the radial tracer counts of each void (for the denv profiles);
    * the tracers within that radius (none if the radius is NaN).
    """

    radial_bins: BinArray = attrs.field(kw_only=True)
    delta: float = attrs.field(kw_only=True, converter=float)

    def _run(self):
        r_max = float(np.max(self.radial_bins))
        mean_dens = float(self.voids.mean_density)
        # Only the radial counts are needed: no velocities, no 2D maps.
        radial_only = BinsScheeme(radial_bins=self.radial_bins)

        radius, sums, tracers = [], [], []
        bar = self.progress_bar("IntegratedDensityFramework")
        try:
            for batch, counts in self.voids.search_batches(
                self.batches,
                r_min=0.0,
                r_max=r_max,
                search_type="fixed_scale",
                nn_search_method="kdtree_tree_bubble",
            ):
                batch_radius = integrated_delta_radius(
                    distances=list(counts.dist),
                    delta_threshold=self.delta,
                    mean_dens=mean_dens,
                )
                radius.append(batch_radius)
                sums.append(VoidSums.from_counts(counts, radial_only))
                tracers.extend(
                    np.asarray(index, dtype=np.int64)[np.asarray(dist) <= r]
                    for index, dist, r in zip(
                        counts.index, counts.dist, batch_radius
                    )
                )
                del batch, counts
                bar.update(1)
        finally:
            bar.close()

        return SimpleNamespace(
            radius=np.concatenate(radius),
            sums=VoidSums.concatenate(sums),
            tracers=tracers,
        )

    def radius(self):
        """Radius of each void, shape (n_voids,)."""
        return self.results().radius

    def denv(self):
        """Radial counts of each void and their radii: ``(sums, radius)``."""
        results = self.results()
        return results.sums, results.radius

    def tracers(self):
        """Tracers within the radius of each void (index arrays)."""
        return self.results().tracers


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
    * ``denv``: individual integrated density profiles (radial bins)
      normalised by the radius; the scale ``kmax`` that maximises the
      entropy of the normalised profiles over the WHOLE sample is found, and
      ``denv`` is each profile at ``kmax``. The entropy analysis (with the
      individual profiles) is stored in ``DeltaEnv.entropy_analysis``.
    * ``tracers``: tracers within the radius of each void.

    The three properties come from the same pair search
    (:class:`IntegratedDensityCounts`): applying the framework runs it once.
    Each property method also works on its own, running its own search.

    Densities are normalised with ``voids.mean_density`` (for an ensemble,
    the density of the whole ensemble).

    Parameters
    ----------
    bins_scheeme : BinsScheeme
        Its ``radial_bins`` set the profiles used for ``denv`` and the
        extent of the pair search.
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

    # ---- shared search ----------------------------------------------------
    def shared_counts(self, voids, batches):
        return IntegratedDensityCounts(
            voids,
            batches,
            radial_bins=self._bins_scheeme.radial_bins,
            delta=self._delta,
        )

    def _shared(self, voids, batches, shared):
        """The given SharedCounts (checked) or a new one for this call."""
        if shared is None:
            return self.shared_counts(voids, batches)
        shared.check(voids)
        return shared

    # ---- properties -------------------------------------------------------
    def radius(self, voids, batches=1, shared=None):
        shared = self._shared(voids, batches, shared)
        return Radius(radius=shared.radius())

    def denv(self, voids, batches=1, shared=None):
        sums, radius = self._shared(voids, batches, shared).denv()

        profiles = VoidStatisticsResult(
            bins_scheeme=BinsScheeme(
                radial_bins=self._bins_scheeme.radial_bins
            ),
            sums=sums,
            volume=voids.volume,
            n_tracers=voids.n_tracers,
            catalogue_id=voids.catalogue_id,
            properties_=voids.properties_,
        ).single()

        calculator = DeltaEnvCalculator(
            integrated_delta=profiles.integrated_density,
            dist=self._bins_scheeme.radial_bins.mids,
        )
        denv = calculator.entropy_pipeline(
            threshold_radius=radius,
            k_bins=self._k_bins,
            discretization_bins=self._discretization_bins,
        )
        return DeltaEnv(
            denv=denv, entropy_analysis=calculator.entropy_analysis
        )

    def tracers(self, voids, batches=1, shared=None):
        shared = self._shared(voids, batches, shared)
        return Tracers(tracers=shared.tracers())
