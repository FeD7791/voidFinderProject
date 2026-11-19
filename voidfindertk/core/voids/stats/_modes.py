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

"""Void statistics: individual binned sums, profiles and stacking.

Usage::

    stats = VoidStatistics(bins_scheeme=bins)(voids, batches=4)
    single = stats.single()                    # one profile per void
    stacked = stats.stacked(bins_properties)   # stacked by property bins
    groups = stats.stack([idx_a, idx_b])       # any custom grouping

``voids`` is any ``VoidsABC`` (``VoidsSingle`` or ``VoidsEnsemble``). The
pair search runs once, batch by batch; only the binned sums of every void
are kept, so profiles and any number of stackings are computed afterwards
without searching again.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import warnings

import attrs

import numpy as np

from tqdm.auto import tqdm

from ._sums import VoidSums, check_void_velocity
from .profiles import compute_profiles
from ..voids_abc import VoidsABC
from ..properties import GlobalProperties
from ...binning import BinsProperties, BinsScheeme
from ....utils import format_outputs


# =============================================================================
# VOID STATISTICS
# =============================================================================


@attrs.define
class VoidStatistics:
    """Compute the binned sums of every void of a sample.

    Parameters
    ----------
    bins_scheeme : BinsScheeme
        Which quantities to accumulate: radial bins (densities and, when
        available, velocities), (mu, s) and/or (sigma, pi) bins. Distances
        are in the same units as the box (fixed scale).

    Notes
    -----
    With radial bins, velocity profiles are computed whenever the box has
    tracer velocities: always in the observer frame, and in the void frame
    when the voids carry a ``velocity`` property (a float array of shape
    ``(n_voids, 3)``). A box without velocities gives density profiles only.
    """

    _bins_scheeme: BinsScheeme = attrs.field(
        validator=attrs.validators.instance_of(BinsScheeme)
    )

    @_bins_scheeme.validator
    def _check_some_bins(self, attribute, value):
        if (
            value.radial_bins is None
            and value.mu_s_bins is None
            and value.sigma_pi_bins is None
        ):
            raise ValueError(
                "bins_scheeme needs radial_bins, mu_s_bins or sigma_pi_bins."
            )

    @property
    def bins_scheeme(self):
        return self._bins_scheeme

    @property
    def max_scale(self):
        """Largest distance from a void center reached by the bins."""
        scheme = self._bins_scheeme
        scales = []
        if scheme.radial_bins is not None:
            scales.append(np.max(scheme.radial_bins))
        if scheme.mu_s_bins is not None:
            scales.append(np.max(scheme.mu_s_bins[1]))
        if scheme.sigma_pi_bins is not None:
            scales.append(
                np.hypot(
                    np.max(np.abs(scheme.sigma_pi_bins[0])),
                    np.max(np.abs(scheme.sigma_pi_bins[1])),
                )
            )
        return float(max(scales))

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    def __call__(self, voids, batches=1, progress=False, **nn_search_kwargs):
        """Run the pair search batch by batch and keep the binned sums.

        Parameters
        ----------
        voids : VoidsABC
            ``VoidsSingle`` or ``VoidsEnsemble``.
        batches : int, default 1
            Number of batches (per catalogue, for an ensemble).
        progress : bool, default False
            Show a progress bar (``tqdm``) over the batches searched. For an
            ensemble, the total is ``voids.n_batches(batches)``: every
            catalogue's batches.
        **nn_search_kwargs
            Passed to ``voids.search_batches``. Defaults: ``r_min=0``,
            ``r_max=self.max_scale``, ``search_type="fixed_scale"``.

        Returns
        -------
        VoidStatisticsResult
        """
        if not isinstance(voids, VoidsABC):
            raise TypeError(
                "voids must be a VoidsSingle or VoidsEnsemble, "
                f"got {type(voids).__name__}"
            )
        nn_search_kwargs.setdefault("r_min", 0.0)
        nn_search_kwargs.setdefault("r_max", self.max_scale)
        nn_search_kwargs.setdefault("search_type", "fixed_scale")
        if (
            nn_search_kwargs["search_type"] == "fixed_scale"
            and nn_search_kwargs["r_max"] < self.max_scale
        ):
            warnings.warn(
                f"r_max={nn_search_kwargs['r_max']} is smaller than the "
                f"largest bin scale ({self.max_scale}); outer bins will be "
                "underpopulated.",
                stacklevel=2,
            )

        if "velocity" in voids.properties_.to_dict:  # fail before searching
            check_void_velocity(voids.properties_.velocity, len(voids))

        # The bar is updated by hand (not wrapping the generator): wrapping it
        # would keep the previous batch and its counts alive during the next
        # search.
        bar = tqdm(
            total=voids.n_batches(batches),
            desc="VoidStatistics",
            unit="batch",
            disable=not progress,
        )
        parts = []
        try:
            for batch, counts in voids.search_batches(
                batches, **nn_search_kwargs
            ):
                parts.append(
                    VoidSums.from_counts(
                        counts,
                        self._bins_scheeme,
                        box=batch.box,
                        void_velocity=_void_velocity_of(batch),
                    )
                )
                del batch, counts
                bar.update(1)
        finally:
            bar.close()

        return VoidStatisticsResult(
            bins_scheeme=self._bins_scheeme,
            sums=VoidSums.concatenate(parts),
            volume=voids.volume,
            n_tracers=voids.n_tracers,
            catalogue_id=voids.catalogue_id,
            properties_=voids.properties_,
        )


# =============================================================================
# RESULT
# =============================================================================


@attrs.define(frozen=True, repr=False)
class VoidStatisticsResult:
    """Binned sums of every void plus the sample context to normalise them.

    Rows of ``sums`` follow the order of the sample (``properties_``,
    ``catalogue_id``).
    """

    bins_scheeme: BinsScheeme = attrs.field()
    sums: VoidSums = attrs.field()
    volume: float = attrs.field(converter=float)
    n_tracers: int = attrs.field(converter=int)
    catalogue_id: np.ndarray = attrs.field(converter=np.asarray)
    properties_: GlobalProperties = attrs.field()

    def __attrs_post_init__(self):
        if len(self.catalogue_id) != len(self.sums):
            raise ValueError(
                f"catalogue_id has {len(self.catalogue_id)} entries but "
                f"there are sums for {len(self.sums)} voids."
            )

    def __len__(self):
        return len(self.sums)

    def __repr__(self):
        return (
            f"<VoidStatisticsResult {len(self)}V, "
            f"quantities={sorted(self.sums.data)}>"
        )

    @property
    def n_voids(self):
        return len(self)

    @property
    def mean_density(self):
        """Mean tracer density of the sample, used to normalise."""
        return self.n_tracers / self.volume

    def single(self):
        """Profile of every void (no correlation maps).

        Returns
        -------
        StackedProfiles
            Each profile has shape ``(n_voids, n_bins)``.
        """
        n_voids, sums = self.sums.individual()
        return compute_profiles(
            n_voids, sums, self.bins_scheeme, self.mean_density, maps=False
        )

    def stack(self, indexes):
        """Stacked profiles of arbitrary groups of voids.

        Parameters
        ----------
        indexes : sequence of index arrays
            One array of void indices per group.

        Returns
        -------
        StackedProfiles
            Each profile has shape ``(n_groups, ...)``. Empty groups give
            NaN densities.
        """
        n = len(self)
        for i, idx in enumerate(indexes):
            idx = np.asarray(idx)
            if idx.size and (idx.min() < 0 or idx.max() >= n):
                raise IndexError(f"Group {i} has indices out of [0, {n}).")
        n_voids, sums = self.sums.group(indexes)
        return compute_profiles(
            n_voids, sums, self.bins_scheeme, self.mean_density, maps=True
        )

    def stacked(self, bins_properties):
        """Stack by bins of one or more properties.

        Parameters
        ----------
        bins_properties : BinsProperties
            For each property with bins, voids are grouped with
            ``properties_.<name>.filter_by_bins``.

        Returns
        -------
        Namespace
            One ``StackedProfiles`` per property name.
        """
        if not isinstance(bins_properties, BinsProperties):
            raise TypeError(
                "bins_properties must be a BinsProperties, "
                f"got {type(bins_properties).__name__}"
            )
        props = self.properties_.to_dict
        out = {}
        for name, bins in bins_properties.to_dict.items():
            if name not in props:
                raise KeyError(f"Property {name!r} is not in properties_.")
            prop = props[name]
            if len(prop) != len(self):
                raise ValueError(
                    f"Property {name!r} has {len(prop)} entries but there "
                    f"are {len(self)} voids."
                )
            out[name] = self.stack(prop.filter_by_bins(bins))
        return format_outputs.Namespace(**out)


# =============================================================================
# UTILITIES
# =============================================================================


def _void_velocity_of(batch):
    """Velocity of the voids of a batch as a (n, 3) array, or None."""
    velocity = batch.properties_.to_dict.get("velocity")
    return None if velocity is None else np.asarray(velocity)
