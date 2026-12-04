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

    out = voids.stats(radial_bins=np.linspace(0, 60, 31), batches=4)
    out.single, out.stacked                    # see ``void_statistics``

    stats = VoidStatistics(bins_scheeme=bins)(voids, batches=4)
    single = stats.single()                    # one profile per void
    stacked = stats.stacked({"radius": [10, 20, 30]})  # by property bins
    groups = stats.stack([idx_a, idx_b])       # any custom grouping

``voids`` is a ``VoidsSingle`` or a ``VoidsEnsemble``. The
pair search runs once, batch by batch; only the binned sums of every void
are kept, so profiles and any number of stackings are computed afterwards
without searching again.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import itertools
import warnings

import attrs

import numpy as np

from tqdm.auto import tqdm

from ._sums import VoidSums
from .profiles import compute_profiles
from ..properties import GlobalProperties
from ..properties.properties_abc import NumericPropertiesABC
from ...binning import BinArray, BinsScheeme
from ....utils import format_outputs, validators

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
    tracer velocities, in the observer frame and in the void frame (tracer
    velocity minus the ``velocity`` property of its void). Voids with a NaN
    velocity are left out of the void-frame profiles, which are NaN when no
    void has a known velocity. A box without velocities gives density
    profiles only.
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
        """Return the ``bins_scheeme`` attribute."""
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
        """Return the string representation."""
        return format_outputs.repr(self_class=self)

    def __call__(self, voids, batches=1, progress=False, **nn_search_kwargs):
        """Run the pair search batch by batch and keep the binned sums.

        Parameters
        ----------
        voids : VoidsSingle or VoidsEnsemble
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
        for batch, counts in voids.search_batches(batches, **nn_search_kwargs):
            parts.append(
                VoidSums.from_counts(batch, counts, self._bins_scheeme)
            )
            del batch, counts
            bar.update(1)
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
# VOIDS.STATS
# =============================================================================


def void_statistics(
    voids,
    radial_bins=np.linspace(0, 60, 31),
    mu_s_bins=(np.linspace(-1, 1, 20), np.linspace(0, 60, 31)),
    sigma_pi_bins=(np.linspace(0, 60, 31), np.linspace(0, 60, 31)),
    grid_n=12,
    batches=1,
    progress=False,
    **nn_search_kwargs,
):
    """Profiles of a void sample: ``voids.stats(...)``.

    Everything available is computed: the profile of every void, the
    stacks by the bins of every numeric property and the stacks by the
    cells of the grid of every pair of numeric properties. The distance
    bins are given directly (any iterables); the property bins are
    ``voids.distribution.bins`` (set with ``voids.distribution.set_bins``)
    and the grids are ``voids.distribution.grid(x, y)`` (default ``n``).

    Parameters
    ----------
    voids : VoidsSingle or VoidsEnsemble
    radial_bins : iterable or None
        Radial bin edges, in box units. ``None``: no radial profiles.
    mu_s_bins : (iterable, iterable) or None
        ``(mu_edges, s_edges)`` of the (mu, s) maps. ``None``: no maps.
    sigma_pi_bins : (iterable, iterable) or None
        ``(sigma_edges, pi_edges)`` of the (sigma, pi) maps. ``None``: no
        maps.
    grid_n : int
        Parts of each side of the grids (``n * n`` cells).
    batches : int, default 1
        Batches of the pair search (per catalogue, for an ensemble).
    progress : bool, default False
        Show a progress bar over the batches.
    **nn_search_kwargs
        Passed to ``VoidStatistics.__call__`` (the pair search).

    Returns
    -------
    Namespace
        - ``single``: one profile per void (``Profiles``).
        - ``stacked``: one ``Profiles`` per numeric property, stacked by
          its bins.
        - ``<x>_<y>`` for every pair of numeric properties (e.g.
          ``radius_denv``): ``{key: Profiles}``, the voids of each cell of
          ``voids.distribution.grid(x, y)`` stacked together (same keys as
          the grid; an empty cell gives NaN profiles). None of them
          without two numeric properties.
    """
    # The grids are built before the search, from the properties only.
    names = voids.distribution.names
    grids = {
        f"{x}_{y}": voids.distribution.grid(x, y, n=grid_n)
        for x, y in itertools.combinations(names, 2)
    }
    bins_scheeme = BinsScheeme(
        radial_bins=radial_bins,
        mu_s_bins=mu_s_bins,
        sigma_pi_bins=sigma_pi_bins,
    )
    result = VoidStatistics(bins_scheeme)(
        voids, batches=batches, progress=progress, **nn_search_kwargs
    )
    # Stacked by the properties and bins of voids.distribution.
    dist = voids.distribution
    stacked = {
        name: result.stack(
            dist._numeric(name).filter_by_bins(edges),
            property_binning=edges,
            property_name=name,
        )
        for name, edges in dist.bins.to_dict.items()
    }
    dist_2d = {
        name: {key: result.stack([idx]) for key, idx in cells.items()}
        for name, cells in grids.items()
    }
    return format_outputs.Namespace(
        single=result.single(),
        stacked=format_outputs.Namespace(**stacked),
        **dist_2d,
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
        """Finish the initialization after the attrs ``__init__``."""
        if len(self.catalogue_id) != len(self.sums):
            raise ValueError(
                f"catalogue_id has {len(self.catalogue_id)} entries but "
                f"there are sums for {len(self.sums)} voids."
            )

    def __len__(self):
        """Return the number of elements."""
        return len(self.sums)

    def __repr__(self):
        """Return the string representation."""
        return (
            f"<VoidStatisticsResult {len(self)}V, "
            f"quantities={sorted(self.sums.data)}>"
        )

    @property
    def n_voids(self):
        """Number of voids in the sample."""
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

    def stack(self, indexes, property_binning=None, property_name=None):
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
            n_voids,
            sums,
            self.bins_scheeme,
            self.mean_density,
            maps=True,
            property_binning=property_binning,
            property_name=property_name,
        )

    def stacked(self, bins):
        """Stack by bins of one or more numeric properties.

        Parameters
        ----------
        bins : dict or Namespace
            ``{name: bin edges}``: for each property, voids are grouped with
            ``properties_.<name>.filter_by_bins``. The edges are any
            iterable of at least 2 numbers (e.g. ``voids.distribution.bins``).

        Returns
        -------
        Namespace
            One ``Profiles`` per property name.

        Raises
        ------
        KeyError
            A name that is not in ``properties_``.
        TypeError
            A property that is not numeric (e.g. ``velocity``, a vector).
        """
        validators.isinstance_of(
            value=bins, obj=(dict, format_outputs.Namespace), name="bins"
        )
        if isinstance(bins, format_outputs.Namespace):
            bins = vars(bins)

        props = self.properties_.to_dict
        out = {}
        for name, edges in bins.items():
            if name not in props:
                raise KeyError(f"Property {name!r} is not in properties_.")
            prop = props[name]
            if not isinstance(prop, NumericPropertiesABC):
                raise TypeError(
                    f"Property {name!r} is not numeric: it can not be "
                    "stacked by bins."
                )
            if len(prop) != len(self):
                raise ValueError(
                    f"Property {name!r} has {len(prop)} entries but there "
                    f"are {len(self)} voids."
                )
            edges = BinArray(edges)
            out[name] = self.stack(
                prop.filter_by_bins(edges),
                property_binning=edges,
                property_name=name,
            )
        return format_outputs.Namespace(**out)
