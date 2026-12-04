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

"""Periodic void catalogues: single box vs. ensemble of boxes.

It does not replace ``voids.py`` (kept for compatibility with old
pickles). The common interface is ``voids_abc.VoidsABC``.

Concepts
--------
VoidsSingle
    One catalogue found in one periodic box. Its volume is ``box.size**3``.
VoidsEnsemble
    Several catalogues treated as one sample. Members are NOT kept in memory:
    the ensemble stores how to load each one (a source, see
    ``voidfindertk.io``), a small description of it, and the concatenated
    per-void properties.
    Volume and number of tracers are the sums over members.
Batch
    A piece of a ``VoidsSingle`` used only to bound memory (e.g. during the
    pair search). A batch is NOT a catalogue: it is always produced by
    ``batches(n)`` and its volume must never be accumulated. Normalisations
    (volume, mean density) must always be read from the object ``batches`` was
    called on, never from the batches themselves.

Pair search
-----------
Neighbour counts are never stored in the void objects. ``nn_search`` (free
function, or ``VoidsSingle.nn_search``) returns them and the caller decides
their lifetime, typically one batch.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import gc
import warnings
from collections.abc import Mapping

import attrs

import numpy as np

import pandas as pd

from .counters import counters
from .framework_info import FrameworkInfo, framework_converter
from .properties import Centers, GlobalProperties
from .voids_abc import VoidsABC
from ..catalogue.catalogue import wrap_to_box
from ..frameworks.default_framework import apply_default_framework
from ...utils import Bunch
from ...utils.format_outputs import Namespace

# =============================================================================
# CONSTANTS
# =============================================================================

_NN_SEARCH_METHODS = (
    "grispy_bubble",
    "grispy_shell",
    "kdtree_point_bubble",
    "kdtree_tree_bubble",
)

_SEARCH_TYPES = ("fixed_scale", "scaled_radius")

_REAL_SCALARS = (int, float, np.integer, np.floating)


# =============================================================================
# PAIR SEARCH (independent of the void classes)
# =============================================================================


def nn_search(
    centers,
    box,
    *,
    r_min,
    r_max,
    radius=None,
    search_type="scaled_radius",
    min_image_conv=True,
    filter_unique=True,
    nn_search_method="grispy_bubble",
    **search_method_kwargs,
):
    """Find the tracers around each void center in a periodic box.

    Parameters
    ----------
    centers : array_like, shape (n_voids, 3)
        Void centers.
    box : Box
        Periodic box with the tracers.
    r_min, r_max : float
        Search limits. With ``search_type="scaled_radius"`` they are in units
        of the void radius; with ``"fixed_scale"`` they are distances.
    radius : array_like, optional
        Void radii, one per center. Required for ``"scaled_radius"``.
    search_type : {"scaled_radius", "fixed_scale"}
    min_image_conv, filter_unique : bool
        Passed to the counter.
    nn_search_method : {"grispy_bubble", "grispy_shell",
                        "kdtree_point_bubble", "kdtree_tree_bubble"}
    **search_method_kwargs
        Extra arguments for the counter.

    Returns
    -------
    CountsWrapper
        The counts. Nothing is stored anywhere.
    """
    # ---- validation (on the user-provided scalars, before any scaling) ----
    if search_type not in _SEARCH_TYPES:
        raise ValueError(
            f"search_type must be one of {_SEARCH_TYPES}, got {search_type!r}"
        )
    if nn_search_method not in _NN_SEARCH_METHODS:
        raise ValueError(
            f"nn_search_method must be one of {_NN_SEARCH_METHODS}, "
            f"got {nn_search_method!r}"
        )
    for name, value in (("r_min", r_min), ("r_max", r_max)):
        if not isinstance(value, _REAL_SCALARS) or isinstance(value, bool):
            raise TypeError(
                f"{name} must be a real scalar, got {type(value).__name__}"
            )
    if r_min > r_max:
        raise ValueError(f"r_min ({r_min}) must be <= r_max ({r_max})")

    centers = np.asarray(centers)

    # ---- scaling --------------------------------------------------------
    if search_type == "scaled_radius":
        if nn_search_method == "kdtree_tree_bubble":
            raise ValueError(
                "'kdtree_tree_bubble' only accepts a scalar search radius; "
                "with search_type='scaled_radius' use 'kdtree_point_bubble' "
                "or 'grispy_bubble' instead."
            )
        if radius is None:
            raise ValueError(
                "search_type='scaled_radius' needs the void radii ('radius')."
            )
        radius = np.asarray(radius, dtype=float)
        if radius.shape != (len(centers),):
            raise ValueError(
                f"radius must have shape ({len(centers)},), "
                f"got {radius.shape}"
            )
        r_min = r_min * radius
        r_max = r_max * radius

    # r_max is now the actual search distance (scalar or one per void)
    limit = box.size / 4
    if np.any(r_max >= limit):
        warnings.warn(
            f"Search distance reaches box.size / 4 = {limit}; periodic "
            "minimum-image counts may be unreliable for those voids.",
            stacklevel=2,
        )

    # ---- search ---------------------------------------------------------
    if nn_search_method == "grispy_shell":
        search_method_kwargs["r_min"] = r_min
        search_method_kwargs["r_max"] = r_max
    else:
        search_method_kwargs["max_rad"] = r_max

    counter_cls = counters.select_counter(name=nn_search_method)
    counter = counter_cls(tracers=box, centers=centers)

    return counter.get_counts(
        min_image_conv=min_image_conv,
        radial=True,  # always compute void-centric xyz coordinates
        filter_unique=filter_unique,
        **search_method_kwargs,
    )


# =============================================================================
# SINGLE PERIODIC BOX
# =============================================================================


def _extra_converter(extra):
    """Accept dict, Bunch or Namespace; always store a Namespace."""
    if extra is None:
        return Namespace()
    if isinstance(extra, Namespace):
        return extra
    if isinstance(extra, Bunch):
        return Namespace(**extra.to_dict())
    if isinstance(extra, Mapping):
        return Namespace(**extra)
    raise TypeError(
        "extra_ must be a dict, Bunch or Namespace, "
        f"got {type(extra).__name__}"
    )


def _as_centers(value):
    """``Centers`` from an array of shape (n_voids, 3)."""
    return value if isinstance(value, Centers) else Centers(centers=value)


def _check_centers_range(centers, box, method):
    """Centers of a periodic box in [0, box.size): see ``wrap_to_box``.

    Boxes whose size is inferred from the data (not a declared float) are
    not checked.
    """
    size = getattr(box, "_size", None)
    if not isinstance(size, float) or len(centers) == 0:
        return centers
    label = f"{method} (box '{getattr(box, 'name', '?')}')"
    return wrap_to_box(centers, size, label, what="void centers")


@attrs.define(frozen=True, repr=False)
class VoidsSingle(VoidsABC):
    """Voids found in one periodic box.

    Parameters
    ----------
    method : str
        Void finder used.
    box : Box
        Periodic box with the tracers.
    centers_ : array_like or Centers, shape (n_voids, 3)
        Void centers, in [0, box.size). Centers outside are shifted
        periodically into the box, with a warning. Stored as a ``Centers``
        property (it behaves like the array).
    extra_ : dict, Bunch or Namespace, optional
        Raw finder output. Entries with one value per void are filtered
        together with the voids; any other entry is kept unchanged.
    framework : FrameworkInfo, str or dict, optional
        Framework that gave the properties. When not given, the
        properties (``radius``, ``denv``, ``tracers``, ``velocity``,
        ``geometry``) missing from ``properties_`` are taken from
        ``extra_`` by name, or set to "not available", and the framework is
        recorded as "DefaultFramework" (see ``apply_default_framework``).
    properties_ : GlobalProperties, optional

    Plots, by property: ``voids.plot.<property>`` (see ``plots.py``), e.g.
    ``voids.plot.geometry.slice(min, max)``. Distributions of the numeric
    properties (VSF, VEF, any 1D / 2D, grid of two properties):
    ``voids.distribution`` (see ``distributions.py``), plotted with
    ``voids.distribution.plot``.
    """

    method: str = attrs.field(converter=str)
    box: object = attrs.field()
    centers_: Centers = attrs.field(converter=_as_centers)
    extra_: Namespace = attrs.field(
        factory=Namespace, converter=_extra_converter
    )
    framework: FrameworkInfo | None = attrs.field(
        default=None, converter=attrs.converters.optional(framework_converter)
    )
    _properties: GlobalProperties = attrs.field(
        factory=GlobalProperties, alias="properties_"
    )

    def __attrs_post_init__(self):
        """Finish the initialization after the attrs ``__init__``."""
        centers = _check_centers_range(
            np.asarray(self.centers_), self.box, self.method
        )
        object.__setattr__(self, "centers_", Centers(centers=centers))
        self._check_properties()
        if self.framework is None:
            apply_default_framework(self)

    # ---- data -----------------------------------------------------------
    @property
    def catalogue_id(self):
        """Catalogue index of each void (all zeros for a single box)."""
        return np.zeros(len(self), dtype=int)

    def __len__(self):
        """Return the number of elements."""
        return len(self.centers_)

    def __repr__(self):
        """Return the string representation."""
        return (
            f"<VoidsSingle '{self.method}' {len(self)}V, "
            f"{len(self.box)}T, L={self.box.size}>"
        )

    # ---- normalisation context -----------------------------------------
    @property
    def volume(self):
        """Volume of the periodic box, ``box.size**3``."""
        return self.box.size**3

    @property
    def n_tracers(self):
        """Number of tracers in the box."""
        return len(self.box)

    @property
    def n_catalogues(self):
        """Number of catalogues, always 1 for a single box."""
        return 1

    # ---- operations -----------------------------------------------------
    def copy(self, **kwargs):
        """Shallow copy, replacing the given fields (``attrs.evolve``).

        Only real fields are accepted (``method``, ``box``, ``centers_``,
        ``extra_``, ``framework``, ``properties_``); an unknown name raises
        ``TypeError`` instead of being silently stored as a property.
        """
        return attrs.evolve(self, **kwargs)

    def filter_by_index(self, index):
        """Return a new ``VoidsSingle`` with only the selected voids.

        Parameters
        ----------
        index : array_like of int or bool
            Integer indices of the voids to keep, or a boolean mask of length
            ``len(self)``.

        Returns
        -------
        VoidsSingle
            New catalogue with the same ``box`` and with the centers,
            ``extra_`` and ``properties_`` restricted to ``index``.

        Raises
        ------
        IndexError
            If a boolean mask does not have shape ``(len(self),)``.
        """
        index = _as_index(index)
        if index.dtype == bool:
            if index.shape != (len(self),):
                raise IndexError(
                    f"Boolean index must have shape ({len(self)},), "
                    f"got {index.shape}"
                )
            # list-based properties (e.g. Tracers) need integer indices
            index = np.flatnonzero(index)
        new = attrs.evolve(
            self,
            centers_=self.centers_[index],
            extra_=_filter_per_void(self.extra_, index, n_voids=len(self)),
            properties_=self._properties.filter_by_index(index=index),
        )
        object.__setattr__(
            new, "distribution", self.distribution._filtered(new, index)
        )
        return new

    def n_batches(self, n):
        """Number of batches ``batches(n)`` yields (``n``), loading nothing."""
        if (
            not isinstance(n, (int, np.integer))
            or isinstance(n, bool)
            or not 1 <= n <= len(self)
        ):
            raise ValueError(
                f"Cannot split {len(self)} voids into {n!r} batches: "
                f"use an integer 1 <= n <= {len(self)}."
            )
        return int(n)

    def batches(self, n):
        """Split into ``n`` consecutive pieces of (almost) equal size.

        Every piece keeps the full ``box``: it is meant for the pair search,
        not as a catalogue. Read ``volume`` / ``mean_density`` from ``self``.
        """
        for index in np.array_split(np.arange(len(self)), self.n_batches(n)):
            yield self.filter_by_index(index)

    def nn_search(
        self, *, r_min, r_max, search_type="scaled_radius", **kwargs
    ):
        """Pair search around these voids. Returns the counts, stores nothing.

        See :func:`nn_search` for the parameters. With
        ``search_type="scaled_radius"`` the radii are taken from
        ``properties_.radius``.
        """
        radius = None
        if search_type == "scaled_radius":
            if "radius" not in self._properties.to_dict:
                raise ValueError(
                    "search_type='scaled_radius' needs 'radius' in "
                    "properties_."
                )
            radius = np.asarray(self._properties.radius)
        return nn_search(
            self.centers_,
            self.box,
            r_min=r_min,
            r_max=r_max,
            radius=radius,
            search_type=search_type,
            **kwargs,
        )


# =============================================================================
# ENSEMBLE OF PERIODIC BOXES (lazy)
# =============================================================================


@attrs.define(frozen=True)
class MemberInfo:
    """Cheap description of one ensemble member, known without loading it.

    ``n_voids`` is the number of voids in the source (before any filtering).
    """

    n_voids: int = attrs.field(converter=int)
    volume: float = attrs.field(converter=float)
    n_tracers: int = attrs.field(converter=int)
    method: str = attrs.field(converter=str)

    @classmethod
    def from_single(cls, voids):
        """Build the description of a ``VoidsSingle`` member."""
        return cls(
            n_voids=len(voids),
            volume=voids.volume,
            n_tracers=voids.n_tracers,
            method=voids.method,
        )


def _selection_converter(selection):
    return tuple(np.asarray(s, dtype=int) for s in selection)


@attrs.define(frozen=True, repr=False, eq=False)
class VoidsEnsemble(VoidsABC):  # Voids SET
    """Several periodic catalogues treated as one sample, loaded on demand.

    Only light data lives in memory:

    * ``sources``: how to load each member (e.g.
      ``voidfindertk.io.RawSource``). Each source has a
      ``load() -> VoidsSingle`` method.
    * ``info``: one :class:`MemberInfo` per member (sizes, volume, ...).
    * ``selection``: for each member, the indices of its source voids that
      belong to the ensemble (``filter_by_index`` only changes this).
    * ``properties_``: per-void properties of the whole ensemble, already
      concatenated in member order. They are the source of truth: they are
      not written back to the members.
    * ``framework``: the framework that gave those properties. Members
      loaded with :meth:`load_member` report the same ``framework``.
    * ``plot``: plots by property (see ``plots.py``); the slab plots need
      a box, use them on a member.
    * ``distribution``: distributions of the numeric properties of the
      whole ensemble, normalised by ``volume`` (see ``distributions.py``).

    Boxes are read only in :meth:`load_member` / :meth:`batches`, one member
    at a time.

    Use :meth:`from_sources` to build an ensemble; the constructor is meant
    for code that restores a saved ensemble.

    Assumption: all members have, on average, the same tracer density.
    The ensemble is treated as a single sample and its ``mean_density``
    (``n_tracers / volume`` summed over members) is used to normalise every
    void, whatever member it comes from. This is appropriate for
    realisations of the same set-up (same simulation, same tracer
    selection), where member densities differ only by shot noise. It is not
    checked.
    """

    sources: tuple = attrs.field(converter=tuple)
    info: tuple = attrs.field(converter=tuple)
    selection: tuple = attrs.field(converter=_selection_converter)
    _properties: GlobalProperties = attrs.field(
        factory=GlobalProperties, alias="properties_"
    )
    framework: FrameworkInfo = attrs.field(
        factory=FrameworkInfo, converter=framework_converter
    )

    def __attrs_post_init__(self):
        """Finish the initialization after the attrs ``__init__``."""
        n = len(self.sources)
        if n == 0:
            raise ValueError("An ensemble needs at least one member.")
        if not (len(self.info) == len(self.selection) == n):
            raise ValueError(
                "sources, info and selection must have the same length, got "
                f"{n}, {len(self.info)} and {len(self.selection)}."
            )
        for i, (inf, sel) in enumerate(zip(self.info, self.selection)):
            if not isinstance(inf, MemberInfo):
                raise TypeError(f"info[{i}] must be a MemberInfo")
            if sel.size and (sel.min() < 0 or sel.max() >= inf.n_voids):
                raise IndexError(
                    f"selection[{i}] out of range for {inf.n_voids} voids."
                )
        self._check_properties()

    @classmethod
    def from_sources(cls, sources):
        """Build an ensemble by reading every source once.

        Members are loaded one at a time, only to record their
        :class:`MemberInfo` and any property they already carry; then they
        are released. Save the result (``voidfindertk.io.save_ensemble``)
        to avoid repeating this scan.

        All members must report the same ``framework``; it becomes the
        ensemble's.
        """
        sources = tuple(sources)
        if not sources:
            raise ValueError("An ensemble needs at least one source.")
        info, selection = [], []
        props = GlobalProperties()
        keys = None
        framework = None
        for i, src in enumerate(sources):
            member = src.load()
            if not isinstance(member, VoidsSingle):
                raise TypeError(
                    f"sources[{i}].load() must return a VoidsSingle, "
                    f"got {type(member).__name__}"
                )
            member_keys = set(member.properties_.to_dict)
            if keys is None:
                keys = member_keys
            elif member_keys != keys:
                raise ValueError(
                    f"sources[{i}] has different properties than sources[0]."
                    f" Only in sources[0]: {keys - member_keys}. "
                    f"Only in sources[{i}]: {member_keys - keys}."
                )
            if framework is None:
                framework = member.framework
            elif member.framework != framework:
                raise ValueError(
                    f"sources[{i}] was processed with framework "
                    f"{member.framework.name!r} {member.framework.parameters}"
                    f", sources[0] with {framework.name!r} "
                    f"{framework.parameters}."
                )
            info.append(MemberInfo.from_single(member))
            selection.append(np.arange(len(member)))
            if keys:
                props.update(member)
            del member
        return cls(
            sources=sources,
            info=info,
            selection=selection,
            properties_=props,
            framework=framework,
        )

    # ---- data -----------------------------------------------------------

    @property
    def catalogue_id(self):
        """Member index of each void, in the order of the voids."""
        return np.repeat(np.arange(self.n_catalogues), self._lengths)

    @property
    def _lengths(self):
        return np.array([len(s) for s in self.selection], dtype=int)

    @property
    def _offsets(self):
        return np.concatenate(([0], np.cumsum(self._lengths)))

    def __len__(self):
        """Return the number of elements."""
        return int(self._lengths.sum())

    def __repr__(self):
        """Return the string representation."""
        return (
            f"<VoidsEnsemble {self.n_catalogues} catalogues, "
            f"{len(self)}V, {self.n_tracers}T>"
        )

    @property
    def method(self):
        """Finder name if shared by all members, else a tuple of names."""
        return _common_or_tuple(inf.method for inf in self.info)

    # ---- normalisation context -----------------------------------------
    @property
    def volume(self):
        """Total volume, the sum of the member volumes."""
        return sum(inf.volume for inf in self.info)

    @property
    def n_tracers(self):
        """Total number of tracers, summed over the members."""
        return sum(inf.n_tracers for inf in self.info)

    @property
    def n_catalogues(self):
        """Number of members (sources) in the ensemble."""
        return len(self.sources)

    # ---- loading --------------------------------------------------------
    def load_member(self, i):
        """Read member ``i`` from its source.

        The returned ``VoidsSingle`` keeps only the selected voids and carries
        its slice of the ensemble ``properties_`` and the ensemble
        ``framework``.
        """
        self._check_properties()
        inf = self.info[i]
        member = self.sources[i].load()
        if len(member) != inf.n_voids:
            raise ValueError(
                f"Member {i} now has {len(member)} voids but the ensemble "
                f"recorded {inf.n_voids}; its files changed."
            )
        member = member.filter_by_index(self.selection[i])
        start, stop = self._offsets[i], self._offsets[i + 1]
        props = self._properties.filter_by_index(np.arange(start, stop))
        return attrs.evolve(
            member,
            properties_=props,
            framework=self.framework,
        )

    def __getitem__(self, i):
        """Alias of :meth:`load_member` (reads from disk)."""
        return self.load_member(i)

    # ---- operations -----------------------------------------------------
    def filter_by_index(self, index):
        """Filter with indices over the concatenated voids. Loads nothing.

        Every member is kept, even with no voids, so the volume does not
        change. The result is grouped by member: within a member the
        requested order is kept, but members are not interleaved.
        """
        index = _as_index(index)
        n = len(self)
        if index.dtype == bool:
            if index.shape != (n,):
                raise IndexError(
                    f"Boolean index must have shape ({n},), "
                    f"got {index.shape}"
                )
            index = np.flatnonzero(index)
        if index.size and (index.min() < -n or index.max() >= n):
            raise IndexError(f"Index out of range for {n} voids.")
        index = np.where(index < 0, index + n, index)

        offsets = self._offsets
        selection, grouped = [], []
        for sel, start, stop in zip(self.selection, offsets[:-1], offsets[1:]):
            glob = index[(index >= start) & (index < stop)]
            grouped.append(glob)
            selection.append(sel[glob - start])
        grouped = np.concatenate(grouped).astype(int)

        new = attrs.evolve(
            self,
            selection=selection,
            properties_=self._properties.filter_by_index(index=grouped),
        )
        object.__setattr__(
            new, "distribution", self.distribution._filtered(new, grouped)
        )
        return new

    def n_batches(self, n):
        """Number of batches ``batches(n)`` yields, loading nothing."""
        if (
            not isinstance(n, (int, np.integer))
            or isinstance(n, bool)
            or n < 1
        ):
            raise ValueError(f"n must be an integer >= 1, got {n!r}")
        return int(sum(min(n, len(sel)) for sel in self.selection if len(sel)))

    def batches(self, n):
        """Yield up to ``n`` batches per member, loading one member at a time.

        Members with fewer than ``n`` selected voids are split in as many
        batches as they have voids; empty members are skipped (not loaded).

        After the last batch of a member, the member is released and
        ``gc.collect()`` is called: a ``Box`` (like a ``VoidsSingle``)
        references itself through its plotter (``Box.plot``), so it is only
        freed by the cycle collector,
        which would otherwise run too rarely and let boxes pile up.
        """
        self.n_batches(n)  # validate n before loading anything
        for i, sel in enumerate(self.selection):
            if len(sel) == 0:
                continue
            member = self.load_member(i)
            yield from member.batches(min(n, len(member)))
            del member
            gc.collect()  # free the box (Box <-> BoxPlotter cycle)


# =============================================================================
# UTILITIES
# =============================================================================


def _as_index(index):
    """Integer or boolean index array; an empty index becomes integer."""
    index = np.asarray(index)
    if index.size == 0:
        return index.astype(int)
    if index.dtype != bool and not np.issubdtype(index.dtype, np.integer):
        raise TypeError(
            f"index must be integer or boolean, got dtype {index.dtype}"
        )
    return index


def _filter_per_void(namespace, index, n_voids):
    """Filter the entries that have one value per void; keep the rest.

    An entry is per-void when it is a list, tuple, ndarray, Series or
    DataFrame of length ``n_voids``. Scalars and containers of any other
    length are copied unchanged (they describe the catalogue, not the voids).
    """
    out = {}
    for key, value in namespace.to_dict.items():
        if isinstance(value, pd.DataFrame) and len(value) == n_voids:
            out[key] = value.iloc[index].reset_index(drop=True)
        elif isinstance(value, pd.Series) and len(value) == n_voids:
            out[key] = value.iloc[index].reset_index(drop=True)
        elif (
            isinstance(value, np.ndarray)
            and value.ndim
            and (len(value) == n_voids)
        ):
            out[key] = value[index]
        elif isinstance(value, (list, tuple)) and len(value) == n_voids:
            selected = np.arange(n_voids)[index]
            out[key] = type(value)(value[i] for i in selected)
        else:
            out[key] = value
    return Namespace(**out)


def _common_or_tuple(values):
    values = tuple(values)
    return values[0] if len(set(values)) == 1 else values
