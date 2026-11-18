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

"""Per-void binned sums: the single accumulator of void statistics.

Every quantity used to build profiles is a histogram over the tracers around
a void (tracer counts, sums of velocities, sums of squared velocities, counts
in (mu, s) or (sigma, pi) cells). Histograms are additive, so the sums of a
group of voids are the sum of the individual sums. ``VoidSums`` keeps the
individual sums of every void as matrices (one row per void) and builds the
sums of any group of voids on demand with :meth:`VoidSums.group`.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np


# =============================================================================
# CONSTANTS
# =============================================================================

#: Names of the radial velocity sums, per frame ("obs" and "vf").
_VELOCITY_SUMS = (
    "sum_vx", "sum_vy", "sum_vz",
    "sum_vx_2", "sum_vy_2", "sum_vz_2",
    "sum_rad_v",
)


# =============================================================================
# HISTOGRAM HELPERS
# =============================================================================


def _bin_index(values, edges):
    """Bin of each value with ``np.histogram`` rules; -1 when outside.

    Bins are half-open ``[e_i, e_{i+1})`` except the last one, which also
    includes the right edge.
    """
    edges = np.asarray(edges, dtype=float)
    n_bins = len(edges) - 1
    idx = np.searchsorted(edges, values, side="right") - 1
    idx[values == edges[-1]] = n_bins - 1
    idx[(idx < 0) | (idx >= n_bins)] = -1
    return idx


def _per_void_hist(void_ids, n_voids, values, edges, weights=None):
    """1D histogram of ``values`` for every void, shape (n_voids, n_bins)."""
    n_bins = len(edges) - 1
    idx = _bin_index(values, edges)
    ok = idx >= 0
    flat = void_ids[ok] * n_bins + idx[ok]
    out = np.bincount(
        flat,
        weights=None if weights is None else weights[ok],
        minlength=n_voids * n_bins,
    )
    return out.reshape(n_voids, n_bins).astype(float)


def _per_void_hist2d(void_ids, n_voids, x, y, edges_x, edges_y):
    """2D histogram for every void, shape (n_voids, n_x, n_y)."""
    nx, ny = len(edges_x) - 1, len(edges_y) - 1
    ix, iy = _bin_index(x, edges_x), _bin_index(y, edges_y)
    ok = (ix >= 0) & (iy >= 0)
    flat = void_ids[ok] * (nx * ny) + ix[ok] * ny + iy[ok]
    out = np.bincount(flat, minlength=n_voids * nx * ny)
    return out.reshape(n_voids, nx, ny).astype(float)


def _flat(per_void, dtype=np.float64):
    """Concatenate a per-void list of arrays, replacing NaN with 0."""
    return np.nan_to_num(np.concatenate(per_void).astype(dtype), nan=0.0)


def _has_velocities(box):
    """Whether the box carries tracer velocities."""
    return all(getattr(box, c) is not None for c in ("vx", "vy", "vz"))


def check_void_velocity(value, n_voids=None):
    """Validate a void velocity: a float array of shape (n_voids, 3).

    Returns the array; raises ``TypeError`` / ``ValueError`` otherwise.
    """
    arr = np.asarray(value)
    if not np.issubdtype(arr.dtype, np.floating):
        raise TypeError(
            f"The void velocity must be a float array, got dtype {arr.dtype}."
        )
    if arr.ndim != 2 or arr.shape[1] != 3:
        raise ValueError(
            "The void velocity must have shape (n_voids, 3), "
            f"got {arr.shape}."
        )
    if n_voids is not None and len(arr) != n_voids:
        raise ValueError(
            f"The void velocity has {len(arr)} rows for {n_voids} voids."
        )
    return arr



# =============================================================================
# VOID SUMS
# =============================================================================


@attrs.define(frozen=True)
class VoidSums:
    """Binned sums of every void, one matrix row per void.

    Parameters
    ----------
    data : dict of str -> numpy.ndarray
        Each array has shape ``(n_voids, ...)``. Possible keys:
        ``n_tracers`` (radial counts); ``obs_<name>`` and ``vf_<name>`` for
        the velocity sums (see ``_VELOCITY_SUMS``); ``n_tracers_mu_s`` and
        ``n_tracers_sigma_pi`` (2D counts). Only the quantities requested by
        the ``BinsScheeme`` (and velocities, when available) are present.
    """

    data: dict = attrs.field()

    @data.validator
    def _check_rows(self, attribute, value):
        lengths = {len(v) for v in value.values()}
        if len(lengths) > 1:
            raise ValueError(
                f"All sums must have the same number of voids, got {lengths}"
            )

    def __len__(self):
        return len(next(iter(self.data.values()))) if self.data else 0

    def __getitem__(self, key):
        return self.data[key]

    def __contains__(self, key):
        return key in self.data

    @classmethod
    def from_counts(cls, counts, bins_scheeme, box=None, void_velocity=None):
        """Individual sums of the voids of one pair search.

        Parameters
        ----------
        counts : CountsWrapper
            Neighbours of each void (``dist``, ``index``, ``xyz``, ``mu``,
            ``s``, ``sigma``, ``pi``), as returned by
            ``VoidsSingle.nn_search``. ``xyz`` are void-centric positions.
        bins_scheeme : BinsScheeme
        box : Box, optional
            Box the search was run on. When it has tracer velocities
            (``vx``, ``vy``, ``vz``), the observer-frame velocity sums are
            computed (needs radial bins).
        void_velocity : numpy.ndarray, optional
            Float array of shape ``(n_voids, 3)``, the velocity of each void.
            When given (and the box has velocities), the void-frame velocity
            sums are computed too.

        Notes
        -----
        Tracer velocities come from ``box.v_xyz_[counts.index]``. The radial
        velocity is ``v . r_hat`` with ``r_hat`` pointing from the void
        center to the tracer (positive: moving away from the center). In the
        void frame ``v`` is replaced by ``v - void_velocity``. NaN velocities
        are summed as 0.
        """
        n_voids = len(counts.dist)
        sizes = [len(d) for d in counts.dist]
        void_ids = np.repeat(np.arange(n_voids), sizes)
        data = {}

        radial = bins_scheeme.radial_bins
        if radial is not None:
            edges = np.asarray(radial)
            dist = _flat(counts.dist)
            data["n_tracers"] = _per_void_hist(void_ids, n_voids, dist, edges)

            if box is not None and _has_velocities(box):
                frames = {"obs": None}
                if void_velocity is not None:
                    frames["vf"] = check_void_velocity(
                        void_velocity, n_voids
                    )
                v_xyz = np.asarray(box.v_xyz_, dtype=np.float64)[
                    np.concatenate(counts.index).astype(np.intp)
                ]
                xyz = np.vstack(counts.xyz).astype(np.float64)
                r_hat = xyz / np.linalg.norm(xyz, axis=1)[:, None]

                for frame, void_v in frames.items():
                    v = v_xyz if void_v is None else v_xyz - void_v[void_ids]
                    v = np.nan_to_num(v, nan=0.0)
                    weights = {
                        "sum_vx": v[:, 0],
                        "sum_vy": v[:, 1],
                        "sum_vz": v[:, 2],
                        "sum_vx_2": v[:, 0] ** 2,
                        "sum_vy_2": v[:, 1] ** 2,
                        "sum_vz_2": v[:, 2] ** 2,
                        "sum_rad_v": np.einsum("ij,ij->i", v, r_hat),
                    }
                    for name in _VELOCITY_SUMS:
                        data[f"{frame}_{name}"] = _per_void_hist(
                            void_ids, n_voids, dist, edges, weights[name]
                        )

        for key, bins, coords in (
            ("n_tracers_mu_s", bins_scheeme.mu_s_bins, ("mu", "s")),
            (
                "n_tracers_sigma_pi",
                bins_scheeme.sigma_pi_bins,
                ("sigma", "pi"),
            ),
        ):
            if bins is None:
                continue
            x = _flat(getattr(counts, coords[0]))
            y = _flat(getattr(counts, coords[1]))
            data[key] = _per_void_hist2d(
                void_ids, n_voids, x, y, np.asarray(bins[0]),
                np.asarray(bins[1]),
            )

        return cls(data=data)

    @classmethod
    def concatenate(cls, parts):
        """Join the sums of consecutive batches (rows in order)."""
        parts = list(parts)
        if not parts:
            raise ValueError("Nothing to concatenate.")
        keys = set(parts[0].data)
        if any(set(p.data) != keys for p in parts[1:]):
            raise ValueError("All parts must hold the same quantities.")
        return cls(
            data={k: np.concatenate([p.data[k] for p in parts]) for k in keys}
        )

    def group(self, indexes):
        """Sums of groups of voids.

        Parameters
        ----------
        indexes : sequence of index arrays
            One array of void indices per group.

        Returns
        -------
        n_voids : numpy.ndarray, shape (n_groups,)
            Number of voids in each group.
        sums : dict of str -> numpy.ndarray
            Each array has shape ``(n_groups, ...)``.
        """
        indexes = [np.asarray(idx, dtype=int) for idx in indexes]
        n_voids = np.array([len(idx) for idx in indexes], dtype=float)
        sums = {
            key: np.stack([m[idx].sum(axis=0) for idx in indexes])
            for key, m in self.data.items()
        }
        return n_voids, sums

    def individual(self):
        """Each void as its own group: ``(ones, data)``."""
        return np.ones(len(self), dtype=float), dict(self.data)
