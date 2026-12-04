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
# VOID SUMS
# =============================================================================


@attrs.define(frozen=True)
class VoidSums:
    """Binned sums of every void, one matrix row per void.

    Parameters
    ----------
    data : dict of str -> numpy.ndarray
        Each array has shape ``(n_voids, ...)``. Possible keys:

        * ``n_tracers``: radial counts;
        * ``obs_<sum>`` and ``vf_<sum>``: velocity sums in the observer and
          void frames (see :func:`_velocity_weights`), and ``vf_n_tracers``,
          the radial counts of the voids with a known velocity;
        * ``n_tracers_mu_s`` and ``n_tracers_sigma_pi``: 2D counts.

        Only the quantities requested by the ``BinsScheeme`` (and the
        velocities, when the box has them) are present.
    """

    data: dict = attrs.field()

    def __len__(self):
        """Return the number of elements."""
        return len(next(iter(self.data.values()))) if self.data else 0

    def __getitem__(self, key):
        """Return the sums of the quantity ``key``."""
        return self.data[key]

    def __contains__(self, key):
        """Return whether the quantity ``key`` is present."""
        return key in self.data

    @classmethod
    def from_counts(cls, voids, counts, bins_scheeme, velocities=True):
        """Individual sums of the voids of one pair search.

        Parameters
        ----------
        voids : VoidsSingle
            The voids searched (one batch): its box gives the tracer
            velocities and ``properties_.velocity`` the void velocities.
        counts : CountsWrapper
            ``voids.nn_search(...)``: neighbours of each void, with
            void-centric positions ``xyz``.
        bins_scheeme : BinsScheeme
            Radial bins give the counts and, when the box has tracer
            velocities, the velocity sums; ``mu_s_bins`` and
            ``sigma_pi_bins`` give the 2D counts.
        velocities : bool, default True
            The velocity sums are always computed when the box has tracer
            velocities. ``False`` only skips them for callers that need the
            radial counts alone and would discard them (e.g. to build only
            density profiles): it saves the per-tracer velocity arrays and
            15 extra rows of radial bins per void.
        """
        void_ids = _void_ids(counts)
        data = {}
        if bins_scheeme.radial_bins is not None:
            # velocities=False is an optimisation for counts-only callers;
            # by default the velocity sums follow the box (see docstring).
            data.update(
                _radial_sums(
                    voids,
                    counts,
                    void_ids,
                    bins_scheeme.radial_bins,
                    velocities,
                )
            )
        if bins_scheeme.mu_s_bins is not None:
            data["n_tracers_mu_s"] = _map_counts(
                counts.mu,
                counts.s,
                void_ids,
                len(counts.dist),
                bins_scheeme.mu_s_bins,
            )
        if bins_scheeme.sigma_pi_bins is not None:
            data["n_tracers_sigma_pi"] = _map_counts(
                counts.sigma,
                counts.pi,
                void_ids,
                len(counts.dist),
                bins_scheeme.sigma_pi_bins,
            )
        return cls(data=data)

    @classmethod
    def concatenate(cls, parts):
        """Join the sums of consecutive batches (rows in order)."""
        parts = list(parts)
        return cls(
            data={
                k: np.concatenate([p.data[k] for p in parts])
                for k in parts[0].data
            }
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


# =============================================================================
# SUMS
# =============================================================================


def _radial_sums(voids, counts, void_ids, radial_bins, velocities):
    """Radial counts and, if the box has tracer velocities, velocity sums."""
    dist = _flat(counts.dist)
    edges = np.asarray(radial_bins)

    def hist(weights=None):
        return _per_void_hist(void_ids, len(counts.dist), dist, edges, weights)

    sums = {"n_tracers": hist()}
    if velocities and _has_velocities(voids.box):
        sums.update(_velocity_sums(voids, counts, void_ids, hist))
    return sums


def _velocity_sums(voids, counts, void_ids, hist):
    """Velocity sums in the observer (``obs_``) and void (``vf_``) frames.

    Voids with a NaN velocity add nothing to the void frame, and their
    tracers are not counted in ``vf_n_tracers``.
    """
    obs, vf, known = _tracer_velocities(voids, counts, void_ids)
    r_hat = _radial_unit_vectors(counts)
    sums = {"vf_n_tracers": hist(known.astype(float))}
    for frame, v in (("obs", obs), ("vf", vf)):
        for name, weights in _velocity_weights(v, r_hat).items():
            sums[f"{frame}_{name}"] = hist(weights)
    return sums


def _tracer_velocities(voids, counts, void_ids):
    """Velocity of every tracer in both frames.

    Velocity of every tracer in both frames, and whether its void has a known
    velocity.

    Returns
    -------
    obs : numpy.ndarray, shape (n, 3)
        Tracer velocities (observer frame).
    vf : numpy.ndarray, shape (n, 3)
        Tracer velocities minus the velocity of their void (void frame);
        0 for the tracers of voids with a NaN velocity.
    known : numpy.ndarray of bool, shape (n,)
        Whether the void of each tracer has a known velocity.
    """
    index = np.concatenate(counts.index).astype(np.intp)
    obs = np.asarray(voids.box.v_xyz_, dtype=float)[index]
    void_v = np.asarray(voids.properties_.velocity, dtype=float)[void_ids]
    known = np.isfinite(void_v).all(axis=1)
    vf = np.nan_to_num(obs - void_v, nan=0.0)
    return np.nan_to_num(obs, nan=0.0), vf, known


def _radial_unit_vectors(counts):
    """Unit vector from the void center to every tracer, shape (n, 3)."""
    xyz = np.vstack(counts.xyz).astype(float)
    return xyz / np.linalg.norm(xyz, axis=1)[:, None]


def _velocity_weights(v, r_hat):
    """Per-tracer quantities summed in each radial bin.

    ``sum_rad_v`` is the radial velocity ``v . r_hat``: positive when the
    tracer moves away from the void center.
    """
    return {
        "sum_vx": v[:, 0],
        "sum_vy": v[:, 1],
        "sum_vz": v[:, 2],
        "sum_vx_2": v[:, 0] ** 2,
        "sum_vy_2": v[:, 1] ** 2,
        "sum_vz_2": v[:, 2] ** 2,
        "sum_rad_v": np.einsum("ij,ij->i", v, r_hat),
    }


def _map_counts(x, y, void_ids, n_voids, bins):
    """2D counts of every void, e.g. in (mu, s) cells."""
    return _per_void_hist2d(
        void_ids,
        n_voids,
        _flat(x),
        _flat(y),
        np.asarray(bins[0]),
        np.asarray(bins[1]),
    )


# =============================================================================
# HISTOGRAM HELPERS
# =============================================================================


def _void_ids(counts):
    """Void of every tracer of ``counts`` (in the order of ``_flat``)."""
    sizes = [len(d) for d in counts.dist]
    return np.repeat(np.arange(len(sizes)), sizes)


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
