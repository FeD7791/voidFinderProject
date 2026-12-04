#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

"""Abstract pair counter and wrapper of its neighbour counts."""

# =============================================================================
# IMPORTS
# =============================================================================

import pickle
from abc import ABC, abstractmethod

import attrs

import numpy as np

from . import coordinates
from ....utils import format_outputs

# =============================================================================
# COUNTERS
# =============================================================================


@attrs.define
class Counter(ABC):
    """Base class of the pair counters.

    Subclasses find the tracers around each void center and implement
    ``_perform_counts``, which returns the ``(xyz, dist, index)`` lists
    wrapped by :meth:`get_counts` in a :class:`CountsWrapper`.

    Parameters
    ----------
    tracers : Box
        Box with the tracers.
    centers : numpy.ndarray, shape (n_voids, 3)
        Coordinates of the void centers.
    """

    _tracers = attrs.field()
    _centers = attrs.field()

    @property
    def tracers(self):
        """Return the ``tracers`` attribute."""
        return self._tracers

    @property
    def centers(self):
        """Return the ``centers`` attribute."""
        return self._centers

    @abstractmethod
    def _perform_counts(self):
        pass

    def get_counts(self, **kwargs):
        """Standarized output for all counters."""
        xyz, dist, index = self._perform_counts(**kwargs)

        return CountsWrapper(xyz=xyz, dist=dist, index=index)


@attrs.define(repr=False)
class CountsWrapper:
    """Tracers found around each void by a counter.

    Parameters
    ----------
    xyz : list of numpy.ndarray
        Per void, the (n_i, 3) positions of its tracers (relative to the void
        center when the counter was run with ``radial=True``).
    dist : list of numpy.ndarray
        Per void, the distances of its tracers to the void center.
    index : list of numpy.ndarray
        Per void, the indices of its tracers in the box.

    Raises
    ------
    ValueError
        If ``xyz``, ``dist`` and ``index`` do not have the same number of
        voids or of tracers per void.
    """

    # Atributos obligatorios
    _xyz = attrs.field()
    _dist = attrs.field()
    _index = attrs.field()

    # Atributos calculados
    _mu_s_ = attrs.field(init=False)
    _sigma_pi_ = attrs.field(init=False)

    def __attrs_post_init__(self):
        """Finish the initialization after the attrs ``__init__``."""
        n_voids_index = len(self._index)
        n_voids_xyz = len(self._xyz)
        n_voids_dist = len(self._dist)

        n_tracers_index = np.array(list(map(len, self._index)))
        n_tracers_xyz = np.array(list(map(len, self._xyz)))
        n_tracers_dist = np.array(list(map(len, self._dist)))

        if len(set([n_voids_index, n_voids_xyz, n_voids_dist])) > 1:
            raise ValueError("xyz, dist, and index must have the same number \
                            of elements")
        if not np.all(n_tracers_xyz == n_tracers_index) or not np.all(
            n_tracers_xyz == n_tracers_dist
        ):
            raise ValueError("xyz, dist and index should have the same number\
                of tracers")

        self._mu_s_ = coordinates.MuS(xyz=self._xyz)
        self._sigma_pi_ = coordinates.SigmaPi(xyz=self._xyz)

    def __len__(self):
        """Return the number of elements."""
        return len(self._index)

    @property
    def xyz(self):
        """Return the ``xyz`` attribute."""
        return self._xyz

    @property
    def dist(self):
        """Return the ``dist`` attribute."""
        return self._dist

    @property
    def index(self):
        """Return the ``index`` attribute."""
        return self._index

    @property
    def mu(self):
        """μ = z / s of each tracer, per void (see ``coordinates.MuS``)."""
        return self._mu_s_.mu

    @property
    def s(self):
        """s, the norm of each tracer vector ``xyz``, per void."""
        return self._mu_s_.s

    @property
    def sigma(self):
        """σ = sqrt(x**2 + y**2) of each tracer, per void."""
        return self._sigma_pi_.sigma

    @property
    def pi(self):
        """π = |z| of each tracer, per void."""
        return self._sigma_pi_.pi

    def to_dict(self):
        """Transform the class Void to a dictionary.

        Returns
        -------
            dict
        """
        return attrs.asdict(self, filter=lambda a, _: a.init, recurse=False)

    def to_rv_dist(self, radius):
        """Return a copy with ``xyz`` and ``dist`` in units of the void radius.

        Parameters
        ----------
        radius : numpy.ndarray, shape (n_voids,)
            Radius of each void.

        Returns
        -------
        CountsWrapper
            New counts with ``xyz`` and ``dist`` divided by the radius of their
            void; ``index`` is unchanged.
        """
        n_tracers = list(map(len, self.index))
        void_ids = np.repeat(
            np.arange(len(self.index)), [len(idx) for idx in self.index]
        )
        rv_dist = np.concatenate(self._dist) / radius[void_ids]
        rv_xyz = np.vstack(self._xyz) / radius[void_ids][:, None]

        n_tracers_cumsum_ = np.cumsum(n_tracers)[:-1]

        rv_dist = np.split(rv_dist, n_tracers_cumsum_)
        rv_xyz = np.split(rv_xyz, n_tracers_cumsum_)

        return self.copy(
            **{
                "xyz": rv_xyz,
                "dist": rv_dist,
            }
        )

    def filter_by_index(self, index):
        """Return a copy keeping only the voids in ``index``.

        Parameters
        ----------
        index : sequence of int
            Positions of the voids to keep.

        Returns
        -------
        CountsWrapper
            New counts with the selected voids.
        """
        xyz_ = [self._xyz[i] for i in index]
        dist_ = [self._dist[i] for i in index]
        index_ = [self._index[i] for i in index]

        return self.copy(**{"xyz": xyz_, "dist": dist_, "index": index_})

    def copy(self, **kwargs):
        """Return a new ``CountsWrapper``, replacing the given fields.

        Parameters
        ----------
        **kwargs
            New values for ``xyz``, ``dist`` and/or ``index``.

        Returns
        -------
        CountsWrapper
        """
        cls = type(self)
        data = {"xyz": self._xyz, "dist": self._dist, "index": self._index}

        data.update(kwargs)
        return cls(**data)

    def to_pickle(self, filename, **kwargs):
        """Save Counts to pickle.

        Parameters
        ----------
            filename: pathlike object, str.
                Directory where the object is saved.

        Notes
        -----
            filename = path/to/dir/counts.pkl
        """
        with open(filename, "wb") as f:
            pickle.dump(self, f, **kwargs)

    def __repr__(self) -> str:
        """Return the string representation."""
        return format_outputs.repr(self_class=self)

    def survey_mu_s(self, los):
        """(μ, s) mapping with μ measured along a line of sight.

        Parameters
        ----------
        los : numpy.ndarray, shape (n_voids, 3) or (1, 3)
            Line of sight of each void, or a single one for all of them.

        Returns
        -------
        coordinates.SurveyMuS
        """
        return coordinates.SurveyMuS(xyz=self._xyz, los=los)
