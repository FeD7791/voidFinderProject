#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC, abstractmethod
import copy
import pickle


import attrs


from ....utils import coordinates, format_outputs


# =============================================================================
# COUNTERS
# =============================================================================


@attrs.define
class Counter(ABC):

    _tracers = attrs.field()
    _centers = attrs.field()

    @property
    def tracers(self):
        return self._tracers

    @property
    def centers(self):
        return self._centers

    @abstractmethod
    def _perform_counts(self):
        pass

    def get_counts(self, **kwargs):
        """Standarized output for all counters."""
        xyz, dist, index = self._perform_counts(**kwargs)
        counts =  format_outputs.Namespace(xyz=xyz, dist=dist, index=index)
        return CountsWrapper(counts=counts)



@attrs.define(repr=False)
class CountsWrapper:
    _counts = attrs.field()
    _xyz = attrs.field(init=False)
    _dist = attrs.field(init=False)
    _index = attrs.field(init=False)
    _extra = attrs.field(factory=dict, init=False)

    def __attrs_post_init__(self):
        self._xyz = self._counts.xyz
        self._dist = self._counts.dist
        self._index = self._counts.index

    def __getattr__(self, name):
        # fallback: access extra data
        if name in self._extra:
            return self._extra[name]
        raise AttributeError(name)

    @property
    def counts(self):
        return self._counts

    @property
    def xyz(self):
        return self._xyz

    @property
    def dist(self):
        return self._dist

    @property
    def index(self):
        return self._index
    

    def mu_s(self, void_radius):
        return coordinates.MuS(xyz=self._xyz, rv=void_radius)
    
    def sigma_pi(self, void_radius):
        return coordinates.SigmaPi(xyz=self._xyz, rv=void_radius)
    

    def filter_by_index(self, index):

        xyz_ = [self._xyz[i] for i in index]
        dist_ = [self._dist[i] for i in index]
        idx_ = [self._index[i] for i in index]

        counts_ = format_outputs.Namespace(xyz=xyz_, dist=dist_, index=idx_)
        return CountsWrapper(counts_)
    
    def copy(self, deep=True, **updates):
        base_counts = copy.deepcopy(self._counts) if deep else self._counts
        new = CountsWrapper(base_counts)
        new._extra = copy.deepcopy(self._extra)
        new._extra.update(updates)
        return new
    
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
        return f"<counts n values:{len(self.xyz)}, properties: \
            [counts, xyz, dist, index] methods: filter_by_index>"
    
