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

import numpy as np


from ....utils import format_outputs
from . import coordinates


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
        
        return CountsWrapper(
            xyz=xyz, dist=dist, index=index
        )



@attrs.define(repr=False)
class CountsWrapper:

    # Atributos obligatorios
    _xyz = attrs.field()
    _dist = attrs.field()
    _index = attrs.field()

    # Atributos calculados
    _mu_s_ = attrs.field(init=False)
    _sigma_pi_ = attrs.field(init=False)

    def __attrs_post_init__(self):
        n_voids_index = len(self._index)
        n_voids_xyz = len(self._xyz)
        n_voids_dist = len(self._dist)


        n_tracers_index = np.array(list(map(len, self._index)))
        n_tracers_xyz = np.array(list(map(len, self._xyz)))
        n_tracers_dist = np.array(list(map(len, self._dist)))


        if len(set([n_voids_index, n_voids_xyz, n_voids_dist]))>1:
            raise ValueError("xyz, dist, and index must have the same number \
                            of elements")
        if not np.all(
            n_tracers_xyz==n_tracers_index
            ) or not np.all(n_tracers_xyz==n_tracers_dist):
            raise ValueError("xyz, dist and index should have the same number\
                of tracers")


        self._mu_s_ = coordinates.MuS(xyz=self._xyz)
        self._sigma_pi_ = coordinates.SigmaPi(xyz=self._xyz)

    
    def __len__(self):
        return len(self._index)

    @property
    def xyz(self):
        return self._xyz

    @property
    def dist(self):
        return self._dist

    @property
    def index(self):
        return self._index
    
    @property
    def mu(self):
        return self._mu_s_.mu
    
    @property 
    def s(self):
        return self._mu_s_.s
    
    @property
    def sigma(self):
        return self._sigma_pi_.sigma
    
    @property
    def pi(self):
        return self._sigma_pi_.pi
    
    def to_dict(self):
        """Transform the class Void to a dictionary.

        Returns
        -------
            dict
        """
        return attrs.asdict(self, filter=lambda a, _: a.init, recurse=False)

    
    def to_rv_dist(self, radius):
        n_tracers = list(map(len, self.index))
        void_ids = np.repeat(
            np.arange(len(self.index)),
            [len(idx) for idx in self.index]
        )
        rv_dist = np.concatenate(self._dist) / radius[void_ids]
        rv_xyz = np.vstack(self._xyz) / radius[void_ids][:, None]

        n_tracers_cumsum_ = np.cumsum(n_tracers)[:-1]

        rv_dist = np.split(rv_dist, n_tracers_cumsum_)
        rv_xyz = np.split(rv_xyz, n_tracers_cumsum_)

        return self.copy(**{
            "xyz":rv_xyz,
            "dist":rv_dist,
        })
    

    def filter_by_index(self, index):
        xyz_ = [self._xyz[i] for i in index]
        dist_ = [self._dist[i] for i in index]
        index_ = [self._index[i] for i in index]

        return self.copy(**{
                "xyz":xyz_,
                "dist":dist_,
                "index":index_
            })

    
    def copy(self, **kwargs):
        cls = type(self)
        data = {
            "xyz":self._xyz,
            "dist":self._dist,
            "index":self._index
        }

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
        return format_outputs.repr(self_class=self)
    
    def to_survey(self, los):
        if not isinstance(los, np.ndarray):
            raise ValueError(" 'los' should be np.ndarray instance")
        elif los.shape[1]!=3:
            raise ValueError(
                " 'los' should be a vector or vectors with 3 components"
                )
        if type(self).__name__=="CountsWrapper":
            return SurveyCountsWrapper(
                los=los,
                xyz=self._xyz,
                dist=self._dist,
                index=self._index,
            )
        


@attrs.define
class SurveyCountsWrapper(CountsWrapper):

    _los = attrs.field()
    
    
    def __attrs_post_init__(self):
        super().__attrs_post_init__()
        self._mu_s_ = coordinates.SurveyMuS(xyz=self._xyz, los=self._los)
        
        
    def filter_by_index(self, index):

        xyz_ = [self._xyz[i] for i in index]
        dist_ = [self._dist[i] for i in index]
        index_ = [self._index[i] for i in index]
        los_ = [
            self._los[i] for i in index
        ] if self._los.shape[0] == len(self._xyz) else self._los

        return self.copy(**{
                "xyz":xyz_,
                "dist":dist_,
                "index":index_,
                "los":los_
            })

    
    def copy(self, **kwargs):
        cls = type(self)
        data = {
            "xyz":self._xyz,
            "dist":self._dist,
            "index":self._index,
            "los":self._los
        }

        data.update(kwargs)
        return cls(**data)
