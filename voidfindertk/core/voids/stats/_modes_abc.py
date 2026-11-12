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

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC, abstractmethod
from collections.abc import Iterable
import gc
import warnings


import attrs

import numpy as np


from ..properties import GlobalProperties
from ....utils import validators, format_outputs


# =============================================================================
# ABC
# =============================================================================


@attrs.define
class StatisticsModes(ABC):

    # Only mandatory attribute
    _bins_scheeme:object = attrs.field()

    _n_voids:int = attrs.field(init=False, default=0)
    _volume:float = attrs.field(init=False, default=0.)
    _n_tracers:int = attrs.field(init=False, default=0.)

    _globalp:GlobalProperties = attrs.field(init=False, factory=GlobalProperties)

    @property
    def bins_scheeme(self):
        return self._bins_scheeme
    @property
    def n_voids(self):
        return self._n_voids
    @property
    def volume(self):
        return self._volume
    @property
    def n_tracers(self):
        return self._n_tracers
    @property
    def globalp(self):
        return self._globalp
    
    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)




    def _get_void_batch(self, voids, batches:int):
        validators.isinstance_of(value=batches, obj=int)
        indexes = np.array_split(np.arange(len(voids)), batches)

        for index in indexes:
            yield voids.filter_by_index(index=index)

    def _perform_nn_search(self, voids, **nn_search_kwargs):

        nn_search_kwargs.setdefault("r_min", 0)


        nn_search_kwargs.setdefault(
            "r_max", self._bins_scheeme.radial_bins.values.max()
            )
        nn_search_kwargs.setdefault("search_type", "fixed_scale")
        nn_search_kwargs.setdefault("min_image_conv", True)
        nn_search_kwargs.setdefault("filter_unique", True)
        nn_search_kwargs.setdefault("nn_search_method", "grispy_bubble")

        if voids.counts_ is None:

            if nn_search_kwargs["r_max"] < self._bins_scheeme.radial_bins.values.max():
                warnings.warn(
                    "Max search extension 'r_max' is smaller than \
                    BinsScheeme.radial_bins.max(), This may cause wrongly computed\
                    profiles. Suggestion: Increase 'r_max' to be equal or greater \
                    than BinsScheeme.radial_bins.max()"
                )
                
            return voids.perform_nn_search(**nn_search_kwargs)
        
        else:
            print("counts_ Found! Skipping NN search...")
            return voids
    
    def _update_catalogue(self, voids):
        self._n_voids = self._n_voids + len(voids)
        self._volume = self._volume + voids.box.size**3
        self._n_tracers = self._n_tracers + len(voids.box)
    
    @abstractmethod
    def _update_properties(self):
        raise NotImplementedError()
    
    def update(
        self,
        voids,
        batches:int,
        prefilter_index:Iterable | None = None,
        **nn_search_kwargs
        ):

        validators.isinstance_of(value=batches, obj=int)

        if prefilter_index is not None:
            voids = voids.filter_by_index(index=prefilter_index)

        # Validate before touching any state, so a failure leaves self intact
        if batches < 1 or len(voids) < batches:
            raise ValueError(
                f"Cannot split {len(voids)} voids into {batches} batches: "
                "each batch needs at least one void. Use 1 <= batches <= "
                f"{len(voids)} or relax 'prefilter_index'."
            )

        self._update_catalogue(voids=voids)
        self._globalp.update(voids=voids)

        for voids_ in self._get_void_batch(voids=voids, batches=batches):

                
            voids_ = self._perform_nn_search(
                voids=voids_, **nn_search_kwargs)


            self._update_properties(voids=voids_)

            del voids_
            gc.collect()
    
    @abstractmethod
    def profiles(self):
        raise NotImplementedError()
