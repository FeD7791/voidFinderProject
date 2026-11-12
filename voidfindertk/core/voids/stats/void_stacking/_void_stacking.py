#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.


from functools import wraps
import time
import pickle


import attrs

import numpy as np



from ._gather import VoidProperties
from ._update import UpdateProperties
from .....utils import validators, format_outputs




def timing(func):
    @wraps(func)
    def wrapper(*args, **kwargs):
        start = time.perf_counter()
        result = func(*args, **kwargs)
        end = time.perf_counter()
        
        print(f"{func.__name__} took {end - start:.6f} seconds")
        return result
    
    return wrapper



@attrs.define
class VoidStacking:
    """Performs Void Stacking pipeline over two modes:

    Stacked Properties (Void Profiles) and Global properties (VSF - VEF)

    Example pipeline:

    1. Gather Properties
    voids catalog ----> 
    gathering_catalog_properties
    gathering_void_global_properties
    gathering_void_properties

    2. Transform input properties to counts:

    compute_stacked_properties_for_indexes(voids_indexes): Computes properties
    for voids in the index ditributions only. Generates update_stacked state.

    compute_global_properties: Compute Global properties. Generates
    update_global state.

    compute_catalog_properties: Generates update_catalog state.

    3. Update Properties

    update_stacked : Updates stacked properties
    update_global : Updates global properties

    ---> Clean stacked_props and global_prop automatically


    """

    # Binning that indicates which properties will be computed.
    _bins_scheeme:object = attrs.field()


    # Number of index batches
    # It is the number of stacking binning you are employing
    # If _init_indexes = 1. you are stacking all samples into one
    # If _init_indexes = n_voids you are specting basically no stacking
    # and each void sill have its individual profile calculated.
    # If 1. < _init_indexes < n_voids it means you are stacking by a
    # property such as radius or denv.

    # Basically means that you are commiting to a fixed size for your stacking
    _init_indexes:int = attrs.field(
        validator=validators.attrs_validator
    )



    # Storer
    _update_stacked_properties:list = attrs.field(
        init=False, default=None)


    # Gatherer
    _void_properties:VoidProperties = attrs.field(
        init=False, default=VoidProperties()
        )


    
    @property
    def bins_scheeme(self):
        return self._bins_scheeme
    @property
    def init_indexes(self):
        return self._init_indexes

    @property
    def update_stacked_properties(self):
        return self._update_stacked_properties

    @property
    def void_properties(self):
        return self._void_properties


    def __attrs_post_init__(self):
        """Initialize update properties based on bins scheeme.
        """

        # Initializes with zeros
        update = []
        for _ in np.arange(self._init_indexes):

            # We start by setting the fixed shape of the binning scheeme we
            # are going to apply. We set three kinds of bining:

            # 1. radial bins (For density and velocity related profiles)
            # 2. (mu, s) bins
            # 3. (sigma, pi) bins
            update.append(
                UpdateProperties(
                length_init_parameter=len(
                    self._bins_scheeme.radial_bins
                    )-1 if self._bins_scheeme.radial_bins is not None else None,



                shape_mu_s_init_parameter=(
                    len(self._bins_scheeme.mu_s_bins[0])-1,
                    len(
                        self._bins_scheeme.mu_s_bins[1]
                        )-1
                        ) if self._bins_scheeme.mu_s_bins is not None else None,



                shape_sigma_pi_init_parameter=(
                    len(self._bins_scheeme.sigma_pi_bins[0])-1,
                    len(
                        self._bins_scheeme.sigma_pi_bins[1]
                        )-1
                        ) if self._bins_scheeme.sigma_pi_bins is not None else None,
                        )
            )
        self._update_stacked_properties = update




    def __repr__(self):
        return format_outputs.repr(self_class=self)
    
    @property
    def flush(self):
        """Reset VoidProperties gather"""
        self._void_properties = VoidProperties()

    @timing
    def update(self, voids, voids_indexes=None):
        """
        This function performs two actions:

        1. Gathers the properties using VoidProperties

        2. Updates the Storage in UpdateProperties
        """

        self._void_properties.gather(voids)

        voids_indexes=[
            np.arange(len(voids))
            ] if voids_indexes is None else voids_indexes


        if len(voids_indexes)!=self._init_indexes:

            raise ValueError(
                f"List of indexes should have length {self._init_indexes} \
                    but has length {len(voids_indexes)}")

        for indexes, usp in zip(voids_indexes, self._update_stacked_properties):
            p_ = self._void_properties.get_properties(
                bins_scheeme=self._bins_scheeme, voids_indexes=indexes)
            usp.update(properties=p_)
        
        self.flush


    def to_pickle(self, path, **kwargs):

        self.flush(props=self.void_properties)

        with open(path, "wb") as f:
            pickle.dump(self, f, **kwargs)


