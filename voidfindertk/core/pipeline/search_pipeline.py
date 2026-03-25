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

"""Search Pipeline."""

# =============================================================================
# IMPORTS
# =============================================================================

import pathlib

import attrs

import numpy as np

from ...zobov import ZobovVF
from ...popcorn import PopCorn
from ...pylians import PyliansVoidFinder
from ...sparkling import BoxSparkling
from ...revolver import RevolverVoxelVoidFinder, RevolverZobovVoidFinder
from ...svf_popcorn import SVFPopCorn
from ...io import read_table, to_pickle

# =============================================================================
# SEARCH PIPELINE
# =============================================================================

@attrs.define
class VFTKSearchPipeline:

    _main_output_dir:pathlib.Path = attrs.field()
    _input_dataset_paths:list = attrs.field()
    _models:list = attrs.field()
    _model_parameters:list = attrs.field()
    _box_kwargs:list = attrs.field()

    def __attrs_post_init__(self):
        if len(self._models) != len(self._model_parameters):
            raise ValueError(
                "Number of models should match the number of parameters")
        
        if len(self._input_dataset_paths) != len(self._box_kwargs):
            if len(self._box_kwargs) > 1:
                raise ValueError(
                    "box_kwargs should be size 1 or same lenght as input_dataset_paths")
            elif len(self._box_kwargs)==1:
                # Equalize the number of elements in this two lists

                self._box_kwargs = len(self._input_dataset_paths)*self._box_kwargs
        

    def build_single_box(self, dataset_path,**box_kwargs):
        return read_table(dataset_path, **box_kwargs)
    
    def _build_void_inputs(self, n, model, n_max, **void_kwargs):
        name = str(model.__name__)
        void_kwargs["workdir"] = self._main_output_dir / name
        void_kwargs["run_work_dir"] = f"{name}_{str(n).zfill(n_max)}"

        void_kwargs["workdir"].mkdir(exist_ok=True)
        return void_kwargs

    def build_model(self, n, model, n_max=3, **void_kwargs):
        void_kwargs = self._build_void_inputs(n=n, model=model, n_max=n_max, **void_kwargs)
        return  model(**void_kwargs)
    
    def perform_pipeline_search(self, n_max=3):
        for i, (path, box_kwargs) in enumerate(zip(self._input_dataset_paths, self._box_kwargs)):

            print(f"Using Box number {i}...")
            box = self.build_single_box(dataset_path=path, **box_kwargs)
            for model, model_params in zip(self._models, self._model_parameters):
                print(f"...Over model {model.__name__}")
                void_kwargs = self._build_void_inputs(n=i, model=model, n_max=n_max, **model_params)
                model = self.build_model(n=i, model=model, **void_kwargs)
                # Perform Search
                voids = model.find(box=box)
                to_pickle(
                    obj=voids,
                    path_or_flag=model._full_run_workdir / "voids.pkl")