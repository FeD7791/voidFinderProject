#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================

"""Module that holds functions and methods that are used to run the Popcorn \
void finder."""

# =============================================================================
# IMPORTS
# =============================================================================
import datetime
import os
import random
import string


import attr

import numpy as np

import sh

from . import _pc_postprocessing, _pc_wrapper
from ..core.voids import Voids
from ..svf_popcorn import FileNames, SVFPopCorn, SVFPopcornAPT


# =============================================================================
# VFINDER
# =============================================================================


@attr.define
class PopCorn(SVFPopCorn):
    """
    A class to represent a popcorn void finder.

    Attributes
    ----------
    auxfiles : str
        Flag indicating the use of auxiliary files.
    boxsize : float
        Length of the box in the same units as the tracer input file.
    densth : float
        Density threshold for void identification.
    minradius : int
        Minimum radius of a sphere in input units.
    maxradius : int
        Maximum radius of a sphere in input units.
    svf_path : pathlib.Path
        Path to the source directory of the SVF.
    workdir : pathlib.Path
        Path to the working directory.
    workdir_clean : bool
        Flag to clean the working directory on deletion.
    omp_threads : int
        Number of threads per process. Specify omp_threads, and num_procs
        as None for no parallel computation.
    num_procs : int
        Number of processes. Specify omp_threads, and num_procs
        as None for no parallel computation.
    shot_noise_threshold : float
        shot_noise_threshold.
    look_for_superpositions : bool , default=True
        If True performs the look for superpostions step.
    clean_duplicates : bool, default=True
        If True performs the clean duplicates step.

    """

    _shot_noise_threshold = attr.field(
        default=20, alias="shot_noise_threshold"
    )
    _look_for_superpositions = attr.field(
        default=True, alias="look_for_superpositions"
    )
    _clean_duplicates = attr.field(default=True, alias="clean_duplicates")

    @property
    def shot_noise_threshold(self):
        """Return the shot noise threshold value."""
        return self._shot_noise_threshold

    @property
    def look_for_superpositions(self):
        """Return look_for_superpositions value."""
        return self._look_for_superpositions

    @property
    def clean_duplicates(self):
        """Return clean_duplicates value."""
        return self._clean_duplicates
    
    def __del__(self):
        return super().__del__()

    def model_find(self, box):
        """Performs PopCorn Search."""
        model_find_parameters = super().model_find(box=box)

        # Before continuing minradius must be re-configured
        _pc_wrapper.read_and_modify_config(
            config_file_path=self._full_run_workdir / FileNames.CONFIG,
            section="INPUT_PARAMS",
            parameter="MINRADIUS",
            new_value=str(self._shot_noise_threshold),
        )

        popcorn_params = [
            f"config={self._full_run_workdir / FileNames.CONFIG}"
        ]

        if self.omp_threads is None and self.num_procs is None:
            self._env.run(popcorn_params, exe="popcorn", run_work_dir=self._full_run_workdir)
            

        else:
            env = os.environ.copy()
            env["OMP_NUM_THREADS"] = str(self.omp_threads)
            before = sh.Command("mpirun").bake("-np", str(self.num_procs), "--bind-to", "core")
            self._env.run(
                popcorn_params,
                exe="popcorn",
                run_work_dir=self._full_run_workdir,
                _before=before
                )
            
        if self._clean_duplicates:
            self._env.run(popcorn_params, exe="clean_duplicates", run_work_dir=self._full_run_workdir)
        elif self.look_for_superpositions:
            self._env.run(popcorn_params, exe="compute_intersecs", run_work_dir=self._full_run_workdir)

        return model_find_parameters

    def build_voids(self, model_find_parameters):
        """
        Builds voids in the model based on provided parameters.

        Parameters
        ----------
        model_find_parameters : dict
            A dictionary of parameters used to locate model features.

        Returns
        -------
        tuple
            A tuple containing tracers, centers, and additional information
            regarding the files directory and effective radii.
        """

        tracers, popcorn_centers, extra = self._recover_files()
        return tracers, popcorn_centers, extra

    def build_popcorn_from_svf_popcorn(self, box=None, to_pickle=False):

        # Before continuing minradius must be re-configured
        _pc_wrapper.read_and_modify_config(
            config_file_path=self._full_run_workdir / FileNames.CONFIG,
            section="INPUT_PARAMS",
            parameter="MINRADIUS",
            new_value=str(self._shot_noise_threshold),
        )

        popcorn_params = [
            f"config={self._full_run_workdir / FileNames.CONFIG}"
        ]

        if self.omp_threads is None and self.num_procs is None:
            self._env.run(popcorn_params, exe="popcorn", run_work_dir=self._full_run_workdir)

        else:
            env = os.environ.copy()
            env["OMP_NUM_THREADS"] = str(self.omp_threads)
            before = sh.Command("mpirun").bake("-np", str(self.num_procs), "--bind-to", "core")
            self._env.run(
                popcorn_params,
                exe="popcorn",
                run_work_dir=self._full_run_workdir,
                _before=before
                )
        tracers, popcorn_centers, extra = self._recover_files()

        voids = Voids(
            method=type(self).__name__,
            box=box,
            tracers_in_voids_=tracers,
            centers_=popcorn_centers,
            extra_=extra,
        )
        # Save to pickle file when to_pickle is True
        if to_pickle:
            filename = str(type(self).__name__) + ".pkl"
            voids.to_pickle(self._full_run_workdir.parent / filename)

        return voids

    def _recover_files(self, **params):
        # Get popvoids
        voids, spheres = _pc_postprocessing.get_properties(
            filename=self._full_run_workdir / FileNames.POPFILE
        )
        # Sort voids and spheres ascending in index
        voids.sort_values(by=["id"], inplace=True)
        spheres.sort_values(by=["id"], inplace=True)

        # Get Tracers
        tracers = voids.tracers
        # Get centers of the first sphere
        class0_spheres = spheres[spheres["level"] == 0.0]
        extra = {
            "files_directory_path": self._full_run_workdir,
            "volume": voids.volume,
            "voids": voids,
            "spheres": spheres,
        }
        popcorn_centers = np.array(class0_spheres[["x", "y", "z"]])

        return tracers, popcorn_centers, extra

