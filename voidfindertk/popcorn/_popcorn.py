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


import attr

import numpy as np


from . import _pc_postprocessing, _pc_wrapper
from ..utils import validators
from ..core.voids import Voids
from ..svf_popcorn import FileNames, SVFPopCorn, _svf_pc_wrapper


# =============================================================================
# VFINDER
# =============================================================================


@attr.define
class PopCorn(SVFPopCorn):  # TODO : Change names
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
    env : EnvironmentABC or None
        Execution environment used to run the void finder. This can be an
        instance of a containerized environment such as `Apptainer`, or a
        native host-based environment via `Host`. If `None`, the environment
        must be set manually before executing any void finding operations.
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

    def __attrs_post_init__(self):
        """Initialize attributes after object creation (attrs hook)."""
        return super().__attrs_post_init__()

    def __del__(self):
        """Clean up resources and working directory on deletion."""
        return super().__del__()

    def model_find(self, box):
        """Perform PopCorn Search.

        Parameters
        ----------
            box : voidfindertk.box
                Input tracers object.

        Returns
        -------
            model_find_parameters : dict
                Parameters from obtained from model_find of svf_popcorn.
        """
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

        # Manage processes
        processes = ["popcorn"]  # Defaul process
        if self._look_for_superpositions:
            processes.append("compute_intersecs")
        if self._clean_duplicates:
            processes.append("clean_duplicates")

        # Run without mpi
        if self.omp_threads is None and self.num_procs is None:
            for proc in processes:
                self._env.run(
                    proc,
                    args=popcorn_params,
                    working_dir=self._full_run_workdir,
                )
        # Run with mpi
        else:
            # Remove compute_intersects and clean_duplicates.
            processes.pop()
            processes.pop()
            for proc in processes:
                self._env.mpirun(
                    proc,
                    args=popcorn_params,
                    num_procs=self._num_procs,
                    num_cores=self._omp_threads,
                    working_dir=self._full_run_workdir,
                )
            # Must be run without MPI
            self._env.run(
                    "compute_intersecs",
                    args=popcorn_params,
                    working_dir=self._full_run_workdir,
                )
            # Can be run with MPI
            self._env.mpirun(
                    "clean_duplicates",
                    args=popcorn_params,
                    num_procs=self._num_procs,
                    num_cores=self._omp_threads,
                    working_dir=self._full_run_workdir,
                )

        return model_find_parameters

    def build_voids(self, model_find_parameters):
        """
        Build voids in the model based on provided parameters.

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
        tracers, popcorn_centers, extra, _ = self._recover_files(
            box=model_find_parameters["box"])
        return tracers, popcorn_centers, extra
    
    def spherical_to_popcorn(self, voids:Voids, to_pickle=True):

        validators.isinstance_of(value=voids, obj=Voids)


        _pc_postprocessing.build_tracers_file_from_voids(
            voids=voids, filename=self._full_run_workdir / FileNames.TRSFILE
        )

        _pc_postprocessing.build_popcorn_spheres_file_from_voids(
            voids=voids, filename=self._full_run_workdir / FileNames.SPHFILE,
            delta=self._densth
        )

        # Create config file on Workdir
        _svf_pc_wrapper.config_file_maker(
            # Files
            trsfile=str(self._full_run_workdir / FileNames.TRSFILE),
            filefmt="ASCII",
            num_file=str(1),
            sphfile=str(self._full_run_workdir / FileNames.SPHFILE),
            popfile=str(self._full_run_workdir / FileNames.POPFILE),
            auxfiles=str(self._auxfiles),
            rawpopfile=str(self._full_run_workdir / FileNames.RAWPOPFILE),
            pairsfile=str(self._full_run_workdir / FileNames.PAIRSFILE),
            # Parameters
            boxsize=str(voids.box.size),
            densth=str(self._densth),
            minradius=str(self._shot_noise_threshold),
            maxradius=str(self._maxradius),
            massmin=str(0),
            eps=str(1e-5),
            path=str(
                self._full_run_workdir / FileNames.CONFIG
            ),  # Workdir path
        )

        popcorn_params = [
            f"config={self._full_run_workdir / FileNames.CONFIG}"
        ]

        # Manage processes
        processes = ["popcorn"]  # Defaul process

        if self._look_for_superpositions:
            processes.append("compute_intersecs")
        if self._clean_duplicates:
            processes.append("clean_duplicates")

        # Run without mpi
        if self.omp_threads is None or self.num_procs is None:
            for proc in processes:
                self._env.run(
                    proc,
                    args=popcorn_params,
                    working_dir=self._full_run_workdir,
                )
        # Run with mpi
        else:
            # Remove compute_intersects and clean_duplicates.
            processes.pop()
            processes.pop()
            for proc in processes:
                self._env.mpirun(
                    proc,
                    args=popcorn_params,
                    num_procs=self._num_procs,
                    num_cores=self._omp_threads,
                    working_dir=self._full_run_workdir,
                )
            # Must be run without MPI
            self._env.run(
                    "compute_intersecs",
                    args=popcorn_params,
                    working_dir=self._full_run_workdir,
                )
            # Can be run with MPI
            self._env.mpirun(
                    "clean_duplicates",
                    args=popcorn_params,
                    num_procs=self._num_procs,
                    num_cores=self._omp_threads,
                    working_dir=self._full_run_workdir,
                )


        tracers, popcorn_centers, extra, box = self._recover_files(box=voids.box)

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
            voids.to_pickle(self._full_run_workdir / filename)

        return voids




























    def build_popcorn_from_svf_popcorn(self, box=None, to_pickle=True):
        """
        Build voids in the model based on provided parameters.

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

        # Manage processes
        processes = ["popcorn"]  # Defaul process

        if self._look_for_superpositions:
            processes.append("compute_intersecs")
        if self._clean_duplicates:
            processes.append("clean_duplicates")

        # Run without mpi
        if self.omp_threads is None or self.num_procs is None:
            for proc in processes:
                self._env.run(
                    proc,
                    args=popcorn_params,
                    working_dir=self._full_run_workdir,
                )
        # Run with mpi
        else:
            # Remove compute_intersects and clean_duplicates.
            processes.pop()
            processes.pop()
            for proc in processes:
                self._env.mpirun(
                    proc,
                    args=popcorn_params,
                    num_procs=self._num_procs,
                    num_cores=self._omp_threads,
                    working_dir=self._full_run_workdir,
                )
            # Must be run without MPI
            self._env.run(
                    "compute_intersecs",
                    args=popcorn_params,
                    working_dir=self._full_run_workdir,
                )
            # Can be run with MPI
            self._env.mpirun(
                    "clean_duplicates",
                    args=popcorn_params,
                    num_procs=self._num_procs,
                    num_cores=self._omp_threads,
                    working_dir=self._full_run_workdir,
                )


        tracers, popcorn_centers, extra, box = self._recover_files(box=box)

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
            voids.to_pickle(self._full_run_workdir / filename)

        return voids

    def _recover_files(self, **params):

        if "box" in params.keys():
            box = params['box']
        else:
            _, _, _, box = super()._recover_files()

        # Get popvoids
        voids, spheres = _pc_postprocessing.get_properties(
            filename=self._full_run_workdir / FileNames.POPFILE
        )

        # Sort voids and spheres ascending in index
        voids.sort_values(by=["id"], inplace=True)
        spheres.sort_values(by=["id"], inplace=True)
        voids.to_csv(
            self._full_run_workdir / FileNames.POPTABLE, index=False)
        spheres.to_csv(
            self._full_run_workdir / FileNames.POPSPHERESTABLE, index=False)

        # Get Tracers
        tracers = voids.tracers
        # Get centers of the first sphere
        class0_spheres = spheres[spheres["level"] == 0.0]
        extra = {
            # "files_directory_path": self._full_run_workdir,
            "volume": voids.volume,
            "voids": voids,
            "spheres": spheres,
        }
        popcorn_centers = np.array(class0_spheres[["x", "y", "z"]])

        return tracers, popcorn_centers, extra, box
