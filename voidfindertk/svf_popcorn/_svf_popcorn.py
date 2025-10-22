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


"""Module that holds functions and methods that are used to run SVF Popcorn \
void finder."""


# =============================================================================
# IMPORTS
# =============================================================================

import pathlib


import attr

import numpy as np


from . import _svf_pc_postprocessing, _svf_pc_wrapper
from ..core import FileBasedVoidFinderABC
from ..environments import Apptainer
from ..settings import SETTINGS
from ..utils import validators


class Paths:
    """
    A class to store paths used in the Popcorn void finder.

    Attributes
    ----------
    SVF : pathlib.Path
        Path to the source folder of the Popcorn void finder.
    CONFFILE : pathlib.Path
        Path to the configuration folder within the SVF directory.
    """

    # Path to the src folder of Popcorn.
    SVF = pathlib.Path(SETTINGS.popcorn_path)
    # Path to the configuration File of Popcorn.
    CONFFILE = SVF / "configuration"


class FileNames:
    """
    A class to hold the file names used in the Popcorn void finder project.

    Attributes
    ----------
    CONFIG : str
        Name of the configuration file.
    TRSFILE : str
        Name of the tracer file.
    SPHFILE : str
        Name of the spherical voids catalogue file.
    POPFILE : str
        Name of the popcorn voids catalogue file.
    RAWPOPFILE : str
        Name of the raw popcorn voids file before cleaning.
    PAIRSFILE : str
        Name of the file containing pairs of touching popcorn voids.
    """

    CONFIG = "vars.conf"
    TRSFILE = "trsfile.dat"
    SPHFILE = "sphfile.dat"
    POPFILE = "popfile.dat"
    RAWPOPFILE = "rawpopfile.dat"
    PAIRSFILE = "pairsfile.dat"


@attr.define(frozen=True)
class _DefaultContainer:
    APP_PREFIX = "/app/popcorn_void_finder"


@attr.define
class SVFPopCorn(FileBasedVoidFinderABC):
    """PopCornVF class for void finding and analysis.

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

    Notes
    -----
    MASSMIN popcorns parameter in vars.conf file is always set to when using
    this interface. This way all the masses in the input file are considered.
    In order to constrain the mass of the input please use the box method:
    box.mass_cutoff(mass_threshold=<threshold>).
    """

    _auxfiles = attr.field(default="true", alias="auxfiles")
    # INPUT PARAMETERS
    _boxsize = attr.field(default=1000.0, alias="boxsize")
    _densth = attr.field(default=-0.9, alias="densth")
    _minradius = attr.field(default=5, alias="minradius")
    _maxradius = attr.field(default=100, alias="maxradius")
    # Path to Source folder
    _svf_path = attr.field(
        default=None, alias="svf_path"
    )  # Path to source directory of SVF
    # mpi flags:
    _omp_threads = attr.field(default=None, alias="omp_threads")
    _num_procs = attr.field(default=None, alias="num_procs")
    _env = attr.field(default=None, alias="environment")

    # Set path to extra files
    # TODO: Todo lo referido a environment enviarlo a vf_abc ya es generico
    def __attrs_post_init__(self):
        """Post init Method."""
        if self._env is None:
            self._env = Apptainer.vft_current_release(
                app_prefix=_DefaultContainer.APP_PREFIX,
            )
        else:
            validators.environment_validator(self._env)

        # Use postinit of abc to set workdir
        super().__attrs_post_init__()

    def __del__(self):
        return super().__del__()

    # PROPERTIES ==============================================================

    @property
    def auxfiles(self):
        """Returns the flag for auxiliary files."""
        return self._auxfiles

    @property
    def boxsize(self):
        """Returns the length of the box."""
        return self._boxsize

    @property
    def densth(self):
        """Returns the density threshold."""
        return self._densth

    @property
    def env(self):
        """Returns enviroment."""
        return self._env

    @property
    def minradius(self):
        """Returns the minimum radius for void detection."""
        return self._minradius

    @property
    def maxradius(self):
        """Returns the maximum radius for void detection."""
        return self._maxradius

    @property
    def svf_path(self):
        """Returns the path to the SVF directory."""
        return self._svf_path

    @property
    def omp_threads(self):
        """Returns the OMP threads."""
        return self._omp_threads

    @property
    def num_procs(self):
        """Returns num procs."""
        return self._num_procs

    # INTERNAL ================================================================
    # Directory Creator

    def preprocess(self, box):
        """
        Placeholder for preprocessing the box object.

        Parameters
        ----------
        box : Object
            The box object to preprocess.

        Returns
        -------
        Object
            The processed box object.
        """
        # 1. Map box to dict
        dict_box = box.to_dict()

        # 2. Remove cosmo attribute since it has no len()
        cosmo = dict_box.pop("cosmo")

        # 3. modified_values is the new dict with the missing dummy values
        modified_values = {}

        # 4. Add the removed cosmo to this new set of values
        modified_values["cosmo"] = cosmo

        # 5. All values should be the same
        n_values = list(map(len, dict_box.values()))
        max_n_values = np.max(n_values)

        # Set dummy missing values
        for n_, key in zip(
            n_values, ["x", "y", "z", "vx", "vy", "vz", "m", "redshift"]
        ):  # Setting dummy values is done for the following keys only
            if n_ == 0 and key in ["vx", "vy", "vz", "m"]:
                modified_values[key] = np.zeros(max_n_values)

        box2 = box.copy(**modified_values)

        return box2

    def model_find(self, box):
        """
        Performs Void Finding with PopCorn Void Finder.

        Runs the POPCORN void finder by creating the input file and the
        vars.conf parameter file and then running the binary using command line
        instructions.

        Parameters
        ----------
            box : Object
                Box object that holds the tracer properties.

        Returns
        -------
            Dictionary with two parameters:
                - run_work_dir : path to the working directory.
                - box : Box Object.

        Notes
        -----
        To run the POPCORN void finder, an input tracer and a configuration
        file are needed. The input tracer file is built using the Box Object.
        The configuration file is built using the parameters of the class.
        """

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
            boxsize=str(self._boxsize),
            densth=str(self._densth),
            minradius=str(self._minradius),
            maxradius=str(self._maxradius),
            massmin=str(0),
            eps=str(1e-5),
            path=str(
                self._full_run_workdir / FileNames.CONFIG
            ),  # Workdir path
        )

        # Generate dataset file from box
        _svf_pc_wrapper.popcorn_svf_input_data_builder(
            box=box, file_path=str(self._full_run_workdir / FileNames.TRSFILE)
        )  # Save File to workdir

        # Run Void Finder
        svf_params = [f"config={self._full_run_workdir / FileNames.CONFIG}"]

        # Run without mpi
        if self.omp_threads is None and self.num_procs is None:
            self._env.run(
                "svf", args=svf_params, working_dir=self._full_run_workdir
            )
        # Run with mpi
        else:
            self._env.mpirun(
                "svf",
                args=svf_params,
                num_procs=self._num_procs,
                num_cores=self._omp_threads,
                working_dir=self._full_run_workdir,
            )

        return {"box": box}

    def build_voids(self, model_find_parameters):
        """
        Postprocess outputs from PopCorn Void Finder output files.

        Postprocesses the outputs of the POPCORN (spherical) void finder to get
        the list of tracers inside each void (if any) and properties found by
        this method.

        Parameters
        ----------
            model_find_parameters : Dict
                Parameters obtained from the model_find step.

        Returns
        -------
            tracers_in_voids : tuple
                List of indexes of tracers (relative to the Box object index)
                inside each void.

            centers : numpy 2D array
                (x, y, z) coordinates of each center for each void.

            extra : Dict
                Dictionary with extra parameters, varying from properties to
                directory paths.
        """
        # Retrieve box from box object
        box = model_find_parameters["box"]

        # Get void Properties
        properties = _svf_pc_postprocessing.get_void_properties(
            popcorn_output_file_path=str(
                self._full_run_workdir / FileNames.SPHFILE
            )
        )

        # Get tracers in void
        tracers_in_voids = _svf_pc_postprocessing.get_tracers_in_voids(
            box=box,
            popcorn_output_file_path=str(
                self._full_run_workdir / FileNames.SPHFILE
            ),
        )
        # Get centers coordinates
        centers = np.array(properties[["x", "y", "z"]])

        # Build extra
        extra = {
            "radius": np.array(properties["r"]),
            "volume": (4 / 3) * np.pi * np.array(properties["r"]) ** 3,
            "properties": properties,
        }
        return tuple(tracers_in_voids), centers, extra

    def _recover_files(self, **params):
        box = _svf_pc_postprocessing.get_box_from_tracers_file(
            tracers_file_path=self._full_run_workdir / FileNames.TRSFILE,
        ) if "box" not in params.keys() else params["box"]

        tracers_in_voids, centers, extra = self.build_voids(
            model_find_parameters={"box": box}
        )
        
        return tracers_in_voids, centers, extra, box
