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

"""Pylians void_library interface."""

# =============================================================================
# IMPORTS
# =============================================================================
import os
import pathlib

 
import attrs

import numpy as np

from . import _pylians_vf_wrapper as wrapper
from . import _pylians_vf_postprocess as postprocess


from ..core.catalogue import catalogue
from ..core.finders import FileBasedVoidFinderABC
from ..environments import Apptainer
from ..utils import validators
from ..io import read_table


# =============================================================================
# PYLIANS VOID_FINDER WRAPPER
# =============================================================================

@attrs.define(frozen=True)
class _DefaultContainer:
    APP_PREFIX = "/app/pylians"


@attrs.define
class Filenames:
    void_positions="void_positions.txt"
    void_input_radius="void_input_radius.txt"
    void_output_radius="void_output_radius.txt"
    config_file="config.ini"
    xyz_arr_filename="xyz.txt"
    box="box.txt"
    pylians_voids="pylians_voids"


@attrs.define(repr=False, kw_only=True)
class PyliansVoidFinder(FileBasedVoidFinderABC):

    """
    Parameters
    ----------
        radius : np.ndarray
            Radius values to conduct the search. This void finder uses a pre
            defined bind edges to conduct the search.
        grid_voxels : int
            Grid voxels used for the density field smoothing computations.
            Input values are tipycally powers of 2.
        mass_assigment_scheme : str,{'NGP', 'CIC', 'TSC', 'PCS'}; default 'CIC'
            Mass assigment scheme of the Pylians MAS Library.
            Available values are {NGP, CIC, TSC, PCS}
            This sets the scheme to contruct the density field from a 3D
            distribution of particles.
        threshold : float
            The density contrast (rho - rho_med) / rho_med - 1
        threads1 : int
            Number of cpus per node for the Pylians void_finder routines using
            openmp
        threads2 : int
            Secondary openmp cpus per node. Included for paralell improvement
            os some routines. Keep at 4 maxmimum.
        void_field: Bool
            Whether to return or not a binary value field with voids identified
            as 1 or 0 if they are absent. If this value is True a pickle object
            of the Pylians void will be saved.
        env : EnvironmentABC or None
            Execution environment used to run the void finder. This can be an
            instance of a containerized environment such as `Apptainer`, or a
            native host-based environment via `Host`. If `None`, the
            environment must be set manually before executing any void finding
            operations.
        workdir : str, optional
            Path to the working directory. In this directory, subdirectories
            run_work_dir are going to be created. Each run_work_dir will have
            a particular run of a model. If None, a temporary directory is
            created.
        run_work_dir : str, optional
            Name of the run_work_dir used to store this particular search.
            If None the name is generated under a particular random suffix to
            distinguish this run_work_dir from other inside workdir.
        workdir_clean : bool, optional
            Whether to clean or not the run_work_dir, this meaning erase all
            its contents. Default is False.
        full_run_workdir : pathlib.Path
            Full path to the run_work_dir (workdir/run_work_dir).
    """

    _radius_array:np.ndarray = attrs.field(alias="radius")
    _grid:int = attrs.field(default=512, alias="grid_voxels")
    _mas:str = attrs.field(default='CIC', alias="mass_assigment_scheme")
    _threshold:float = attrs.field(default=-0.8, alias="threshold")
    _threads1:int = attrs.field(default=4, alias="threads1")
    _threads2:int = attrs.field(default=4, alias="threads2")
    _void_field:bool = attrs.field(default=True, alias="void_field")
    _env = attrs.field(default=None, alias="environment")


    @property
    def radius_array(self):
        return self._radius_array
    @property
    def workdir(self):
        return self._workdir
    @property
    def grid(self):
        return self._grid
    @property
    def mas(self):
        return self._mas
    @property
    def threshold(self):
        return self._threshold
    @property
    def threads1(self):
        return self._threads1
    @property
    def threads2(self):
        return self._threads2
    @property
    def void_field(self):
        return self._void_field
    @property
    def env(self):
        """Execution environment (e.g., Apptainer)."""
        self._env

    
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
    

    def preprocess(self, box):
        np.savetxt(self._full_run_workdir / Filenames.box, box.xyz_)
        return box

    
    def model_find(self, box):

        wrapper.build_configuration_file(
            boxsize=box.size,
            grid_voxels=self._grid,
            mass_assigment_scheme=self._mas,
            threshold=self._threshold,
            threads1=self._threads1,
            threads2=self._threads2,
            void_field=self._void_field,
            output_filename=self._full_run_workdir / Filenames.config_file
        )

        wrapper.save_xyz(
            xyz=box.xyz_,
            output_filename=self._full_run_workdir / Filenames.xyz_arr_filename
        )

        wrapper.save_radius(
            radius=self._radius_array,
            output_filename=self._full_run_workdir / Filenames.void_input_radius
        )

        # To run this we need a Host pointing to python environment with an
        # installation of pylians void finder:
        # host = Host(prefix="/home/jorgefederico/miniconda3/envs/pylians_env2/bin")
        # The only argument that is required by our script is the directory
        # where the input/output files are going to be located.
        self._env.run(
            "python", # Command to be run
            args=[
                "_run_pylians.py", # The current script
                "--input-dir", # Refers to the input variable of the script
                str(self._full_run_workdir) # The actual input variable
            ],
            # Directory with the location of our script
            working_dir=str(pathlib.Path(os.path.abspath(__file__)).parent)
        )

        return {"box":box}



    def build_voids(self, model_find_parameters):

        tracers_index, centers, extra, _ = self._recover_files(
            box=model_find_parameters["box"]
            )

        return tracers_index, centers, extra

    def _recover_files(self, box=None):

        if box is not None:
            validators.isinstance_of(value=box, obj=catalogue.Box, name=box)
        else:
            box = read_table(
                self._full_run_workdir / Filenames.box, sep=r"\s+",
                usecols=[0,1,2], names=['x','y','z']
                )
        centers = postprocess.load_positions(
            input_file_name=self._full_run_workdir / Filenames.void_positions)
        radius = postprocess.load_radius(
            input_file_name=self._full_run_workdir / Filenames.void_output_radius)

        # tracers_index = postprocess.find_tracers(
        #     radius=radius,
        #     centers=centers,
        #     box=box
        # )
        # Compute density for each void
        # density = postprocess.compute_density(
        #     tracers_idx=tracers_index, radius=radius
        # )

        extra = {
            "radius":radius
        }
        return None, centers, extra, box