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

"""Module that holds functions and methods that are used to run the ZOBOV \
python wrapper methods in a coherent step by step."""

# =============================================================================
# IMPORTS
# =============================================================================

import datetime
import os
import pathlib
import random
import string
import types


import attr

import numpy as np


from . import _zb_postprocessing
from . import _zb_wrapper as _wrap
from ..core import VoidFinderABC
from ..settings import SETTINGS
from ..utils.images_manager import GetEnv

# =============================================================================
# HELPER CLASSES
# =============================================================================


@attr.define(frozen=True)
class Names:
    """
    Holds Names to suffix inputs for files created using ZOBOV.

    Parameters
    ----------
        OUTPUT_VOZINIT : str
        Suffix of the name used as vozinit input.
    """

    OUTPUT_VOZINIT = "output_vozinit"
    OUTPUT_JOZOV_VOIDS = "output_txt"
    PARTICLES_IN_ZONES = "part_vs_zone"
    ZONES_IN_VOID = "zones_vs_voids"


@attr.define(frozen=True)
class _Files:
    """
    Names of the Box parsed to raw files.

    These files are parsed and saved with the same names (see write_input
    module in _wrapper).

    Attributes
    ----------
    TRACERS_RAW : str
        Name of the raw file for tracers.
    TRACERS_TXT : str
        Name of the ASCII text file for tracers.
    PARTICLES_VS_ZONES_RAW : str
        Name of the raw file for particles in zones.
    PARTICLES_VS_ZONES_ASCII : str
        Name of the ASCII text file for particles in zones.
    OUTPUT_JOZOV_VOIDS_DAT : str
        Name of the raw file for output from JOZOV regarding voids.
    ZONES_VS_VOID_RAW : str
        Name of the raw file for zones in voids.
    ZONES_VS_VOID_ASCII : str
        Name of the ASCII text file for zones in voids.
    """

    TRACERS_RAW = "tracers_zobov.raw"
    TRACERS_TXT = "tracers_zobov.txt"
    PARTICLES_VS_ZONES_RAW = f"{Names.PARTICLES_IN_ZONES}.dat"
    PARTICLES_VS_ZONES_ASCII = f"{Names.PARTICLES_IN_ZONES}_ascii.txt"
    OUTPUT_JOZOV_VOIDS_DAT = f"{Names.OUTPUT_JOZOV_VOIDS}.dat"
    ZONES_VS_VOID_RAW = f"{Names.ZONES_IN_VOID}.dat"
    ZONES_VS_VOID_ASCII = f"{Names.ZONES_IN_VOID}_ascii.txt"


@attr.define(frozen=True)
class _ExecutableNames:
    ZOBOV_LOADER_BIN = "zobov_loader.so"
    TRACERS_IN_ZONES_BIN = "tracers_in_zones.so"
    ZONES_IN_VOIDS_BIN = "zones_in_void.so"


@attr.define(frozen=True)
class _Paths:
    """
    Class that holds paths of reference to the current file and ZOBOV's\
    source directory.

    Attributes
    ----------
    ZOBOV : pathlib.Path
        Path to the src folder of ZOBOV.
    """

    CURRENT_FILE_PATH = executable_path = pathlib.Path(
        os.path.abspath(__file__)
    ).parent
    ZOBOV = pathlib.Path(SETTINGS.zobov_path)
    SO_PATHS = ZOBOV / "src"


# =============================================================================
# FINDER
# =============================================================================


@attr.define
class ZobovVF(VoidFinderABC):
    """
    ZobovVF class for running ZOBOV Void Finder.

    This class provides methods to preprocess data and execute the ZOBOV
    Void Finder algorithm on a given data box.

    Parameters
    ----------
    buffer_size : float, optional
        Buffer size for ZOBOV (default is 0.08). The buffer size sets the size
        in units such that the box size of the data cube is 1, of the buffer
        around each sub-box when calculating the Voronoi diagram.
    boxsize : int, optional
        Range of positions of particles in each dimension (default is 500).
    number_of_divisions : int, optional
        Number of divisions in each dimension of the box (default is 2).
    density_threshold : float (0< density_threshold <1), optional
        Limits the growth in density of a Void in density_threshold*mean,
        where mean is the mean density of the box. A value of 0.2 is
        equivalent to a density contrast of -0.8.
        (default is 0.2)
    zobov_path : str or None, optional
        Path to ZOBOV executable (default is None, uses internal path).
    workdir : str or None, optional
        Temporary working directory path (default is None, creates a new temp
        directory).
    workdir_clean : bool, optional
        Whether to clean up the working directory on deletion (default is
        False).
    dtype : numpy.dtype, optional
        Data type used for computations (default is np.float32).



    Methods
    -------
    preprocess(box)
        Placeholder method for data preprocessing.
    model_find(box)
        Executes the ZOBOV Void Finder algorithm on the provided    Box
        object.
        This step follows these steps:
            1. Build the input data from the input box. This step will parse
            the box data to a raw file that the next step needs
            2. Run ZOBOV's vozinit executable using the input params and the
            tracers input file build in the last step. As the process ends
            an script file will be created (see run_vozinit).
            3. In this step the mentioned script will be run. It will result
            in the output of volume and adjacency files (see run_voztie).
            4. This step will run ZOBOV's jozov executable (see run_jozov)
            This step will result in the output of three files:
                - part_vs_zone.dat : Raw File containing the particles inside
                zones (see run_jozov)
                - zones_vsvoids.dat : Raw File containing the zones inside
                voids (see run_jozov)
                - output_txt.dat : Ascii File containing the voids properties
                (see run_jozov)
            5. This step will create the object Voids that contains the voids
            foud by the method and their properties.

    Notes
    -----
    The ZOBOV Void Finder is executed in several steps including VOZINIT,
    VOZSTEP, and JOZOV.
    """

    _buffer_size = attr.field(default=0.08, alias="buffer_size")
    _boxsize = attr.field(default=500, alias="boxsize")
    _number_of_divisions = attr.field(default=2, alias="number_of_divisions")
    _density_threshold = attr.field(default=0.2, alias="density_threshold")
    _zobov_path = attr.field(default=None, alias="zobov_path")
    _dtype = attr.field(default=np.float32, alias="dtype")

    def __attrs_post_init__(self):
        """Post init Method."""
        if self._zobov_path is None:
            self._zobov_path = _Paths.ZOBOV
        # Use postinit of abc to set workdir
        super().__attrs_post_init__()

    # PROPERTIES ==============================================================
    @property
    def buffer_size(self):
        """Return the buffer size for the ZOBOV void finder."""
        return self._buffer_size

    @property
    def boxsize(self):
        """Return the size of the box for particle positions."""
        return self._boxsize

    @property
    def number_of_divisions(self):
        """Return the number of divisions in each dimension of the box."""
        return self._number_of_divisions

    @property
    def density_threshold(self):
        """Return the density threshold for void growth."""
        return self._density_threshold

    @property
    def zobov_path(self):
        """Return the path to the ZOBOV executable."""
        return self._zobov_path

    @property
    def dtype(self):
        """Return the data type used for computations."""
        return self._dtype

    # INTERNAL ================================================================

    def preprocess(self, box):
        """
        Preprocess the data contained in the Box object.

        Placeholder method for data preprocessing.

        Parameters
        ----------
        box : object
            Box object containing data to be preprocessed.

        Returns
        -------
        object
            Preprocessed data.
        """
        return box

    def model_find(self, box):
        """
        Execute the ZOBOV Void Finder algorithm on the provided Box object.

        The execution of ZOBOV involves: write box data into raw files, run
        VOZINIT ---> run VOZSTEP ---> run JOZOV.For a detailed explanation of
        each step see: _wrapper.

        Parameters
        ----------
        box : object
            Box object containing the data box to be analyzed.
        """
        # Retrieve box from Box object
        box = box

        # the tracers files
        tracers_raw_file_path = self._full_run_workdir / _Files.TRACERS_RAW
        tracers_txt_file_path = self._full_run_workdir / _Files.TRACERS_TXT

        # write the box in the files

        _wrap.write_input(
            box=box,
            path_executable=_Paths.CURRENT_FILE_PATH
            / _ExecutableNames.ZOBOV_LOADER_BIN,
            raw_file_path=tracers_raw_file_path,
            txt_file_path=tracers_txt_file_path,
        )

        # VOZINIT =============================================================

        _wrap.run_vozinit(
            vozinit_dir_path=pathlib.Path(self._zobov_path) / "src",
            input_file_path=tracers_raw_file_path,
            buffer_size=self.buffer_size,
            boxsize=self.boxsize,
            number_of_divisions=self.number_of_divisions,
            executable_name=Names.OUTPUT_VOZINIT,
            work_dir_path=self._full_run_workdir,
        )

        # VOZSTEP =============================================================
        # This step is mandatory if VOZINIT was run before

        _wrap.run_voz_step(
            preprocess_dir_path=self._full_run_workdir,
            executable_name=Names.OUTPUT_VOZINIT,
            work_dir_path=self._full_run_workdir,
            voz_executables_path=pathlib.Path(self._zobov_path) / "src",
        )

        # JOZOV ===============================================================
        _wrap.run_jozov(
            jozov_dir_path=pathlib.Path(self._zobov_path) / "src",
            executable_name=Names.OUTPUT_VOZINIT,
            output_name_particles_in_zones=Names.PARTICLES_IN_ZONES,
            output_name_zones_in_void=Names.ZONES_IN_VOID,
            output_name_text_file=Names.OUTPUT_JOZOV_VOIDS,
            density_threshold=self._density_threshold,
            work_dir_path=self._full_run_workdir,
        )
        return {
            "box": box,
        }

    def build_voids(self, model_find_parameters):

        # Get box
        box = model_find_parameters["box"]

        # Process 1:
        # a) Parse tracers in zones raw file in the work directory
        _zb_postprocessing.parse_tracers_in_zones_output(
            executable_path=_Paths.CURRENT_FILE_PATH
            / _ExecutableNames.TRACERS_IN_ZONES_BIN,
            input_file_path=self._full_run_workdir
            / _Files.PARTICLES_VS_ZONES_RAW,
            output_file_path=self._full_run_workdir
            / _Files.PARTICLES_VS_ZONES_ASCII,
        )
        # b) Parse zones in voids raw file in the work directory
        _zb_postprocessing.parse_zones_in_void_output(
            executable_path=_Paths.CURRENT_FILE_PATH
            / _ExecutableNames.ZONES_IN_VOIDS_BIN,
            input_file_path=self._full_run_workdir / _Files.ZONES_VS_VOID_RAW,
            output_file_path=self._full_run_workdir
            / _Files.ZONES_VS_VOID_ASCII,
        )
        # Process 2:
        # a) Get Tracers in voids
        # tinv stands for tracers in voids
        prop_df, tracers_in_voids = _zb_postprocessing.get_tracers_in_voids(
            jozov_output_path=self._full_run_workdir
            / _Files.OUTPUT_JOZOV_VOIDS_DAT,
            tracers_in_zones_path=(
                self._full_run_workdir / _Files.PARTICLES_VS_ZONES_ASCII
            ),
            zones_in_void_path=self._full_run_workdir
            / _Files.ZONES_VS_VOID_ASCII,
        )

        # c) Create extra
        extra = {
            "zobov_path": self._zobov_path,
            "properties": prop_df,
            "volumes": prop_df.VoidVol
        }

        # d) Get centers

        barycentre = _zb_postprocessing.get_center_method("barycentre")
        centers2 = barycentre(
            tracers_volumes_file_path=(
                self._full_run_workdir / f"vol{Names.OUTPUT_VOZINIT}.dat"
            ),
            tracers_in_voids=tracers_in_voids,
            box=box,
        )

        core_particle = _zb_postprocessing.get_center_method("core_particle")
        centers = core_particle(properties_df=prop_df, box=box)

        return (
            tuple(tracers_in_voids),
            types.SimpleNamespace(core_particle=centers, barycenter=centers2),
            extra,
        )

    def _recover_files(self, **params):
        tracers_in_voids, centers, extra = self.build_voids(
            model_find_parameters=dict(params)
        )
        return tracers_in_voids, centers, extra
    
    def find(self, box, box_copy=False, to_pickle=True):
        # The returned voids have two centers
        void = super().find(box=box, box_copy=box_copy, to_pickle=to_pickle)
        return _get_void_from_core_particle_and_barycenter(void=void)
    
    def build_from_existing_files(self, box, to_pickle=False, **params):
        void = super().build_from_existing_files(
            box=box, to_pickle=to_pickle, **params
        )
        return _get_void_from_core_particle_and_barycenter(void=void)



@attr.define
class ZobovVFApt(ZobovVF):
    """
    Wrapper for Zobov image from Apptainer.

    Use this wrapper if you do not have installed Zobov. It will download
    The zobov (version 1.2) Apptainer image if it does not find any.

    By default the image is stored in the cache directory: ~/.cache/ (Linux),
    ~/Library/Caches/ (macOS) or %LOCALAPPDATA% (Windwos) / voidfinder-toolkit.
    Parameters
    ----------
    buffer_size : float, optional
        Buffer size for ZOBOV (default is 0.08). The buffer size sets the size
        in units such that the box size of the data cube is 1, of the buffer
        around each sub-box when calculating the Voronoi diagram.
    boxsize : int, optional
        Range of positions of particles in each dimension (default is 500).
    number_of_divisions : int, optional
        Number of divisions in each dimension of the box (default is 2).
    density_threshold : float (0< density_threshold <1), optional
        Limits the growth in density of a Void in density_threshold*mean,
        where mean is the mean density of the box. A value of 0.2 is
        equivalent to a density contrast of -0.8.
        (default is 0.2)
    zobov_path : str or None, optional
        Path to ZOBOV executable (default is None, uses internal path).
    workdir : str or None, optional
        Temporary working directory path (default is None, creates a new temp
        directory).
    workdir_clean : bool, optional
        Whether to clean up the working directory on deletion (default is
        False).
    """

    _zobov_path = attr.field(
        default=pathlib.Path(GetEnv.CACHE_PATH) / GetEnv.ZOBOV,
        alias="zobov_path",
    )

    def __attrs_post_init__(self):
        super().__attrs_post_init__()
        if not GetEnv.check_sif(finder_option=GetEnv.ZOBOV):
            GetEnv.get_enviroment(finder_option=GetEnv.ZOBOV)

    def _create_run_work_dir(self):
        """
        Creates and returns a unique temporary working directory.

        Returns
        -------
        pathlib.Path
            The path to the created working directory.
        """
        # Create a safe timestamp
        timestamp = datetime.datetime.now().strftime("%Y%m%dT%H%M%S")

        # Add a short random suffix to ensure uniqueness
        rand_suffix = "".join(
            random.choices(string.ascii_lowercase + string.digits, k=6)
        )

        # Create the full directory path
        safe_dirname = f"run_zobov{timestamp}_{rand_suffix}"
        run_workdir = self._workdir / safe_dirname

        # Now mkdir should never fail due to collision
        run_workdir.mkdir(parents=True, exist_ok=False)

        return run_workdir

    def __del__(self):
        return super().__del__()

    def model_find(self, box):
        """
        Execute the ZOBOV Void Finder algorithm on the provided Box object.

        The execution of ZOBOV involves: write box data into raw files, run
        VOZINIT ---> run VOZSTEP ---> run JOZOV.For a detailed explanation of
        each step see: _wrapper.

        Parameters
        ----------
        box : object
            Box object containing the data box to be analyzed.
        """
        # Retrieve box from Box object
        box = box

        # the tracers files
        tracers_raw_file_path = self._full_run_workdir / _Files.TRACERS_RAW
        tracers_txt_file_path = self._full_run_workdir / _Files.TRACERS_TXT

        # write the box in the files

        _wrap.write_input(
            box=box,
            path_executable=_Paths.CURRENT_FILE_PATH
            / _ExecutableNames.ZOBOV_LOADER_BIN,
            raw_file_path=tracers_raw_file_path,
            txt_file_path=tracers_txt_file_path,
        )

        # VOZINIT =============================================================

        _wrap.run_vozinit_apptainer(
            vozinit_dir_path=pathlib.Path(GetEnv.CACHE_PATH) / GetEnv.ZOBOV,
            input_file_path=tracers_raw_file_path,
            buffer_size=self.buffer_size,
            boxsize=self.boxsize,
            number_of_divisions=self.number_of_divisions,
            executable_name=Names.OUTPUT_VOZINIT,
            work_dir_path=self._full_run_workdir,
        )

        # VOZSTEP =============================================================
        # Run voz1b1
        # Generate combinations based on the number of divisions
        combinations = _wrap.generate_division_combinations(
            numdiv=self.number_of_divisions
        )
        for combination in combinations:
            _wrap.run_voz1b1_apptainer(
                input_file_path=tracers_raw_file_path,
                buffer_size=self.buffer_size,
                boxsize=self.boxsize,
                executable_name=Names.OUTPUT_VOZINIT,
                number_of_divisions=self.number_of_divisions,
                binary_division=combination,
                voz1b1_dir_path=pathlib.Path(GetEnv.CACHE_PATH) / GetEnv.ZOBOV,
                work_dir_path=self._full_run_workdir,
            )

        # VOZTIE ==============================================================
        _wrap.run_voztie_apptainer(
            number_of_divisions=self.number_of_divisions,
            executable_name=Names.OUTPUT_VOZINIT,
            voztie_dir_path=pathlib.Path(GetEnv.CACHE_PATH) / GetEnv.ZOBOV,
            work_dir_path=self._full_run_workdir,
        )

        # JOZOV ===============================================================
        _wrap.run_jozov_apptainer(
            jozov_dir_path=pathlib.Path(GetEnv.CACHE_PATH) / GetEnv.ZOBOV,
            executable_name=Names.OUTPUT_VOZINIT,
            output_name_particles_in_zones=Names.PARTICLES_IN_ZONES,
            output_name_zones_in_void=Names.ZONES_IN_VOID,
            output_name_text_file=Names.OUTPUT_JOZOV_VOIDS,
            density_threshold=self._density_threshold,
            work_dir_path=self._full_run_workdir,
        )
        return {
            "run_work_dir": self._full_run_workdir,
            "box": box,
        }


# =============================================================================
# UTILS
# =============================================================================

def _get_void_from_core_particle_and_barycenter(void):
    parameters = {
            "method": void.method,
            "box": void.box,
            "tracers_in_voids_": void.tracers_in_voids_,
            "extra_": void.extra_,
        }

    core_particle_voids = void._create_new_instance(
        parameters=parameters.update({"centers_":void.centers.core_particle})
    )
    barycenter_voids = void._create_new_instance(
        parameters=parameters.update({"centers_":void.centers.barycenter})
    )
    return types.SimpleNamespace(
        core_particle=core_particle_voids,
        barycenter=barycenter_voids
        )