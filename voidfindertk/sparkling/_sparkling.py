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

"""Sparkling Void Finder Wrapper."""

# =============================================================================
# IMPORTS
# =============================================================================
import pathlib
import subprocess

import attr

from . import _sparkling_postprocessing as postprocess
from . import _sparkling_wrapper as wrapper
from ..core import FileBasedVoidFinderABC, SurveyVoidFinder

# =============================================================================
# SPARKLING
# =============================================================================


@attr.define(frozen=True)
class FILENAMES:
    """Default filenames used by Sparkling for I/O."""

    tracers_filename = "tracers.dat"
    randoms_filename = "randoms.dat"
    voids_filename = "voids.dat"
    params_filename = "paramfile.param"


@attr.define(kw_only=True)
class BoxSparkling(FileBasedVoidFinderABC):
    """Box Sparkling interface.

    Parameters
    ----------
    omp_cores : int
       Number of cores for OpenMP sections.
    boxsize : float
       Box size of the simulation in [Mpc/h].
    maxradiussearch : float
       Maximum expected void radius in [Mpc/h].
    deltathreshold : float
       Integrated density contrast threshold to define a void.
    env : any
        Environment or context object (usage-specific).
    workdir : str
        Path to the working directory. In this directory , subdirectories
        run_work_dir are going to be created. Each run_work_dir will have
        a particular run of a model.
    run_work_dir : str
        Name of the run_work_dir used to store this particular search.
        If None the name is generated under a particular random suffix to
        distinguish this run_work_dir from other inside workdir.

    proxygridsize : float, default=5.0
       Proxy for the size of the grid in [Mpc/h].
    deltaseed : float, default=-0.7
       Density contrast threshold for seeding void candidates.
    overlaptol : float, default=0.0
       Tolerance for void overlap in cleaning procedure.
    seedingmethod : str, default="VORONOI"
       Estimation of the density field to select void candidates.
       Options: "VORONOI", "GRID".
    formattracers : str, default="ASCII"
       Format of the tracer files. Options: "ASCII", "GADGET", "MXXL", \
           "BINARY".
    numfiles : int, default=32
       Number of tracer files (used only for GADGET or MXXL formats).
    filetracers : str
       Path to the file(s) containing tracers (set internally).
    filevoids : str
       Path to the file containing void catalogue (set internally).
    scalepos : float, default=1.0
       Factor to scale tracer positions to [Mpc/h].
    scalevel : float, default=1.0
       Factor to scale tracer velocities to [km/s].
    numranstop : int, default=50
       Number of failed steps before stopping recentering random sampling.
    radincrement : float, default=0.0
       Minimum relative increment in void radius to continue recentering.
    randomseed : int, default=1234
       Random seed used for recentering and stochastic processes.
    rsdist : int, default=0
       Apply redshift-space distortions (0 = No, 1 = Yes).
    redshift : float, default=0.0
       Redshift of the tracer catalogue.
    omegamatter : float, default=0.25
       Matter density parameter of the catalogue.
    omegalambda : float, default=0.75
       Lambda density parameter of the catalogue.
    hubble : float, default=0.73
       Hubble parameter in [Mpc/km/s].
    gdist : int, default=0
       Apply geometrical distortions (0 = No, 1 = Yes).
    fidomegamatter : float, default=0.2
       Fiducial matter density parameter.
    fidomegalambda : float, default=0.8
       Fiducial lambda density parameter.
    fidhubble : float, default=0.7
       Fiducial Hubble parameter in [Mpc/km/s].
    writeprofiles : int, default=1
       Write void profiles (0 = No, 1 = ASCII, 2 = Binary).
    maxprofiledist : float, default=3.0
       Maximum distance (in Rvoid units) to compute void profiles.
    numprofilebins : float, default=30.0
       Number of radial bins to compute void profiles.
    pathprofiles : str
       Output path for writing profile data (set internally).
    innershell : float, default=0.8
       Inner radius (in Rvoid units) to compute void velocities/masses.
    outershell : float, default=1.2
       Outer radius (in Rvoid units) to compute void velocities/masses.

    full_run_workdir : str
        Full path to the run_work_dir.
    workdir_clean : bool
        Whether to clean or not the run_work_dir, this meaning erase all
        its contents.
    """

    # Global Params
    _omp_cores = attr.field(default=4)
    _mpi_tasks = attr.field(default=None)
    _boxsize = attr.field(init=False, default=None)
    _maxradiussearch = attr.field(default=50.0)
    _minradius = attr.field(default=0.0)
    _deltathreshold = attr.field(default=-0.8)
    # Default Attributes
    _proxygridsize = attr.field(default=5.0)
    _deltaseed = attr.field(default=0.0)
    _overlaptol = attr.field(default=0.0)
    _seedingmethod = attr.field(default="VORONOI")
    _formattracers = attr.field(default="ASCII")
    _numfiles = attr.field(default=32)
    _filetracers = attr.field(init=False)
    _filevoids = attr.field(init=False)
    _scalepos = attr.field(default=1.0)
    _scalevel = attr.field(default=1.0)
    # Centering Box params
    _numranstop = attr.field(default=100)
    _radincrement = attr.field(default=0.0)
    _randomseed = attr.field(default=1234)
    # Redshift Params
    _rsdist = attr.field(default=0)
    _redshift = attr.field(default=0.0)
    _omegamatter = attr.field(default=0.25)
    _omegalambda = attr.field(default=0.75)
    _hubble = attr.field(default=0.73)
    # Geometrical dist
    _gdist = attr.field(default=0)
    _fidomegamatter = attr.field(default=0.2)
    _fidomegalambda = attr.field(default=0.8)
    _fidhubble = attr.field(default=0.7)
    # Write Profiles
    _writeprofiles = attr.field(default=0)
    _maxprofiledist = attr.field(default=3.0)
    _numprofilebins = attr.field(default=30.0)
    _pathprofiles = attr.field(init=False)
    # Velocity Mass Centers
    _innershell = attr.field(default=0.8)
    _outershell = attr.field(default=1.2)

    @property
    def omp_cores(self):
        """Number of OpenMP threads to use."""
        return self._omp_cores

    @property
    def mpi_tasks(self):
        """Return the ``mpi_tasks`` attribute."""
        return self._mpi_tasks

    @property
    def boxsize(self):
        """Size of the simulation box in [Mpc/h]."""
        return self._boxsize

    @property
    def maxradiussearch(self):
        """Maximum expected void radius in [Mpc/h]."""
        return self._maxradiussearch

    @property
    def proxygridsize(self):
        """Proxy grid size in [Mpc/h]."""
        return self._proxygridsize

    @property
    def deltathreshold(self):
        """Density contrast threshold used to define voids."""
        return self._deltathreshold

    @property
    def deltaseed(self):
        """Density contrast threshold for seeding void candidates."""
        return self._deltaseed

    @property
    def overlaptol(self):
        """Tolerance for void overlap during cleaning."""
        return self._overlaptol

    @property
    def seedingmethod(self):
        """Density field estimation used to select void candidates."""
        return self._seedingmethod

    @property
    def formattracers(self):
        """Format of the tracer files (ASCII, GADGET, etc.)."""
        return self._formattracers

    @property
    def numfiles(self):
        """Number of tracer files (relevant for GADGET/MXXL)."""
        return self._numfiles

    @property
    def filetracers(self):
        """Path to the file(s) containing tracers."""
        return self._filetracers

    @property
    def filevoids(self):
        """Path to the file containing the void catalogue."""
        return self._filevoids

    @property
    def scalepos(self):
        """Scaling factor for tracer positions."""
        return self._scalepos

    @property
    def scalevel(self):
        """Scaling factor for tracer velocities."""
        return self._scalevel

    # Centering Box params
    @property
    def numranstop(self):
        """Maximum failed steps before stopping recentering."""
        return self._numranstop

    @property
    def radincrement(self):
        """Minimum relative increment in void radius for recentering."""
        return self._radincrement

    @property
    def randomseed(self):
        """Random seed used for recentering and stochastic processes."""
        return self._randomseed

    # Redshift
    @property
    def rsdist(self):
        """Flag to apply redshift-space distortions (0=No, 1=Yes)."""
        return self._rsdist

    @property
    def redshift(self):
        """Redshift of the tracer catalogue."""
        return self._redshift

    @property
    def omegamatter(self):
        """Matter density parameter Ω_m."""
        return self._omegamatter

    @property
    def omegalambda(self):
        """Lambda density parameter Ω_Λ."""
        return self._omegalambda

    @property
    def hubble(self):
        """Hubble parameter (h)."""
        return self._hubble

    # Geometrical
    @property
    def gdist(self):
        """Flag to apply geometrical distortions (0=No, 1=Yes)."""
        return self._gdist

    @property
    def fidomegamatter(self):
        """Fiducial matter density parameter Ω_m, fid."""
        return self._fidomegamatter

    @property
    def fidomegalambda(self):
        """Fiducial lambda density parameter Ω_Λ, fid."""
        return self._fidomegalambda

    @property
    def fidhubble(self):
        """Fiducial Hubble parameter h_fid."""
        return self._fidhubble

    # Profiles
    @property
    def writeprofiles(self):
        """Whether to write void profiles (0=No, 1=ASCII, 2=Binary)."""
        return self._writeprofiles

    @property
    def maxprofiledist(self):
        """Maximum distance in R_void units to compute profiles."""
        return self._maxprofiledist

    @property
    def numprofilebins(self):
        """Number of bins used to compute void profiles."""
        return self._numprofilebins

    @property
    def pathprofiles(self):
        """Path to the directory where profiles are written."""
        return self._pathprofiles

    # Shell variables
    @property
    def innershell(self):
        """Inner radius (in R_void units) for velocity/mass estimation."""
        return self._innershell

    @property
    def outershell(self):
        """Outer radius (in R_void units) for velocity/mass estimation."""
        return self._outershell

    @boxsize.setter
    def boxsize(self, value):
        self._boxsize = value

    def __attrs_post_init__(self):
        """Initialize file paths and environment after object creation."""
        super().__attrs_post_init__()
        self._filetracers = self._full_run_workdir / FILENAMES.tracers_filename
        self._filevoids = self._full_run_workdir / FILENAMES.voids_filename

        # Always define a profiles_path, even if writeprofiles is 0.
        profiles_path = pathlib.Path(self._full_run_workdir) / "profiles"
        profiles_path.mkdir(exist_ok=True)
        self._pathprofiles = profiles_path

    def __del__(self):
        """Clean up resources when object is deleted."""
        return super().__del__()

    def preprocess(self, box):
        """Preprocess a Box before void finding (identity by default)."""
        self._boxsize = box.size
        return box

    def model_find(self, procesed_box):
        """Perform voids search using Sparkling.

        Parameters
        ----------
            procesed_box : voidfindertk.Box
                Input Box parameter.

        Returns
        -------
            dict :
                Dict with voidfindertk.Box parameter.
        """
        # Build tracers file
        wrapper.build_tracers_file(box=procesed_box, path=self._filetracers)
        # Build Param file
        global_params = wrapper.global_parameter_box_params(
            omp_cores=self._omp_cores,
            boxsize=self._boxsize,
            maxradiussearch=self._maxradiussearch,
            minradius=self._minradius,
            proxygridsize=self._proxygridsize,
            deltathreshold=self._deltathreshold,
            deltaseed=self._deltaseed,
            overlaptol=self._overlaptol,
            seedingmethod=self._seedingmethod,
            formattracers=self._formattracers,
            numfiles=self._numfiles,
            filetracers=self._filetracers,
            filevoids=self._filevoids,
            scalepos=self._scalepos,
            scalevel=self._scalevel,
        )
        centering_box_params = wrapper.centering_box_params(
            numranstop=self._numranstop,
            radincrement=self._radincrement,
            randomseed=self._randomseed,
        )
        redshift_params = wrapper.redshift_box_params(
            rsdist=self._rsdist,
            redshift=self._redshift,
            omegamatter=self._omegamatter,
            omegalambda=self._omegalambda,
            hubble=self._hubble,
        )
        gemoetrical_params = wrapper.geometrical_dist_box_params(
            gdist=self._gdist,
            fidomegamatter=self._fidomegamatter,
            fidomegalambda=self._fidomegalambda,
            fidhubble=self._fidhubble,
        )

        void_profiles_params = wrapper.void_profiles_box_params(
            writeprofiles=self._writeprofiles,
            maxprofiledist=self._maxprofiledist,
            numprofilebins=self._numprofilebins,
            pathprofiles=self._pathprofiles,
        )

        outher_shell_params = wrapper.outher_shell_box_params(
            innershell=self._innershell,
            outershell=self._outershell,
        )
        wrapper.build_parameter_file(
            path=self._full_run_workdir / FILENAMES.params_filename,
            global_params=global_params,
            centering_params=centering_box_params,
            redshift_params=redshift_params,
            geometrical_params=gemoetrical_params,
            void_profiles_params=void_profiles_params,
            outher_shell_params=outher_shell_params,
        )
        try:
            func = (
                self._env.mpirun
                if self._mpi_tasks is not None
                else self._env.run
            )
            func(
                "sparkling_box",
                args=[self._full_run_workdir / FILENAMES.params_filename],
                working_dir=self._full_run_workdir,
            )
        except subprocess.CalledProcessError as e:
            print("The following is a SPARKLING error not VoidFinderToolkit\
                    error. VoidFinderToolkit continues.")
            print("Return code:", e.returncode)

            if e.returncode < 0:
                print("Terminated by signal:", -e.returncode)

        return {"box": procesed_box}

    def build_voids(self, model_find_parameters):
        """Build voidfindertk.Void object.

        Parameters
        ----------
            model_find_parameters : dict
                {"box": box} parameter expected.
        """
        output_df = postprocess.read_output(path=self._filevoids)

        centers = output_df[["x", "y", "z"]].to_numpy()
        radius = output_df.radius.to_numpy()

        if self._writeprofiles == 1:
            profiles = postprocess.build_profiles(
                path=self._pathprofiles, n_voids=output_df.shape[0]
            )
            extra = {
                "radius": radius,
                "volume": postprocess.volume(radius=radius),
                "properties": output_df,
                "diff_profile": profiles[0].rho_diff,
                "integrated_profile": profiles[1].rho_cum,
                "velocity_profile": profiles[2].velocity_profile,
                "radius_profiles": profiles[2].radius,
            }
        else:
            extra = {
                "radius": radius,
                "volume": postprocess.volume(radius=radius),
                "properties": output_df,
            }
        return [], centers, extra

    def _recover_files(self, box=None):
        """Recover void parameters from files."""
        box = self._load_box() if box is None else box

        self.boxsize = box.size
        tracers_in_voids, centers, extra = self.build_voids(
            model_find_parameters={"box": box}
        )
        return tracers_in_voids, centers, extra, box


@attr.define
class SurveySparkling(SurveyVoidFinder):
    """Sparkling spherical void finder for surveys.

    Runs the ``sparkling_survey`` executable on a survey catalogue
    (angular positions and redshifts) and a random catalogue. The
    attributes map to the Sparkling survey parameters file; the input,
    output and profile paths, the redshift limits and the cosmology are
    set automatically from the working directory and the input catalogues.
    """

    _ompcores = attr.field(default=4)
    _mpi_tasks = attr.field(default=None)

    _maxradiussearch = attr.field(default=100.0)
    _proxygridsize = attr.field(default=20.0)
    _deltathreshold = attr.field(default=-0.8)
    _deltaseed = attr.field(default=0.0)
    _overlaptol = attr.field(default=0.0)
    _seedingmethod = attr.field(default="VORONOI")

    _surveyname = attr.field(
        default="BOSS"
    )  # For boss nz is numerical density
    _filegalaxies = attr.field(init=False)
    _filerandoms = attr.field(init=False)
    _filevoids = attr.field(init=False)
    _maskresolution = attr.field(default=128)
    _writevoronoi = attr.field(default=0)

    _numranstop = attr.field(default=50)
    _radincrement = attr.field(default=0.0)
    _randomseed = attr.field(default=1234)

    _redshiftmin = attr.field(init=False)
    _redshiftmax = attr.field(init=False)
    _omegamatter = attr.field(init=False)
    _omegalambda = attr.field(init=False)
    _hubble = attr.field(init=False)

    _writeprofiles = attr.field(default=0)
    _maxprofiledist = attr.field(default=3.0)
    _numprofilebins = attr.field(default=100)
    _pathprofiles = attr.field(init=False)

    _innershell = attr.field(default=0.0)
    _outershell = attr.field(default=1.2)

    def __attrs_post_init__(self):
        """Finish the initialization after the attrs ``__init__``."""
        super().__attrs_post_init__()

        self._filegalaxies = (
            self._full_run_workdir / FILENAMES.tracers_filename
        )
        self._filerandoms = self._full_run_workdir / FILENAMES.randoms_filename
        self._filevoids = self._full_run_workdir / FILENAMES.voids_filename

        # Always define a profiles_path, even if writeprofiles is 0.
        profiles_path = pathlib.Path(self._full_run_workdir) / "profiles"
        profiles_path.mkdir(exist_ok=True)
        self._pathprofiles = profiles_path

    def __del__(self):
        """Clean up resources when object is deleted."""
        return super().__del__()

    def preprocess(self, catalogue, randoms):
        """Save the survey and random catalogues in the Sparkling format.

        Also sets the redshift limits from both catalogues and the
        cosmological parameters from the catalogue cosmology.

        Parameters
        ----------
        catalogue : object
            Survey catalogue with the columns required by ``surveyname``.
        randoms : object
            Random catalogue with the columns required by ``surveyname``.

        Returns
        -------
        tuple
            The validated ``(catalogue, randoms)``.

        Raises
        ------
        ValueError
            If a catalogue lacks the columns required by ``surveyname``.
        """
        catalogue_ = wrapper.check_survey_vars(
            tracers=catalogue, surveyname=self._surveyname
        )

        wrapper.save_survey(
            survey_df=catalogue_.data,
            survey_name=self._surveyname,
            filepath=self._filegalaxies,
        )

        randoms_ = wrapper.check_survey_vars(
            tracers=randoms, surveyname=self._surveyname
        )

        wrapper.save_survey(
            survey_df=randoms_.data,
            survey_name=self._surveyname,
            filepath=self._filerandoms,
        )

        # Manage redshift

        self._redshiftmin = wrapper.fix_redshift_limits(
            cat_redshift=catalogue_.data.redshift.to_numpy(),
            random_redshift=randoms_.data.redshift.to_numpy(),
            fix="min",
        )

        self._redshiftmax = wrapper.fix_redshift_limits(
            cat_redshift=catalogue_.data.redshift.to_numpy(),
            random_redshift=randoms_.data.redshift.to_numpy(),
            fix="max",
        )
        # Manage Cosmological variables
        self._omegamatter = catalogue.cosmo.Om0
        self._omegalambda = catalogue.cosmo.Oml
        self._hubble = 100.0
        return catalogue_, randoms_

    def model_find(self, catalogue=None, randoms=None):
        """Write the parameters file and run ``sparkling_survey``.

        Uses ``mpirun`` when ``mpi_tasks`` is set. A failure of the
        executable is reported but does not raise.

        Returns
        -------
        dict
            The ``catalogue`` and ``randoms`` passed in.
        """
        paramfile = self._full_run_workdir / FILENAMES.params_filename

        wrapper.build_survey_param_file(
            input_values={
                str(key).strip("_"): value
                for key, value in attr.asdict(self, recurse=False).items()
            },
            filepath=paramfile,
        )

        try:
            func = (
                self._env.mpirun
                if self._mpi_tasks is not None
                else self._env.run
            )
            func(
                "sparkling_survey",
                args=[self._full_run_workdir / FILENAMES.params_filename],
                working_dir=self._full_run_workdir,
            )

        except subprocess.CalledProcessError as e:
            print("The following is a SPARKLING error not VoidFinderToolkit\
                    error. VoidFinderToolkit continues.")
            print("Return code:", e.returncode)

            if e.returncode < 0:
                print("Terminated by signal:", -e.returncode)

        return {"catalogue": catalogue, "randoms": randoms}

    def build_voids(self, **kwargs):
        """Read the Sparkling survey void catalogue.

        Returns
        -------
        tracers_in_voids : list
            Empty list (tracer membership is not computed).
        centers : numpy.ndarray
            Cartesian void centres (``X``, ``Y``, ``Z``).
        extra : dict
            ``properties`` (void catalogue) and ``radius``.
        """
        voids_df = wrapper.read_survey_voids(filepath=self._filevoids)

        centers = voids_df[["X", "Y", "Z"]].to_numpy()
        tracers = []
        extra = {"properties": voids_df, "radius": voids_df["Rad"].to_numpy()}

        # Llevar esto a xyz a un box.
        # No olvidarse agregar la cosmologia
        # Examinar interfacear con colosuss.
        return tracers, centers, extra

    def _recover_files(self):
        raise NotImplementedError
