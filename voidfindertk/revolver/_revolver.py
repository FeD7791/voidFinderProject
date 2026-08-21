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

"""Revolver Void Finder implementation."""

# =============================================================================
# IMPORTS
# =============================================================================
import subprocess
import pathlib

import attrs

import numpy as np


from . import _revolver_wrapper as wrapper
from . import _revolver_postprocess as postprocess
from ..core.finders import FileBasedVoidFinderABC
from ..environments import Apptainer
from ..utils import validators
from ..io import read_table
from ..core.catalogue import catalogue

# =============================================================================
# REVOLVER WRAPPER
# =============================================================================


@attrs.define(frozen=True)
class _DefaultContainer:
    APP_PREFIX = "/opt/Revolver"




@attrs.define(frozen=True)
class Filenames:
    params_filename="params.py"
    void_prefix="voids"
    box="box.txt"
    revolver_exe="revolver.py"
    voxel_voids_filename=attrs.field(init=False)

    @property
    def voxel_voids_filename(self):
        #Prefix could be either: voxel / zobov
        return f"voxel-{self.void_prefix}_cat.txt"
    @property
    def voxel_voids_barycenter_filename(self):
        return f"voxel-{self.void_prefix}_baryC_cat.txt"
    
    @property
    def zobov_voids_filename(self):
        #Prefix could be either: voxel / zobov
        return f"zobov-{self.void_prefix}_cat.txt"
    @property
    def zobov_voids_barycenter_filename(self):
        return f"zobov-{self.void_prefix}_baryC_cat.txt"


@attrs.define(repr=False, kw_only=True)
class RevolverVoxelVoidFinder(FileBasedVoidFinderABC):
    """
    Wrapper interface for the Revolver cosmic void finder.

    This class provides a high-level Python interface to the
    `Revolver` void-finding pipeline, exposing configuration
    parameters using an object-oriented API while delegating
    execution and file-based workflow handling to the underlying
    Revolver implementation.

    The wrapper centralizes configuration related to:

    * runtime and execution behaviour
    * cosmological parameters
    * reconstruction settings
    * tracer (galaxy) input handling
    * random catalogue handling
    * voxel-based and ZOBOV void-finding algorithms
    * survey-specific options
    * tessellation and clustering controls

    All distances are assumed to be in units of Mpc/h unless
    otherwise specified.

    Notes
    -----
    Revolver supports two main void-finding approaches:

    * Voxel-based watershed void finder operating on a gridded
      density field.
    * ZOBOV-based watershed finder using Voronoi tessellation.

    Both methods may be enabled simultaneously.

    The class is designed as a file-based workflow wrapper.
    Input files, intermediate products, and output catalogues
    are managed via the filesystem using the parameters defined
    below.

    Parameters
    ----------
    verbose : bool, optional
        Enable verbose logging during execution.
    debug : bool, optional
        Enable additional debug output, especially during
        reconstruction stages.
    nthreads : int, optional
        Number of CPU threads used during execution.

    handle : str, optional
        Identifier string for the run. Used as a prefix for
        generated filenames.
    output_folder : str or pathlib.Path, optional
        Directory where output products will be written.

    omega_m : float, optional
        Matter density parameter :math:`\\Omega_m`. Used for
        redshift-distance conversion and reconstruction,
        assuming a flat Universe.

    do_recon : bool, optional
        Whether to perform density-field reconstruction prior
        to void finding.
    nbins : int, optional
        Number of grid cells per side for reconstruction.
    padding : float, optional
        Padding size (Mpc/h) added to survey data when embedding
        into a cubic box.
    smooth : float, optional
        Gaussian smoothing scale (Mpc/h).
    bias : float, optional
        Linear tracer bias.
    f : float, optional
        Linear growth rate.
    niter : int, optional
        Number of reconstruction iterations.

    tracer_file : str or pathlib.Path
        Path to tracer (galaxy/particle) catalogue.
    tracer_file_type : int, optional
        File format identifier:

        * 1 : FITS
        * 2 : NumPy binary (.npy)
        * 3 : ASCII
    tracer_posn_cols : list[int], optional
        Columns containing 3D coordinates when using array-based
        formats.
    is_box : bool, optional
        If True, input data are assumed to be a periodic cubic
        simulation box. If False, survey geometry is assumed.
    box_length : float, optional
        Box side length in Mpc/h (used when ``is_box=True``).

    z_low_cut, z_high_cut : float, optional
        Redshift cuts applied for survey data.
    weights_model : int, optional
        Survey weighting model selection.

    fkp, cp, noz, systot, veto, comp : bool, optional
        Flags describing weight columns present in array-based
        survey data.

    random_file : str or pathlib.Path, optional
        Path to random catalogue (required for reconstruction
        with survey data).
    random_file_type : int, optional
        Format identifier for random catalogue.
    random_posn_cols : list[int], optional
        Columns specifying random coordinates for array formats.

    run_voxelvoids : bool, optional
        Enable voxel-based watershed void finder.
    run_zobov : bool, optional
        Enable ZOBOV-based watershed void finder.

    z_min, z_max : float, optional
        Redshift limits defining the valid survey volume.

    void_prefix : str, optional
        Prefix used when naming void catalogue outputs.
    min_dens_cut : float, optional
        Minimum density threshold (in units of mean density)
        required for void selection. It sets the maximum allowed minimum
        density inside a void, expressed in units of the mean galaxy density.\
        Keep voids only if: rho_min < min_dens_cut * rho_mean.
        Recomended value is 1.0 to include all samples.
    use_barycentres : bool, optional
        Whether to compute barycentre positions for voids.

    do_tessellation : bool, optional
        Perform Voronoi tessellation (ZOBOV mode).
    guard_nums : int, optional
        Number of guard particles for stabilising survey
        tessellation.
    use_mpi : bool, optional
        Enable MPI parallelism for tessellation.
    zobov_box_div : int, optional
        Partition factor for tessellation domain decomposition.
    zobov_buffer : float, optional
        Overlap fraction between tessellation sub-boxes.

    mask_file : str, optional
        Healpix mask file used for survey geometry.
    use_z_wts : bool, optional
        Apply redshift-dependent weights.
    use_syst_wts : bool, optional
        Apply systematic weights.
    use_completeness_wts : bool, optional
        Apply completeness corrections.
    mock_file : str, optional
        Precomputed buffer mock file.
    mock_dens_ratio : float, optional
        Density ratio used when generating buffer mocks.

    void_min_num : int, optional
        Minimum number of tracer members required for a void.
    cluster_min_num : int, optional
        Minimum member requirement for superclusters.

    Attributes
    ----------
    Configuration attributes are stored internally using
    attrs-based fields. Public attributes mirror Revolver
    configuration parameters and may be modified prior to
    execution.

    See Also
    --------
    FileBasedVoidFinderABC :
        Base class defining the file-based void finder interface.

    References
    ----------
    Revolver void finder:
    https://github.com/seshnadathur/Revolver

    Notes for Developers
    --------------------
    This class acts primarily as a structured configuration
    container and execution wrapper. Internal attributes
    (prefixed with `_`) represent validated configuration
    state used during pipeline execution.
    """

    # ======= runtime options ======== #
    _verbose = attrs.field(default=False)
    _debug = attrs.field(default=False)
    _nthreads = attrs.field(default=4)

    # ========= file handling options ========= #
    _handle = attrs.field(default='default')
    _output_folder = attrs.field(init=False) # CONFLICT - handled

    # ========== cosmology ============ #
    _omega_m = attrs.field(default=0.31) # FOR RECONSTRUCTION ONLY

    # ======= reconstruction options ========== #
    _do_recon =attrs.field(default=False) # False = ignore all below
    _nbins =attrs.field(default=512)
    _padding =attrs.field(default=200)
    _smooth =attrs.field(default=10)
    _bias =attrs.field(default=2)
    _f =attrs.field(default=0)
    _niter =attrs.field(default=3)

    # ======= input galaxy/tracer data options =========== #
    # MANAGE ALL VALUES IN MPC/H
    _tracer_file = attrs.field(init=False)# CONFLICT - handled
    _tracer_file_type = attrs.field(default=3) # 3 ASCII
    _tracer_posn_cols =attrs.field(default=[0, 1, 2])
    _is_box =attrs.field(default=True) # Dealing with Box data
    _box_length =attrs.field(init=False, default=None) # CONFLICT - handled
    # All ignored for is_box==True.
    _z_low_cut =attrs.field(default=0.4)
    _z_high_cut =attrs.field(default=0.73)
    _weights_model =attrs.field(default=1)
    _fkp =attrs.field( default=False)
    _cp =attrs.field( default=False)
    _noz =attrs.field( default=False)
    _systot =attrs.field( default=False)
    _veto =attrs.field( default=False)
    _comp =attrs.field( default=False)

    # ====== input randoms options ======= #
    # Used on voxel with reconstruction otherwise ignore.
    _random_file = attrs.field(default='')
    _random_file_type = attrs.field(default=1)
    _random_posn_cols = attrs.field(default=[0,1,2])

    # ========== void-finding choices ============= #
    # voxel and zobov can be run at the same time
    _run_voxelvoids = attrs.field(default=True)
    _run_zobov = attrs.field(default=False)

    # Ignore if not working with survey data.
    _z_min = attrs.field(default= 0.43)
    _z_max = attrs.field(default= 0.70)


    _void_prefix = attrs.field(init=False) # CONFLICT - handled
    _min_dens_cut = attrs.field(default=1.0) # Important to filter voids below some density value in units of mean density.
    _max_dens_cut = attrs.field(default=1.0)
    _use_barycentres = attrs.field(default= True) # Wether to use or not barycenters as centers.

    # ========== ZOBOV-specific options ============ #
    _do_tessellation = attrs.field(default= True)
    _guard_nums = attrs.field(default= 30)
    _use_mpi = attrs.field(default= False)
    _zobov_box_div = attrs.field(default= 2)
    _zobov_buffer = attrs.field(default= 0.08)
    _mask_file = attrs.field(default= '')
    _use_z_wts = attrs.field(default= True)
    _use_syst_wts = attrs.field(default= True)
    _use_completeness_wts = attrs.field(default= True)
    _mock_file = attrs.field(default= '')
    _mock_dens_ratio = attrs.field(default= 10.)
    _void_min_num = attrs.field(default= 5)
    _cluster_min_num = attrs.field(default= 5)

    _find_clusters = attrs.field(default=False)
    _cluster_prefix = attrs.field(default='Clusters')

    # Void Finder Toolkit FileBasedVoids options:
    _env = attrs.field(default=None, alias="environment")
    _python_env_dir = attrs.field(default=None)

    @property
    def verbose(self):
        return self._verbose
    @property
    def debug(self):
        return self._debug
    @property
    def nthreads(self):
        return self._nthreads
    @property
    def handle(self):
        return self._handle
    @property
    def output_folder(self):
        return self._output_folder
    @property
    def omega_m(self):
        return self._omega_m
    @property
    def do_recon(self):
        return self._do_recon
    @property
    def nbins(self):
        return self._nbins
    @property
    def padding(self):
        return self._padding
    @property
    def smooth(self):
        return self._smooth
    @property
    def bias(self):
        return self._bias
    @property
    def f(self):
        return self._f
    @property
    def niter(self):
        return self._niter
    @property
    def tracer_file(self):
        return self._tracer_file
    @property
    def tracer_file_type(self):
        return self._tracer_file_type
    @property
    def tracer_posn_cols(self):
        return self._tracer_posn_cols
    @property
    def is_box(self):
        return self._is_box
    @property
    def box_length(self):
        return self._box_length
    @property
    def z_low_cut(self):
        return self._z_low_cut
    @property
    def z_high_cut(self):
        return self._z_high_cut
    @property
    def weights_model(self):
        return self._weights_model
    @property
    def fkp(self):
        return self._fkp
    @property
    def cp(self):
        return self._cp
    @property
    def noz(self):
        return self._noz
    @property
    def systot(self):
        return self._systot
    @property
    def veto(self):
        return self._veto
    @property
    def comp(self):
        return self._comp
    @property
    def random_file(self):
        return self._random_file
    @property
    def random_file_type(self):
        return self._random_file_type
    @property
    def random_posn_cols(self):
        return self._random_posn_cols
    @property
    def run_voxelvoids(self):
        return self._run_voxelvoids
    @property
    def run_zobov(self):
        return self._run_zobov
    @property
    def z_min(self):
        return self._z_min
    @property
    def z_max(self):
        return self._z_max
    @property
    def void_prefix(self):
        return self._void_prefix
    @property
    def min_dens_cut(self):
        return self._min_dens_cut
    @property
    def use_barycentres(self):
        return self._use_barycentres
    @property
    def do_tessellation(self):
        return self._do_tessellation
    @property
    def guard_nums(self):
        return self._guard_nums
    @property
    def use_mpi(self):
        return self._use_mpi
    @property
    def zobov_box_div(self):
        return self._zobov_box_div
    @property
    def zobov_buffer(self):
        return self._zobov_buffer
    @property
    def mask_file(self):
        return self._mask_file
    @property
    def use_z_wts(self):
        return self._use_z_wts
    @property
    def use_syst_wts(self):
        return self._use_syst_wts
    @property
    def use_completeness_wts(self):
        return self._use_completeness_wts
    @property
    def mock_file(self):
        return self._mock_file
    @property
    def mock_dens_ratio(self):
        return self._mock_dens_ratio
    @property
    def void_min_num(self):
        return self._void_min_num
    @property
    def cluster_min_num(self):
        return self._cluster_min_num
    @property
    def env(self):
        return self._env
    @property
    def max_dens_cut(self):
        return self._max_dens_cut
    @property
    def find_clusters(self):
        return self._find_clusters
    @property
    def cluster_prefix(self):
        return self._cluster_prefix
    
    # TODO: SEND THIS TO HOST
    @property
    def python_env_dir(self):
        return self._python_env_dir

    def __attrs_post_init__(self):
        """Post init Method."""
        if self._env is None:
            # self._env = Apptainer.vft_current_release(
            #     app_prefix=_DefaultContainer.APP_PREFIX,
            # )
            self._env = Apptainer(
                container_path="/u/jobus/.cache/voidfindertk/revolver.sif",
                app_prefix=_DefaultContainer.APP_PREFIX
            )

        else:
            validators.environment_validator(self._env)

        # Use postinit of abc to set workdir
        super().__attrs_post_init__()

        self._void_prefix = Filenames.void_prefix
        self._output_folder = self._full_run_workdir
        self._tracer_file = self._full_run_workdir / Filenames.box

    def __del__(self):
        return super().__del__()

    def preprocess(self, box):
        np.savetxt(self._tracer_file, box.xyz_)
        self._box_length = float(box.size)

        return box
    
    def model_find(self, box):
        wrapper.write_revolver_config(
            cfg=self, filename=self._full_run_workdir / Filenames.params_filename
        )
        # About Symbolic links:
        # Revolver asumes it is being run from the revolver dir
        # At some point we will be required this directories to bie in
        # self._full_run_workdir, because they are not, we create a link instead
        # to the revolver dir.

        if self._env.__class__.__name__=="Host":

            setup_revolver_links(
                workdir=self._full_run_workdir,
                revolver_dir=self._env._base
                )



        self._env.python(
            python_env_dir=self._python_env_dir, exe="revolver.py",
            args=[
                "--par", self._full_run_workdir / str(Filenames.params_filename)
            ],
            working_dir=self._full_run_workdir
        )

        return {"box":box}
    

    def _recover_files(self, box=None):
        if box is not None:
            validators.isinstance_of(value=box, obj=catalogue.Box, name=box)
        else:
            box = read_table(
                self._full_run_workdir / Filenames.box, sep=r"\s+",
                usecols=[0,1,2], names=['x','y','z']
                )

        properties = postprocess.get_revolver_properties(
            properties_filepath=self._full_run_workdir / Filenames().voxel_voids_filename
        )
        properties_barycenters = postprocess.get_revolver_properties(
            properties_filepath=(
                self._full_run_workdir / "barycentres" / Filenames().voxel_voids_barycenter_filename
                )
        )
        radius = properties["radius"].to_numpy()
        centers = properties[["x","y","z"]].to_numpy()
        barycentres = properties_barycenters[["x","y","z"]].to_numpy()



        extra = {
            "radius":radius,
            "properties":properties,
            "properties_barc":properties_barycenters,
            "barycentres":barycentres
        }
        return centers, extra, box



    def build_voids(self, model_find_parameters):

        centers, extra, _ = self._recover_files(
            box=model_find_parameters["box"]
            )

        return None, centers, extra


@attrs.define
class RevolverZobovVoidFinder(RevolverVoxelVoidFinder):
    _run_voxelvoids = attrs.field(default=False)
    _run_zobov = attrs.field(default=True)


    def _recover_files(self, box=None):

        if box is not None:
            validators.isinstance_of(value=box, obj=catalogue.Box, name=box)
        else:
            box = read_table(
                self._full_run_workdir / Filenames.box, sep=r"\s+",
                usecols=[0,1,2], names=['x','y','z']
                )
        properties = postprocess.get_revolver_properties(
            properties_filepath=self._full_run_workdir / Filenames().zobov_voids_filename
        )
        properties_barycenters = postprocess.get_revolver_properties(
            properties_filepath=(
                self._full_run_workdir / "barycentres" / Filenames().zobov_voids_barycenter_filename
                )
        )
        radius = properties["radius"].to_numpy()
        centers = properties[["x","y","z"]].to_numpy()
        barycentres = properties_barycenters[["x","y","z"]].to_numpy()


        extra = {
            # "density":density,
            "radius":radius,
            "properties":properties,
            "barycentres":barycentres
        }
        return centers, extra, box
    





def setup_revolver_links(workdir, revolver_dir):
    """
    Create the symlinks required by Revolver.

    Parameters
    ----------
    workdir : pathlike
        Host-side working directory used by Revolver.
    revolver_dir : str
        Path of Revolver inside the Apptainer container,
        e.g. '/opt/Revolver'.
    """
    workdir = pathlib.Path(workdir)
    revolver_dir = pathlib.PurePosixPath(revolver_dir)

    workdir.mkdir(parents=True, exist_ok=True)

    links = {
        workdir / "bin": revolver_dir / "bin",
        workdir / "parameters": revolver_dir / "parameters",
    }

    for link, target in links.items():

        # Nothing to do: correct symlink already exists
        if link.is_symlink():
            if link.readlink() == target:
                continue

            # Wrong symlink: remove it
            link.unlink()

        # Existing real file/directory: don't overwrite it
        elif link.exists():
            raise FileExistsError(
                f"{link} already exists and is not a symlink"
            )

        # Create the symlink
        link.symlink_to(target)

    return links