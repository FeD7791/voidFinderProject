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

"""AVISM Void Finder interface.

AVISM: Algorithm for Void Identification in coSMology
(Monllor-Berbegal et al. 2025, https://github.com/FeD7791/VFTK-AVISM).
"""

# =============================================================================
# IMPORTS
# =============================================================================

import os

import attrs

from . import _postprocessing as postprocess
from . import _wrapper as wrapper
from ..core.finders import FileBasedVoidFinderABC
from ..utils import validators

# =============================================================================
# CONSTANTS
# =============================================================================


@attrs.define(frozen=True)
class FILENAMES:
    """Paths AVISM uses, relative to the run working directory."""

    config_dir = "config"
    config_filename = "voids.dat"
    input_dir = "input_data"
    output_dir = "output_files"


#: AVISM fixes periodicity at compile time (``make PERIODIC=0/1``) and
#: aborts if FLAG_PERIOD in voids.dat does not match the binary, so the
#: executable is selected with ``flag_period``. The AVISM Apptainer image
#: provides both binaries.
EXECUTABLES = {0: "avism_nonperiodic.x", 1: "avism_periodic.x"}

#: Single iteration processed: files are written as XXXXX = 00001.
_ITERATION = 1


# =============================================================================
# AVISM
# =============================================================================


@attrs.define(kw_only=True)
class AVISM(FileBasedVoidFinderABC):
    """AVISM box void finder.

    Parameters of ``config/voids.dat`` are attributes of this class; those
    that depend on the data (box size, cosmology, velocities, number of
    tracers) are taken from the Box in :meth:`preprocess`.

    Parameters
    ----------
    ncx, ncy, ncz : int, default 128
        Cells of the coarser grid (level ``levmin``).
    levmin, levmax : int, default 0
        Grid levels. With ``levmax > levmin`` voids-in-voids are searched,
        doubling the resolution per level.
    flag_period : {0, 1}, default 1
        Periodic boundary conditions. Also selects the executable
        (see :data:`EXECUTABLES`).
    zeta : float, default 0.0
        Redshift of the tracers. Written in the header of the particles
        file, not in voids.dat.
    h, omega_m : float, optional
        Cosmology. Default: taken from ``box.cosmo``.
    nvoid_max : int, default 30_000_000
        Maximum number of voids (array dimensioning).
    dens_thre : float, default -0.6
        Density contrast threshold for centres (delta_1).
    dens_thre2 : float, default 10.0
        Density contrast threshold for edges (delta_2).
    grad_thre : float, default 0.25
        Density gradient threshold.
    div_thre : float, default 0.0
        Velocity divergence threshold.
    rmin, rmin_sub : float, default 1.0
        Minimum radius [Mpc] of voids and of voids to look for subvoids.
    flag_vel_interp, flag_dens_interp : {0, 1}, default 1
        Interpolation of velocity / density fields (0: TSC, 1: SPH).
    kneighbours : int, default 256
        Nearest neighbours for the SPH interpolation.
    partired : int, optional
        Maximum number of particles (array dimensioning). Default: number
        of tracers. AVISM allocates arrays of this size, so a huge value
        wastes memory.
    flag_write_cubes : {0, 1}, default 0
        Write ``output_files/cubes00001``.
    omp_cores : int, default 4
        OpenMP threads (``OMP_NUM_THREADS``).
    omp_stacksize : str, default "4000m"
        ``OMP_STACKSIZE``.
    executable : str, optional
        Executable name. Default chosen from ``flag_period``.
    environment, workdir, run_work_dir, workdir_clean
        See :class:`FileBasedVoidFinderABC`.
    """

    # -------------------------------------------------------------------------
    # General parameters
    # -------------------------------------------------------------------------

    # Single iteration: always 1,1,1 (bin_file_part00001)
    _first: int = attrs.field(init=False, default=_ITERATION)
    _last: int = attrs.field(init=False, default=_ITERATION)
    _every: int = attrs.field(init=False, default=1)

    _ncx: int = attrs.field(default=128)
    _ncy: int = attrs.field(default=128)
    _ncz: int = attrs.field(default=128)

    _levmin: int = attrs.field(default=0)
    _levmax: int = attrs.field(default=0)

    # Periodic boundary conditions (0: no, 1: yes). See EXECUTABLES.
    _flag_period: int = attrs.field(
        default=1, validator=attrs.validators.in_([0, 1])
    )

    # Redshift of the tracers (ZETA). Not in voids.dat: it is written in the
    # header record of input_data/bin_file_part00001 (int64 N, float32 ZETA).
    _zeta: float = attrs.field(default=0.0)

    # Cosmology: None -> from box.cosmo
    _h: float | None = attrs.field(default=None)
    _omega_m: float | None = attrs.field(default=None)

    # -------------------------------------------------------------------------
    # Void finder parameters
    # -------------------------------------------------------------------------

    _nvoid_max: int = attrs.field(default=30_000_000)

    _dens_thre: float = attrs.field(default=-0.6)
    _dens_thre2: float = attrs.field(default=10.0)
    _grad_thre: float = attrs.field(default=0.25)
    _div_thre: float = attrs.field(default=0.0)

    _rmin: float = attrs.field(default=1.0)
    _rmin_sub: float = attrs.field(default=1.0)

    # -------------------------------------------------------------------------
    # Particle handling
    # -------------------------------------------------------------------------

    _flag_vel_interp: int = attrs.field(
        default=1, validator=attrs.validators.in_([0, 1])
    )
    _flag_dens_interp: int = attrs.field(
        default=1, validator=attrs.validators.in_([0, 1])
    )
    _kneighbours: int = attrs.field(default=256)
    # None -> len(box)
    _partired: int | None = attrs.field(default=None)

    # -------------------------------------------------------------------------
    # Output
    # -------------------------------------------------------------------------

    _flag_write_cubes: int = attrs.field(
        default=0, validator=attrs.validators.in_([0, 1])
    )

    # -------------------------------------------------------------------------
    # Runtime
    # -------------------------------------------------------------------------

    _omp_cores: int = attrs.field(default=4)
    _omp_stacksize: str = attrs.field(default="4000m")
    _executable: str | None = attrs.field(default=None)

    # -------------------------------------------------------------------------
    # Inferred from Box in preprocess - not set by user
    # -------------------------------------------------------------------------

    # box.size [Mpc]
    _lado0: float = attrs.field(init=False, default=None)
    # lower corner of the box (positions are moved to (-L/2, L/2))
    _origin: float = attrs.field(init=False, default=0.0)
    # 1 if the box has velocities, 0 otherwise (AVISM uses linear theory)
    _flag_vel_available: int = attrs.field(init=False, default=None)
    # Always 1 (BinPart mode)
    _flag_data: int = attrs.field(init=False, default=1)
    # Always 0 (Box mode)
    _flag_survey: int = attrs.field(init=False, default=0)

    # -------------------------------------------------------------------------
    # Properties
    # -------------------------------------------------------------------------

    @property
    def first(self) -> int:
        """Return the ``first`` attribute."""
        return self._first

    @property
    def last(self) -> int:
        """Return the ``last`` attribute."""
        return self._last

    @property
    def every(self) -> int:
        """Return the ``every`` attribute."""
        return self._every

    @property
    def ncx(self) -> int:
        """Return the ``ncx`` attribute."""
        return self._ncx

    @property
    def ncy(self) -> int:
        """Return the ``ncy`` attribute."""
        return self._ncy

    @property
    def ncz(self) -> int:
        """Return the ``ncz`` attribute."""
        return self._ncz

    @property
    def levmin(self) -> int:
        """Return the ``levmin`` attribute."""
        return self._levmin

    @property
    def levmax(self) -> int:
        """Return the ``levmax`` attribute."""
        return self._levmax

    @property
    def flag_period(self) -> int:
        """Return the ``flag_period`` attribute."""
        return self._flag_period

    @property
    def zeta(self) -> float:
        """Return the ``zeta`` attribute."""
        return self._zeta

    @property
    def h(self) -> float:
        """Return the ``h`` attribute."""
        return self._h

    @property
    def omega_m(self) -> float:
        """Return the ``omega_m`` attribute."""
        return self._omega_m

    @property
    def nvoid_max(self) -> int:
        """Return the ``nvoid_max`` attribute."""
        return self._nvoid_max

    @property
    def dens_thre(self) -> float:
        """Return the ``dens_thre`` attribute."""
        return self._dens_thre

    @property
    def dens_thre2(self) -> float:
        """Return the ``dens_thre2`` attribute."""
        return self._dens_thre2

    @property
    def grad_thre(self) -> float:
        """Return the ``grad_thre`` attribute."""
        return self._grad_thre

    @property
    def div_thre(self) -> float:
        """Return the ``div_thre`` attribute."""
        return self._div_thre

    @property
    def rmin(self) -> float:
        """Return the ``rmin`` attribute."""
        return self._rmin

    @property
    def rmin_sub(self) -> float:
        """Return the ``rmin_sub`` attribute."""
        return self._rmin_sub

    @property
    def flag_vel_interp(self) -> int:
        """Return the ``flag_vel_interp`` attribute."""
        return self._flag_vel_interp

    @property
    def flag_dens_interp(self) -> int:
        """Return the ``flag_dens_interp`` attribute."""
        return self._flag_dens_interp

    @property
    def kneighbours(self) -> int:
        """Return the ``kneighbours`` attribute."""
        return self._kneighbours

    @property
    def partired(self) -> int:
        """Return the ``partired`` attribute."""
        return self._partired

    @property
    def flag_write_cubes(self) -> int:
        """Return the ``flag_write_cubes`` attribute."""
        return self._flag_write_cubes

    @property
    def omp_cores(self) -> int:
        """Return the ``omp_cores`` attribute."""
        return self._omp_cores

    @property
    def omp_stacksize(self) -> str:
        """Return the ``omp_stacksize`` attribute."""
        return self._omp_stacksize

    @property
    def executable(self) -> str:
        """Executable to run: user given or selected by ``flag_period``."""
        if self._executable is not None:
            return self._executable
        return EXECUTABLES[self._flag_period]

    @property
    def lado0(self) -> float:
        """Return the ``lado0`` attribute."""
        return self._lado0

    @property
    def flag_vel_available(self) -> int:
        """Return the ``flag_vel_available`` attribute."""
        return self._flag_vel_available

    @property
    def flag_data(self) -> int:
        """Return the ``flag_data`` attribute."""
        return self._flag_data

    @property
    def flag_survey(self) -> int:
        """Return the ``flag_survey`` attribute."""
        return self._flag_survey

    # Paths -------------------------------------------------------------------

    @property
    def config_path(self):
        """``<run_workdir>/config/voids.dat``."""
        return (
            self._full_run_workdir
            / FILENAMES.config_dir
            / FILENAMES.config_filename
        )

    @property
    def particles_path(self):
        """``<run_workdir>/input_data/bin_file_part00001``."""
        return (
            self._full_run_workdir
            / FILENAMES.input_dir
            / wrapper.particles_filename(_ITERATION)
        )

    @property
    def output_path(self):
        """``<run_workdir>/output_files``."""
        return self._full_run_workdir / FILENAMES.output_dir

    @property
    def voids_path(self):
        """``<run_workdir>/output_files/voids00001``."""
        return self.output_path / f"voids{wrapper.iteration_tag(_ITERATION)}"

    @property
    def map_path(self):
        """``<run_workdir>/output_files/map00001``."""
        return self.output_path / f"map{wrapper.iteration_tag(_ITERATION)}"

    # -------------------------------------------------------------------------
    # Init
    # -------------------------------------------------------------------------

    def __attrs_post_init__(self):
        """Validate the parameters and create the AVISM directories.

        Without ``environment`` the AVISM Apptainer image is used
        (downloaded if needed).
        """
        if self._levmax < self._levmin:
            raise ValueError(
                f"levmax ({self._levmax}) must be >= levmin ({self._levmin})"
            )
        super().__attrs_post_init__()
        validators.environment_validator(self._env)

        for directory in (FILENAMES.config_dir, FILENAMES.input_dir):
            (self._full_run_workdir / directory).mkdir(exist_ok=True)

    def __del__(self):
        """Clean up resources when object is deleted."""
        return super().__del__()

    # -------------------------------------------------------------------------
    # VoidFinder interface
    # -------------------------------------------------------------------------

    def _set_box_params(self, box):
        """Infer the data dependent parameters from the box."""
        self._lado0 = float(box.size)
        self._origin = wrapper.box_origin(box)
        self._flag_vel_available = int(wrapper.has_velocities(box))

        if self._h is None or self._omega_m is None:
            if box.cosmo is None:
                raise ValueError(
                    "AVISM needs h and omega_m: give them to the finder or "
                    "use a Box with cosmo."
                )
            self._h = float(box.cosmo.h) if self._h is None else self._h
            self._omega_m = (
                float(box.cosmo.Om0)
                if self._omega_m is None
                else self._omega_m
            )

        if self._partired is None or self._partired < len(box):
            self._partired = len(box)

    def preprocess(self, box):
        """Take box size, cosmology, velocities and N from the box."""
        self._set_box_params(box)
        return box

    def _config_params(self):
        """Values of ``config/voids.dat``."""
        return {key: getattr(self, key) for key in wrapper.CONFIG_KEYS}

    def model_find(self, procesed_box):
        """Write AVISM inputs and run it.

        Parameters
        ----------
        procesed_box : voidfindertk.Box
            Output of :meth:`preprocess`.

        Returns
        -------
        dict
            ``{"box": procesed_box}``.
        """
        wrapper.build_particles_file(
            procesed_box,
            self.particles_path,
            zeta=self._zeta,
            lado0=self._lado0,
        )
        wrapper.build_config_file(self.config_path, **self._config_params())

        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(self._omp_cores)
        env["OMP_STACKSIZE"] = str(self._omp_stacksize)

        with wrapper.unlimited_stack():
            self._env.run(
                self.executable,
                env=env,
                working_dir=self._full_run_workdir,
            )

        # AVISM ends with STOP on errors, which may return exit code 0
        if not self.voids_path.is_file():
            raise RuntimeError(
                f"AVISM did not write {self.voids_path}. Check its output "
                "(e.g. FLAG_PERIOD not matching the compiled binary, "
                "NPARTT > PARTIRED)."
            )
        return {"box": procesed_box}

    def build_voids(self, model_find_parameters):
        """Read AVISM outputs into the common interface.

        Parameters
        ----------
        model_find_parameters : dict
            ``{"box": box}``.

        Returns
        -------
        tracers_in_voids : tuple of numpy.ndarray
            Indices of the tracers in each void of level ``levmin`` (tracers
            are assigned with the MARCA grid of that level).
        centers : numpy.ndarray, shape (n, 3)
            Void centres (point of maximum divergence), box coordinates.
        extra : dict
            ``radius``, ``volume``, ``properties`` (catalogue of level
            ``levmin``), ``subvoids`` (catalogue of finer levels), ``levels``
            (per level summary) and ``details`` (run header).
        """
        box = model_find_parameters["box"]

        details, levels, voids = postprocess.read_voids_catalogue(
            self.voids_path
        )
        lado0 = details["lado0"]

        # AVISM coordinates (-L/2, L/2) -> box coordinates
        for cols in (["x", "y", "z"], ["xg", "yg", "zg"]):
            voids[cols] = wrapper.from_avism_coordinates(
                voids[cols].to_numpy(), self._origin, lado0
            )

        is_main = voids["level"] == details["levmin"]
        main = voids[is_main].reset_index(drop=True)
        subvoids = voids[~is_main].reset_index(drop=True)

        if len(main):
            marca = postprocess.read_map(
                self.map_path, details, fields=("marca",)
            )["marca"][0]
            xyz = wrapper.to_avism_coordinates(box.xyz_, self._origin, lado0)
            tracers_in_voids = postprocess.tracers_in_voids_from_marca(
                xyz, marca, main["id"].to_numpy(), lado0
            )
        else:
            tracers_in_voids = ()

        centers = main[["x", "y", "z"]].to_numpy()
        extra = {
            "radius": main["radius"].to_numpy(),
            "volume": main["volume"].to_numpy(),
            "properties": main,
            "subvoids": subvoids,
            "levels": levels,
            "details": details,
        }
        return tracers_in_voids, centers, extra

    def _recover_files(self, box=None):
        """Rebuild the voids from the files of a previous run.

        Parameters
        ----------
        box : voidfindertk.Box, optional
            Original box. If not given, the box saved by ``find`` is used.
        """
        if box is None:
            box = self._load_box()
        self._lado0 = float(box.size)
        self._origin = wrapper.box_origin(box)

        tracers_in_voids, centers, extra = self.build_voids(
            model_find_parameters={"box": box}
        )
        return tracers_in_voids, centers, extra, box
