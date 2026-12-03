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

"""AVISM input builders.

AVISM reads everything from paths relative to its working directory::

    <workdir>/config/voids.dat                (configuration, read by line)
    <workdir>/input_data/bin_file_partXXXXX   (particles, Fortran binary)
    <workdir>/output_files/                   (created by AVISM)
"""

# =============================================================================
# IMPORTS
# =============================================================================

import contextlib
import resource

import numpy as np

from scipy.io import FortranFile

# =============================================================================
# CONSTANTS
# =============================================================================

#: Template of ``config/voids.dat``. AVISM reads it line by line with
#: list-directed ``READ(1,*)`` (avism.f90), so the number and order of lines
#: must be kept exactly: every value is preceded by one comment line.
CONFIG_TEMPLATE = """\
*************PARAMETERS FOR AVISM.F90**********
*******************************************************************************
*       General parameters block
*******************************************************************************
files: first, last, every ---------------------------------------------------->
{first},{last},{every}
cells for the coarser grid --------------------------------------------------->
{ncx},{ncy},{ncz}
min and max levels of the hierarchies to be used by voidfind   --------------->
{levmin},{levmax}
Hubble constant (h), omega matter -------------------------------------------->
{h},{omega_m}
box size --------------------------------------------------------------------->
{lado0}
periodic boundary conditions -> 0: no, 1: yes -------------------------------->
{flag_period}
*******************************************************************************
*       Void finder input parameters
*******************************************************************************
maximum number of voids for dimensioning ------------------------------------->
{nvoid_max}
density contrast threshold for centers --------------------------------------->
{dens_thre}
density contrast threshold for the edges ------------------------------------->
{dens_thre2}
density gradient threshold --------------------------------------------------->
{grad_thre}
velocity divergence threshold ------------------------------------------------>
{div_thre}
min void radius (in Mpc) ----------------------------------------------------->
{rmin}
min void radius to look for subvoids (in Mpc) -------------------------------->
{rmin_sub}
*******************************************************************************
*       Type of data to process
*******************************************************************************
type of data -> 0:MASCLET, 1:BinPart, 2:BinGrid, 3:GADGET-like --------------->
{flag_data}
IF MASCLET or Grid data: NX, NY, NZ (INPUT coarse grid size) ----------------->
{ncx},{ncy},{ncz}
IF GADGET-like: files per snapshot, PartType (1:gas, 2:dm), DM mass (Msun) --->
1,2,1.0
GADGET-like reader: 0:IllustrisTNG, 1:FLAMINGO-DMO --------------------------->
0
IF SURVEY -> 0:no, 1:yes ----------------------------------------------------->
{flag_survey}
*******************************************************************************
*       Particle data handling parameters
*******************************************************************************
maximum number of particles to read (DIMENSIONING) --------------------------->
{partired}
particle velocity is available -> 0: no, 1: yes ------------------------------>
{flag_vel_available}
interpolation scheme for particle velocity field (0:TSC, 1:SPH) -------------->
{flag_vel_interp}
interpolation scheme for particle density field (0:TSC, 1:SPH) --------------->
{flag_dens_interp}
Number of nearest neighbours to use to transform into grid ------------------->
{kneighbours}
*******************************************************************************
*       Output management parameters
*******************************************************************************
whether to write cubes that are merged to form voids -> 0: no, 1: yes --->
{flag_write_cubes}
*******************************************************************************
*       MASCLET ONLY (skip if another type of input is used)
*******************************************************************************
NPALEV, NLEVELS, NAMRX, NAMRY, NAMRZ ----------------------------------------->
100000,10,64,64,64
which velocity for divergence -> 0: all, 1: DM, 2: gas ----------------------->
1
which density field to use -> 0: all, 1: DM, 2: gas -------------------------->
1
"""

#: Parameters the template needs.
CONFIG_KEYS = (
    "first",
    "last",
    "every",
    "ncx",
    "ncy",
    "ncz",
    "levmin",
    "levmax",
    "h",
    "omega_m",
    "lado0",
    "flag_period",
    "nvoid_max",
    "dens_thre",
    "dens_thre2",
    "grad_thre",
    "div_thre",
    "rmin",
    "rmin_sub",
    "flag_data",
    "flag_survey",
    "partired",
    "flag_vel_available",
    "flag_vel_interp",
    "flag_dens_interp",
    "kneighbours",
    "flag_write_cubes",
)


# =============================================================================
# FILENAMES
# =============================================================================


def iteration_tag(iteration=1):
    """Return the 5 digits suffix AVISM uses in its file names (00001)."""
    return f"{int(iteration):05d}"


def particles_filename(iteration=1):
    """Name of the particle input file AVISM expects in ``input_data``."""
    return f"bin_file_part{iteration_tag(iteration)}"


# =============================================================================
# CONFIG FILE
# =============================================================================


def build_config_file(path, **params):
    """Write ``config/voids.dat``.

    Parameters
    ----------
    path : path-like
        Output path of the configuration file.
    **params
        Every key of :data:`CONFIG_KEYS`.

    Raises
    ------
    ValueError
        If a parameter is missing or unknown.
    """
    missing = set(CONFIG_KEYS) - set(params)
    unknown = set(params) - set(CONFIG_KEYS)
    if missing or unknown:
        raise ValueError(
            f"AVISM config: missing {sorted(missing)}, unknown "
            f"{sorted(unknown)}"
        )
    # Fortran list-directed read: floats written with repr are safe
    content = CONFIG_TEMPLATE.format(**params)
    with open(path, "w") as f:
        f.write(content)


# =============================================================================
# PARTICLES FILE
# =============================================================================


def box_origin(box):
    """Lower corner of the box.

    A Box with a numeric size lives in ``[0, size)``; with a string size the
    extent is taken from the data, so the origin is ``box.min_``.
    """
    return 0.0 if isinstance(box._size, float) else float(box.min_)


def to_avism_coordinates(xyz, origin, lado0):
    """Move positions from ``[origin, origin + L)`` to ``[-L/2, L/2)``."""
    return np.asarray(xyz, dtype=np.float64) - origin - lado0 / 2.0


def from_avism_coordinates(xyz, origin, lado0):
    """Inverse of :func:`to_avism_coordinates`."""
    return np.asarray(xyz, dtype=np.float64) + origin + lado0 / 2.0


def has_velocities(box):
    """True when the box carries the three velocity components."""
    return all(v is not None for v in (box.vx, box.vy, box.vz))


def build_particles_file(box, path, *, zeta=0.0, lado0=None):
    """Write the AVISM particle input (``FLAG_DATA = 1``, BinPart).

    Fortran unformatted sequential file (records with markers), as written
    by ``scipy.io.FortranFile``::

        rec 1   : int64 N, float32 ZETA
        rec 2-4 : float32 x, y, z         [Mpc], in (-L/2, L/2)
        rec 5-7 : float32 vx, vy, vz      [km/s]  (only with velocities)
        rec 8   : float32 M               [Msun]

    Parameters
    ----------
    box : voidfindertk.Box
        Tracers.
    path : path-like
        Output file (``input_data/bin_file_part00001``).
    zeta : float, default 0.0
        Redshift of the tracers. It is not part of ``voids.dat``: AVISM reads
        it from this header and uses it for the background density, scale
        factor and H(z). Negative values are taken as 0 by AVISM.
    lado0 : float, optional
        Box side. Default ``box.size``.

    Returns
    -------
    bool
        Whether velocities were written (value for FLAG_VEL_AVAILABLE).

    Notes
    -----
    If the box has no masses all tracers get mass 1. In box mode AVISM
    normalizes the density by its mean, so only the ``Mass`` column of the
    catalogue is affected (it is then in units of tracer number).
    """
    lado0 = float(box.size if lado0 is None else lado0)
    xyz = to_avism_coordinates(box.xyz_, box_origin(box), lado0)
    xyz = xyz.astype(np.float32)
    n = len(box)

    mass = (
        np.ones(n, dtype=np.float32)
        if box.mass is None
        else np.asarray(box.arr_.mass, dtype=np.float32)
    )
    with_vel = has_velocities(box)

    with FortranFile(path, "w") as f:
        f.write_record(
            np.array([n], dtype=np.int64), np.array([zeta], dtype=np.float32)
        )
        for col in range(3):
            f.write_record(np.ascontiguousarray(xyz[:, col]))
        if with_vel:
            for v in (box.arr_.vx, box.arr_.vy, box.arr_.vz):
                f.write_record(np.asarray(v, dtype=np.float32))
        f.write_record(mass)

    return with_vel


def _count_records(path):
    """Number of records of a Fortran sequential file (int32 markers)."""
    count = 0
    with open(path, "rb") as f:
        while marker := f.read(4):
            size = int(np.frombuffer(marker, dtype=np.int32)[0])
            f.seek(size + 4, 1)
            count += 1
    return count


def read_particles_file(path, *, with_velocities=None):
    """Read back a file written by :func:`build_particles_file`.

    Parameters
    ----------
    path : path-like
        Particle file.
    with_velocities : bool, optional
        Whether the file has velocity records. Default: inferred from the
        number of records (8 with velocities, 5 without).

    Returns
    -------
    dict
        ``n``, ``zeta``, ``xyz`` (AVISM coordinates), ``v_xyz`` (or None)
        and ``mass``.
    """
    if with_velocities is None:
        with_velocities = _count_records(path) == 8

    with FortranFile(path, "r") as f:
        header = f.read_record(np.dtype([("n", "<i8"), ("zeta", "<f4")]))
        xyz = np.column_stack([f.read_reals(np.float32) for _ in range(3)])
        v_xyz = (
            np.column_stack([f.read_reals(np.float32) for _ in range(3)])
            if with_velocities
            else None
        )
        mass = f.read_reals(np.float32)
    return {
        "n": int(header["n"][0]),
        "zeta": float(header["zeta"][0]),
        "xyz": xyz,
        "v_xyz": v_xyz,
        "mass": mass,
    }


# =============================================================================
# RUNTIME
# =============================================================================


@contextlib.contextmanager
def unlimited_stack():
    """Raise the soft stack limit to the hard one (``ulimit -s``).

    AVISM's ``run.sh`` runs ``ulimit -s unlimited``: big grids overflow the
    default 8 MB stack. Child processes inherit the limits of this process,
    so it is raised only while AVISM runs and restored afterwards.
    """
    soft, hard = resource.getrlimit(resource.RLIMIT_STACK)
    try:
        resource.setrlimit(resource.RLIMIT_STACK, (hard, hard))
    except (ValueError, OSError):  # pragma: no cover - platform dependent
        pass
    try:
        yield
    finally:
        resource.setrlimit(resource.RLIMIT_STACK, (soft, hard))
