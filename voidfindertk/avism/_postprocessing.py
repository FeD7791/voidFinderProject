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

"""AVISM output readers.

Adapted from ``tools/read_voids.py`` of AVISM (Monllor-Berbegal et al.).

``output_files/voidsXXXXX`` (text)::

    N_lev lev_min lev_max NX0 NY0 NZ0 L
      lev N_cubes N_voids N_parents FF <rho>                (per level)
        ID X Y Z XG YG ZG Vol R rho ellip IP ID_parent R_parent Mass

``output_files/mapXXXXX`` (stream binary, Fortran order), per level::

    int32 MARCA[NX,NY,NZ]  float32 DELTA[...]  float32 DIVERGENCE[...]

with ``NX = NX0 * 2**i`` for the i-th level written.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pandas as pd

# =============================================================================
# CONSTANTS
# =============================================================================

#: Columns of each void line of ``voidsXXXXX``.
VOID_COLUMNS = (
    "id", "x", "y", "z", "xg", "yg", "zg", "volume", "radius",
    "mean_density", "ellipticity", "inverse_porosity", "id_parent",
    "radius_parent", "mass",
)

_INT_COLUMNS = ("id", "id_parent")

#: Fields of ``mapXXXXX`` in file order.
MAP_FIELDS = ("marca", "delta", "divergence")


# =============================================================================
# CATALOGUE
# =============================================================================


def read_voids_catalogue(path):
    """Read ``voidsXXXXX``.

    Parameters
    ----------
    path : path-like
        Path to the catalogue file.

    Returns
    -------
    details : dict
        ``nlev, levmin, levmax, nx, ny, nz, lado0``.
    levels : pandas.DataFrame
        One row per level: ``level, ncubes, nvoids, nparents,
        filling_fraction, mean_density``.
    voids : pandas.DataFrame
        One row per void (all levels) with :data:`VOID_COLUMNS` plus
        ``level``. Coordinates are in AVISM convention, ``(-L/2, L/2)``.
    """
    with open(path, "r") as f:
        header = f.readline().split()
        details = {
            "nlev": int(header[0]),
            "levmin": int(header[1]),
            "levmax": int(header[2]),
            "nx": int(header[3]),
            "ny": int(header[4]),
            "nz": int(header[5]),
            "lado0": float(header[6]),
        }

        level_rows, void_rows = [], []
        for _ in range(details["nlev"]):
            lev, ncubes, nvoids, nparents, ff, meandens = f.readline().split()
            level_rows.append(
                {
                    "level": int(lev),
                    "ncubes": int(ncubes),
                    "nvoids": int(nvoids),
                    "nparents": int(nparents),
                    "filling_fraction": float(ff),
                    "mean_density": float(meandens),
                }
            )
            for _ in range(int(nvoids)):
                tokens = f.readline().split()
                row = {
                    name: (int(tok) if name in _INT_COLUMNS else float(tok))
                    for name, tok in zip(VOID_COLUMNS, tokens)
                }
                row["level"] = int(lev)
                void_rows.append(row)

    levels = pd.DataFrame(
        level_rows,
        columns=["level", "ncubes", "nvoids", "nparents",
                 "filling_fraction", "mean_density"],
    )
    voids = pd.DataFrame(void_rows, columns=[*VOID_COLUMNS, "level"])
    return details, levels, voids


# =============================================================================
# MAP
# =============================================================================


def level_shape(details, ilev):
    """Grid shape of the ``ilev``-th level written (0 = levmin)."""
    factor = 2**ilev
    return (
        details["nx"] * factor,
        details["ny"] * factor,
        details["nz"] * factor,
    )


def read_map(path, details, fields=("marca",)):
    """Read ``mapXXXXX``.

    Parameters
    ----------
    path : path-like
        Path to the map file.
    details : dict
        First output of :func:`read_voids_catalogue`.
    fields : iterable of str, default ("marca",)
        Any of :data:`MAP_FIELDS`.

    Returns
    -------
    dict
        ``{field: [array per level]}``, arrays of shape ``(NX, NY, NZ)``
        indexed ``[i, j, k]`` along ``x, y, z``.
    """
    fields = tuple(fields)
    unknown = set(fields) - set(MAP_FIELDS)
    if unknown:
        raise ValueError(f"Unknown map fields {sorted(unknown)}")

    out = {name: [] for name in fields}
    dtypes = {"marca": np.int32, "delta": np.float32,
              "divergence": np.float32}
    with open(path, "rb") as f:
        for ilev in range(details["nlev"]):
            shape = level_shape(details, ilev)
            size = int(np.prod(shape))
            for name in MAP_FIELDS:
                if name in fields:
                    data = np.fromfile(f, dtype=dtypes[name], count=size)
                    if data.size != size:
                        raise ValueError(
                            f"{path}: truncated map, field {name!r} of "
                            f"level {ilev}"
                        )
                    out[name].append(data.reshape(shape, order="F"))
                else:
                    f.seek(size * 4, 1)
    return out


# =============================================================================
# TRACERS IN VOIDS
# =============================================================================


def tracers_cells(xyz, shape, lado0):
    """Cell ``(i, j, k)`` of each tracer.

    Parameters
    ----------
    xyz : array_like, shape (n, 3)
        Positions in AVISM convention, ``(-L/2, L/2)``.
    shape : tuple of int
        Grid shape.
    lado0 : float
        Box side.
    """
    xyz = np.asarray(xyz, dtype=np.float64)
    shape = np.asarray(shape)
    idx = np.floor((xyz + lado0 / 2.0) / lado0 * shape).astype(np.int64)
    return np.clip(idx, 0, shape - 1)


def tracers_in_voids_from_marca(xyz, marca, void_ids, lado0):
    """Tracers inside each void using the MARCA field.

    Every tracer is assigned to the void that owns its cell.

    Parameters
    ----------
    xyz : array_like, shape (n, 3)
        Tracer positions in AVISM convention, ``(-L/2, L/2)``.
    marca : numpy.ndarray, shape (NX, NY, NZ)
        Void ID of every cell (0 = no void) at the level of ``void_ids``.
    void_ids : array_like of int
        Void IDs, in the order of the output.
    lado0 : float
        Box side.

    Returns
    -------
    tuple of numpy.ndarray
        Indices of the tracers inside each void, aligned with ``void_ids``.
    """
    cells = tracers_cells(xyz, marca.shape, lado0)
    owner = marca[cells[:, 0], cells[:, 1], cells[:, 2]]

    order = np.argsort(owner, kind="stable")
    sorted_owner = owner[order]
    void_ids = np.asarray(void_ids, dtype=owner.dtype)
    start = np.searchsorted(sorted_owner, void_ids, side="left")
    end = np.searchsorted(sorted_owner, void_ids, side="right")
    return tuple(order[s:e] for s, e in zip(start, end))
