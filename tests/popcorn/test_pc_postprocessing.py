#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# IMPORTS
# =============================================================================

import os
import pathlib
import tempfile

import numpy as np

import pandas as pd

from voidfindertk.popcorn import _pc_postprocessing

# =============================================================================
# UTILS
# =============================================================================

# popfile

POPFILE = (
    pathlib.Path(os.path.abspath(__file__)).parent.parent
    / "mock_data"
    / "popcorn"
    / "popfile.dat"
)


# Alvaro POPCORN Reader

NAN = float("nan")

###############################################################################
# READ HEADER
###############################################################################


class Header:
    def __init__(self, *, root_id, vol, dens, nmem, ntrs):
        self.root_id = root_id
        self.vol = vol
        self.dens = dens
        self.nmem = nmem
        self.ntrs = ntrs


def _read_header_legacy(line):
    toks = line.split()

    id = int(toks[0])
    nmem = int(toks[1])
    ntrs = int(toks[3])
    vol = float(toks[2])

    return Header(root_id=id, nmem=nmem, ntrs=ntrs, vol=vol, dens=NAN)


def _read_header_std(line):
    toks = line.split()

    id = int(toks[0])
    nmem = int(toks[1])
    ntrs = int(toks[2])
    vol = float(toks[3])
    dens = float(toks[4])

    return Header(root_id=id, nmem=nmem, ntrs=ntrs, vol=vol, dens=dens)


###############################################################################
# READ MEMBER
###############################################################################


class Member:
    def __init__(self, *, x, y, z, r, acc_vol, acc_dens):
        self.x = x
        self.y = y
        self.z = z
        self.r = r
        self.acc_vol = acc_vol
        self.acc_dens = acc_dens

    def as_tuple(self):
        return self.x, self.y, self.z, self.r, self.acc_vol, self.acc_dens


def _read_mem_legacy(line):
    toks = line.split()

    x = float(toks[0])
    y = float(toks[1])
    z = float(toks[2])
    r = float(toks[3])
    acc_vol = float(toks[4])

    return Member(x=x, y=y, z=z, r=r, acc_vol=acc_vol, acc_dens=NAN)


def _read_mem_std(line):
    toks = line.split()

    x = float(toks[0])
    y = float(toks[1])
    z = float(toks[2])
    r = float(toks[3])
    acc_vol = float(toks[4])
    acc_dens = float(toks[5])

    return Member(x=x, y=y, z=z, r=r, acc_vol=acc_vol, acc_dens=acc_dens)


###############################################################################
# READ POPCORN
###############################################################################


def _read_pop(file, read_header, read_mem):
    line = file.readline()

    if not line:
        return None

    header = read_header(line)

    spheres = []
    for _ in range(header.nmem):
        sph_line = file.readline()
        sph = read_mem(sph_line)
        spheres.append(sph.as_tuple())

    tracers = []
    for _ in range(header.ntrs):
        t_line = file.readline()
        tracer = int(t_line)
        tracers.append(tracer)

    return (header, spheres, tracers)


###############################################################################
# POPCORN FORMAT
###############################################################################


def _get_format(path):
    with open(path) as f:
        line = f.readline()

    toks = line.split()

    match len(toks):
        case 1:
            fmt = "legacy"
            read_header = _read_header_legacy
            read_mem = _read_mem_legacy
        case 5:
            fmt = "std"
            read_header = _read_header_std
            read_mem = _read_mem_std
        case _:
            raise Exception(
                f"Invalid popcorn format with {toks} toks. in first line"
            )

    return fmt, read_header, read_mem


###############################################################################
# PUBLIC INTERFACE
###############################################################################


def read_popcorns(path):
    popcorns = []
    spheres = []
    tracers = []

    fstsphere = 0
    fsttracer = 0

    fmt, read_header, read_mem = _get_format(path)

    with open(path) as f:
        if fmt == "legacy":
            f.readline()

        while True:
            res = _read_pop(f, read_header, read_mem)

            if not res:
                break

            pheader, psphs, pts = res

            root_id = pheader.root_id
            vol = pheader.vol
            dens = pheader.dens

            ns = len(psphs)
            nt = len(pts)

            pop = (root_id, vol, dens, ns, fstsphere, nt, fsttracer)

            fstsphere += ns
            fsttracer += nt

            popcorns.append(pop)
            spheres.extend(psphs)
            tracers.extend(pts)

    return popcorns, spheres, tracers


# Interface


def alvaro_popreader_to_dataframe(filename):
    popcorns, spheres, tracers = read_popcorns(path=filename)
    popcorn_labels = [
        "root_id",
        "vol",
        "dens",
        "nspheres",
        "sphere0",
        "ntracers",
        "tracer0",
    ]
    spheres_labels = ["x", "y", "z", "r", "acc_vol", "acc_dens"]

    spheres_df = pd.DataFrame(dict(zip(spheres_labels, np.array(spheres).T)))
    popcorns_dataframe = pd.DataFrame(
        dict(zip(popcorn_labels, np.array(popcorns).T))
    )
    return spheres_df, popcorns_dataframe, tracers


# =============================================================================
# TESTS
# =============================================================================


def test_get_properties_alvaro_comparison():
    spheres, voids, tracers = alvaro_popreader_to_dataframe(filename=POPFILE)
    vds, sph = _pc_postprocessing.get_properties(filename=POPFILE)

    # Voids
    assert np.array_equal(vds.id.to_numpy(), voids.root_id.to_numpy(dtype=int))
    assert np.allclose(
        vds.volume.to_numpy(dtype=float), voids.vol.to_numpy(dtype=float)
    )
    assert np.allclose(
        vds.delta.to_numpy(dtype=float), voids.dens.to_numpy(dtype=float)
    )
    assert np.array_equal(
        vds.n_part.to_numpy(), voids.ntracers.to_numpy(dtype=int)
    )
    assert np.array_equal(
        vds.n_mem.to_numpy(), voids.nspheres.to_numpy(dtype=int)
    )
    assert np.array_equal(np.concatenate(vds.tracers.to_list()), tracers)

    # Spheres
    assert np.allclose(
        sph[["x", "y", "z", "radius"]].to_numpy(dtype=float),
        spheres[["x", "y", "z", "r"]].to_numpy(dtype=float),
    )
    assert np.allclose(
        sph.volume.to_numpy(dtype=float), spheres.acc_vol.to_numpy(dtype=float)
    )
    assert np.allclose(
        sph.delta.to_numpy(dtype=float), spheres.acc_dens.to_numpy(dtype=float)
    )

    # Test centers range (mock box of size 100)
    centers = sph[["x", "y", "z"]].to_numpy(dtype=float)
    assert centers.min() >= 0
    assert centers.max() <= 100


def test_get_properties():
    data = """10 1 2 5.0e+02 -8.0e-01
    1.0e+01 2.0e+01 3.0e+01 4.9e+00 5.0e+02 -8.0e-01
    7
    8
    3 2 3 9.0e+02 -7.5e-01
    5.0e+01 5.0e+01 5.0e+01 5.5e+00 7.0e+02 -7.8e-01
    5.5e+01 5.0e+01 5.0e+01 4.0e+00 9.0e+02 -7.5e-01
    1
    2
    0
    """
    with tempfile.TemporaryDirectory() as tempdir:
        filename = pathlib.Path(tempdir) / "popfile.dat"
        filename.write_text(data)
        voids, spheres = _pc_postprocessing.get_properties(filename=filename)

    assert voids.id.to_list() == [10, 3]
    assert voids.n_mem.to_list() == [1, 2]
    assert voids.n_part.to_list() == [2, 3]
    assert np.allclose(voids.volume, [500.0, 900.0])
    assert np.allclose(voids.delta, [-0.8, -0.75])
    assert voids.tracers[0].tolist() == [7, 8]
    assert voids.tracers[1].tolist() == [1, 2, 0]

    assert spheres.id.to_list() == [10, 3, 3]
    assert spheres.level.to_list() == [0, 0, 1]
    assert np.allclose(spheres.radius, [4.9, 5.5, 4.0])
    assert np.allclose(spheres.volume, [500.0, 700.0, 900.0])
    assert np.allclose(spheres[["x", "y", "z"]].iloc[2], [55.0, 50.0, 50.0])


def test_build_popcorn_spheres_file_from_voids_single(tmp_path):
    """The spheres file takes the radius from ``properties_.radius``."""
    from voidfindertk.core.catalogue import Box
    from voidfindertk.core.voids.periodic import VoidsSingle

    xyz = np.random.default_rng(1).uniform(0, 50, (100, 3))
    box = Box(
        size=50.0,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )
    voids = VoidsSingle(
        method="Spherical",
        box=box,
        centers_=np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]),
        extra_={"radius": np.array([7.0, 8.0])},
    )
    filename = tmp_path / "sph.dat"
    _pc_postprocessing.build_popcorn_spheres_file_from_voids(
        voids=voids, delta=np.array([-0.9, -0.8]), filename=filename
    )

    sph = np.loadtxt(filename)
    np.testing.assert_array_equal(sph[:, 0], [1, 2])
    np.testing.assert_allclose(sph[:, 1], [7.0, 8.0])
    np.testing.assert_allclose(sph[:, 2:5], [[1, 2, 3], [4, 5, 6]])
    np.testing.assert_allclose(sph[:, 5], [-0.9, -0.8])
