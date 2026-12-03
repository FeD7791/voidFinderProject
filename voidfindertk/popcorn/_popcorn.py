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

"""Module that holds functions and methods that are used to run the Popcorn \
void finder."""

# =============================================================================
# IMPORTS
# =============================================================================

import pathlib
import tempfile

import attr

import matplotlib.pyplot as plt

import numpy as np

import pandas as pd

from . import _pc_postprocessing, _pc_wrapper
from ..core.voids.periodic import VoidsSingle
from ..environments import Apptainer, FileImages
from ..io import to_pickle
from ..svf_popcorn import FileNames, SVFPopCorn, _svf_pc_wrapper
from ..utils import validators

# =============================================================================
# VFINDER
# =============================================================================


@attr.define
class PopCorn(SVFPopCorn):  # TODO : Change names
    """A class to represent a popcorn void finder.

    Attributes
    ----------
    boxsize : float
        Length of the box in the same units as the tracer input file.
    densth : float
        Density threshold for void identification.
    minradius : int
        Minimum radius of a sphere in input units.
    maxradius : int
        Maximum radius of a sphere in input units.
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
    environment : Apptainer, Host or None
        Execution environment used to run the void finder. This can be an
        instance of a containerized environment such as `Apptainer`, or a
        native host-based environment via `Host`. If `None`, the Popcorn
        Apptainer image is downloaded (if needed) and used.
    shot_noise_threshold : float
        Minimal radius of the member spheres of a popcorn void (MinRadius of
        the popcorn step).
    clean_duplicates : bool, default=True
        If True runs ``pvf.cleanpop``, which removes intersecting popcorn
        voids (keeping the one grown from the largest root sphere) and
        writes the PopFile. Otherwise the voids are read from the RawpopFile.
    """

    _shot_noise_threshold = attr.field(
        default=20, alias="shot_noise_threshold"
    )
    _clean_duplicates = attr.field(default=True, alias="clean_duplicates")

    @property
    def shot_noise_threshold(self):
        """Return the shot noise threshold value."""
        return self._shot_noise_threshold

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
            parameter="MINRADIUS",
            new_value=str(self._shot_noise_threshold),
        )

        _run_popcorn(
            env=self._env,
            workdir=self._full_run_workdir,
            clean_duplicates=self._clean_duplicates,
            num_procs=self._num_procs,
            omp_threads=self._omp_threads,
        )

        return model_find_parameters

    def build_voids(self, model_find_parameters):
        """Build voids in the model based on provided parameters.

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
            box=model_find_parameters["box"]
        )
        return tracers, popcorn_centers, extra

    def _recover_files(self, **params):

        box = self._load_box() if "box" not in params.keys() else params["box"]

        # Get popvoids
        voids, spheres = _pc_postprocessing.get_properties(
            filename=_popcorn_file(
                workdir=self._full_run_workdir,
                clean_duplicates=self._clean_duplicates,
            )
        )

        # Sort voids and spheres ascending in index
        voids.sort_values(by=["id"], inplace=True)
        spheres.sort_values(by=["id"], inplace=True)
        voids.to_csv(self._full_run_workdir / FileNames.POPTABLE, index=False)
        spheres.to_csv(
            self._full_run_workdir / FileNames.POPSPHERESTABLE, index=False
        )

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


def spherical_to_popcorn(
    voids: VoidsSingle,
    workdir=None,
    integrated_density=-0.8,
    shot_noise_threshold="infer",
    clean_duplicates=True,
    host=None,
):
    """Grow Popcorn voids from the spheres of a spherical void catalogue.

    Parameters
    ----------
    voids : VoidsSingle
        Spherical voids: their centers and ``properties_.radius`` are the
        seed spheres of Popcorn.
    workdir : str or pathlib.Path, optional
        Directory for the Popcorn files (reused if they exist). If None a
        temporary directory is used and deleted at the end.
    integrated_density : float, default -0.8
        Integrated density contrast of the spheres (``DensityThreshold``).
    shot_noise_threshold : "infer" or float, default "infer"
        Minimal radius of the member spheres (``MinRadius``). ``"infer"``
        uses the shot-noise radius of the VSF of ``voids``.
    clean_duplicates : bool, default True
        Run ``pvf.cleanpop`` to remove intersecting Popcorn voids.
    host : Apptainer or Host, optional
        Execution environment. If None the Popcorn Apptainer image is used.

    Returns
    -------
    VoidsSingle
        The Popcorn voids (method ``"PopCorn"``).
    """
    validators.isinstance_of(value=voids, obj=VoidsSingle, name="voids")
    if not np.all(np.isfinite(np.asarray(voids.properties_.radius))):
        raise ValueError(
            "voids must have a radius for every void (properties_.radius); "
            "apply a framework that gives it first."
        )

    if shot_noise_threshold == "infer":

        vsf = voids.distribution.preset.radius(shot_noise=True)
        if vsf.shot_noise_radius is None:
            raise ValueError(
                "The shot-noise radius of the VSF could not be inferred; "
                "give shot_noise_threshold explicitly."
            )
        sh_n_rad = float(vsf.shot_noise_radius)

        if workdir is not None:
            ax = voids.distribution.plot.preset.radius(shot_noise=True)
            ax.figure.savefig(pathlib.Path(workdir) / "vsf.jpg")
            plt.close(ax.figure)

    elif isinstance(shot_noise_threshold, (int, float)):
        sh_n_rad = float(shot_noise_threshold)
    else:
        raise ValueError(
            "shot_noise_threshold must be either 'infer', an int, or a float."
        )

    if host is None:
        host = Apptainer(image=FileImages.popcorn_001)
        host.image.get_image()

    if workdir is None:
        with tempfile.TemporaryDirectory() as temp_dir:
            workdir = pathlib.Path(temp_dir)
            voids = _spherical_to_popcorn_core(
                voids=voids,
                workdir=workdir,
                integrated_density=integrated_density,
                shot_noise_threshold=sh_n_rad,
                clean_duplicates=clean_duplicates,
                host=host,
            )
    elif isinstance(workdir, str | pathlib.Path):

        workdir = pathlib.Path(workdir)
        workdir.mkdir(parents=True, exist_ok=True)

        voids = _spherical_to_popcorn_core(
            voids=voids,
            workdir=workdir,
            integrated_density=integrated_density,
            shot_noise_threshold=sh_n_rad,
            clean_duplicates=clean_duplicates,
            host=host,
        )

        filename = "popcorn.pkl"
        to_pickle(voids, workdir / filename)

    else:
        raise ValueError(
            "workdir must be either None, a string, or a pathlib.Path object."
        )

    return voids


def _spherical_to_popcorn_core(
    *,
    voids,
    workdir,
    integrated_density,
    shot_noise_threshold,
    clean_duplicates,
    host,
):

    if not (workdir / FileNames.TRSFILE).is_file():
        _pc_postprocessing.build_tracers_file_from_voids(
            voids=voids, filename=workdir / FileNames.TRSFILE
        )

    if not (workdir / FileNames.SPHFILE).is_file():

        # If file does not exists create it

        if (workdir / FileNames.SPHERICALVOIDSTABLE).is_file():

            df = pd.read_csv(workdir / FileNames.SPHERICALVOIDSTABLE)

            _pc_postprocessing.build_popcorn_spheres_file_from_voids(
                voids=voids,
                filename=workdir / FileNames.SPHFILE,
                delta=df.density_contrast.to_numpy(),
            )

        else:
            _pc_postprocessing.build_popcorn_spheres_file_from_voids(
                voids=voids,
                filename=workdir / FileNames.SPHFILE,
                delta=integrated_density,
            )

    # Create config file on Workdir
    if (workdir / FileNames.CONFIG).is_file():
        _pc_wrapper.read_and_modify_config(
            config_file_path=workdir / FileNames.CONFIG,
            parameter="MINRADIUS",
            new_value=str(shot_noise_threshold),
        )
    else:
        print("Not config file found, creating...")
        _svf_pc_wrapper.config_file_maker(
            # Files
            trsfile=str(workdir / FileNames.TRSFILE),
            filefmt="ASCII",
            num_file=str(1),
            sphfile=str(workdir / FileNames.SPHFILE),
            popfile=str(workdir / FileNames.POPFILE),
            rawpopfile=str(workdir / FileNames.RAWPOPFILE),
            # Parameters
            boxsize=str(voids.box.size),
            densth=str(integrated_density),
            minradius=str(shot_noise_threshold),
            maxradius=str(200),
            path=str(workdir / FileNames.CONFIG),
        )

    _run_popcorn(
        env=host,
        workdir=workdir,
        clean_duplicates=clean_duplicates,
    )

    popcorn_centers, extra = _build_popcorn(
        workdir=workdir, clean_duplicates=clean_duplicates
    )

    extra.update({"shot_noise_threshold": shot_noise_threshold})

    voids = VoidsSingle(
        method="PopCorn",
        box=voids.box,
        centers_=popcorn_centers,
        extra_=extra,
    )

    return voids


def _run_popcorn(
    *, env, workdir, clean_duplicates, num_procs=None, omp_threads=None
):
    """Run ``pvf.popcorn`` and, if ``clean_duplicates``, ``pvf.cleanpop``.

    ``pvf.popcorn`` writes the RawpopFile and ``pvf.cleanpop`` (OpenMP only,
    without MPI) resolves the intersections writing the PopFile.
    """
    popcorn_params = [f"config={workdir / FileNames.CONFIG}"]

    if num_procs is None and omp_threads is None:
        env.run("pvf.popcorn", args=popcorn_params, working_dir=workdir)
    else:
        env.mpirun(
            "pvf.popcorn",
            args=popcorn_params,
            num_procs=num_procs,
            num_cores=omp_threads,
            working_dir=workdir,
        )

    if clean_duplicates:
        env.run("pvf.cleanpop", args=popcorn_params, working_dir=workdir)


def _popcorn_file(*, workdir, clean_duplicates):
    """Return PopFile if the intersections were cleaned, else RawpopFile."""
    if clean_duplicates:
        return workdir / FileNames.POPFILE
    return workdir / FileNames.RAWPOPFILE


def _build_popcorn(workdir, clean_duplicates):

    # Get popvoids
    voids, spheres = _pc_postprocessing.get_properties(
        filename=_popcorn_file(
            workdir=workdir, clean_duplicates=clean_duplicates
        )
    )

    # Sort voids and spheres ascending in index
    voids.sort_values(by=["id"], inplace=True)
    spheres.sort_values(by=["id"], inplace=True)
    voids.to_csv(workdir / FileNames.POPTABLE, index=False)
    spheres.to_csv(workdir / FileNames.POPSPHERESTABLE, index=False)

    # Get centers of the first sphere
    class0_spheres = spheres[spheres["level"] == 0.0]
    extra = {
        "volume": voids.volume,
        "voids": voids,
        "spheres": spheres,
        "tracers": voids.tracers,
    }
    popcorn_centers = np.array(class0_spheres[["x", "y", "z"]])

    return popcorn_centers, extra
